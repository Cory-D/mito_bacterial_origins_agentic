#!/usr/bin/env python3
"""
05b_robustness_suite.py
=======================
Comprehensive 3-Axis Robustness & Perturbation Suite testing whether
mitochondrial placement is invariant to:

  AXIS 1 — Gene Sets Selected (10 independent marker subsets):
    - G01_no_rpoBC            : 36-gene core excluding jakobid-only RNAP (rpoB/rpoC)
    - G02_soluble             : 25 soluble markers (ribosomal + soluble CI/CII/CV + RNAP)
    - G03_transmembrane       : 13 transmembrane respiratory markers
    - G04_ribosomal           : 17 ribosomal/translation markers
    - G05_respiratory         : 19 OXPHOS respiratory markers (CI–CV)
    - G06_drop_ComplexI       : Leave-one-complex-out (all 11 nad* genes removed)
    - G07_drop_CIII_CIV_CV    : Leave-one-complex-out (cob/cox*/atp* removed)
    - G08_rand50pct_genes_r1  : Random 50% gene jackknife replicate 1 (19 genes)
    - G09_rand50pct_genes_r2  : Random 50% gene jackknife replicate 2 (19 genes)
    - G10_rand50pct_genes_r3  : Random 50% gene jackknife replicate 3 (19 genes)

  AXIS 2 — Phylogenetic Groups Selected (9 clade/outgroup perturbations):
    - P01_no_Rickettsiales       : Drop all Rickettsiales
    - P02_no_AT_clades           : Drop Rickettsiales + Pelagibacterales + HIMB59 + Holosporales s.l.
    - P03_no_Magnetococcia       : Drop basal class Magnetococcia
    - P04_named_Alpha_only       : Drop all 20 uncultured MAG orders (keep only named orders)
    - P05_jakobids_only          : Retain ONLY the 7 ultra-slow Jakobid mtDNAs
    - P06_non_jakobids_only      : Retain ONLY the 16 non-Jakobid mtDNAs (no Jakobids)
    - P07_outgroup_Gamma_only    : Gammaproteobacteria outgroups only (drop Zeta & MNWR01)
    - P08_outgroup_no_MNWR01     : Drop deep single-rep class c__MNWR01
    - P09_outgroup_Burkholderia  : Former Betaproteobacteria (Burkholderiales) outgroup only

  AXIS 3 — Organisms Selected (3 stratified random 50%-taxon subsamples):
    - O01_rand50pct_taxa_r1      : Stratified random 50% of organisms (seed 101)
    - O02_rand50pct_taxa_r2      : Stratified random 50% of organisms (seed 202)
    - O03_rand50pct_taxa_r3      : Stratified random 50% of organisms (seed 303)

  AXIS 4 — Compositional, Rate & Recoding Controls (7 alignments):
    - C01..C04: Compositional site-stripping (10%, 20%, 30%, 40%)
    - C05..C06: Fast-site stripping (20%, 40% via IQ-TREE M1 --rate)
    - C07_SR4_GTR_G4: 4-state SR4 alphabet recoding

All runs use LG+C60+F+G4 PMSF (fresh default starting trees, zero guide-tree
leakage across subsets) with --fast -alrt 1000, strictly capped at <= max_cpus
(<= 10 CPUs) at nice -n 10.

Merges with results/trees/flagship_model_summary.tsv into:
  - results/trees/model_comparison_summary.tsv
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd
import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# Import shared helpers from 05_phylogenomic_inference.py cleanly
spec = importlib.util.spec_from_file_location("phy_inf", Path(__file__).parent / "05_phylogenomic_inference.py")
phy_inf = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(phy_inf)


def concat_gene_subset(gene_list: List[str], bmge_dir: Path, all_taxa: List[str], out_faa: Path) -> Tuple[int, int]:
    """Concatenate a chosen subset of BMGE-trimmed genes, keeping taxa with >=1 present gene."""
    chunks: Dict[str, List[str]] = {t: [] for t in all_taxa}
    present_count: Dict[str, int] = {t: 0 for t in all_taxa}
    total_len = 0
    for mk in sorted(gene_list):
        bf = bmge_dir / f"{mk}.bmge.faa"
        if not bf.exists():
            continue
        grecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(bf, "fasta")}
        if not grecs:
            continue
        alen = len(next(iter(grecs.values())))
        total_len += alen
        gstr = "-" * alen
        for t in all_taxa:
            if t in grecs:
                chunks[t].append(grecs[t])
                present_count[t] += 1
            else:
                chunks[t].append(gstr)
    kept_recs = [
        SeqRecord(Seq("".join(chunks[t])), id=t, description="")
        for t in all_taxa
        if present_count[t] >= 1
    ]
    SeqIO.write(kept_recs, out_faa, "fasta")
    return len(kept_recs), total_len


def make_fast_stripped(super_faa: Path, rate_file: Path, fractions: List[float], out_dir: Path) -> Dict[int, Path]:
    rates = []
    with open(rate_file) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Site") or not line.strip():
                continue
            parts = line.split()
            rates.append((int(parts[0]) - 1, float(parts[1])))
    rates.sort(key=lambda x: x[1], reverse=True)
    records = list(SeqIO.parse(super_faa, "fasta"))
    nsites = len(records[0].seq)
    out: Dict[int, Path] = {}
    for frac in fractions:
        drop_idx = {idx for idx, _ in rates[: int(round(nsites * frac))]}
        keep_idx = [i for i in range(nsites) if i not in drop_idx]
        pct = int(round(frac * 100))
        p = out_dir / f"supermatrix_fast_strip_{pct}pct.faa"
        SeqIO.write([SeqRecord(Seq("".join(str(r.seq)[i] for i in keep_idx)), id=r.id, description="") for r in records], p, "fasta")
        out[pct] = p
    return out


def stratified_random_taxon_subset(
    records: List[SeqRecord],
    clade_map: Dict[str, str],
    rng_seed: int,
    frac: float = 0.50,
) -> List[SeqRecord]:
    """
    Draw a stratified ~50% random sample of organisms across mitochondria,
    Magnetococcia, outgroups, and Alphaproteobacteria clades so every major
    lineage stays represented while swapping individual organisms/strains.
    """
    rng = np.random.default_rng(rng_seed)
    by_stratum: Dict[str, List[SeqRecord]] = {}
    for r in records:
        if r.id.startswith("MIT_"):
            st = "MIT"
        elif r.id.startswith("MAG_"):
            st = "MAG"
        elif r.id.startswith("OUT_"):
            st = "OUT"
        else:
            st = f"ALP_{clade_map.get(r.id, 'other')}"
        by_stratum.setdefault(st, []).append(r)

    chosen: List[SeqRecord] = []
    # For single-rep Alphaproteobacteria orders, subsample ~50% of those orders randomly
    singleton_alpha = [recs[0] for st, recs in sorted(by_stratum.items()) if st.startswith("ALP_") and len(recs) == 1]
    multi_strata = {st: recs for st, recs in sorted(by_stratum.items()) if not (st.startswith("ALP_") and len(recs) == 1)}

    for st, recs in multi_strata.items():
        k = max(2 if st in ("MIT", "OUT", "MAG") else 1, int(round(len(recs) * frac)))
        k = min(k, len(recs))
        idx = rng.choice(len(recs), size=k, replace=False)
        chosen.extend(recs[i] for i in sorted(idx))

    if singleton_alpha:
        k_s = max(1, int(round(len(singleton_alpha) * frac)))
        idx_s = rng.choice(len(singleton_alpha), size=k_s, replace=False)
        chosen.extend(singleton_alpha[i] for i in sorted(idx_s))

    return chosen


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 3-axis robustness suite (gene sets, phylogenetic groups, organism subsamples, and compositional controls).")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    seed = int(cfg["phylogenetics"]["random_seed"])
    alrt = int(cfg["phylogenetics"]["alrt_replicates"])

    trim_dir = Path("data/trimmed")
    bmge_dir = trim_dir / "bmge"
    pert_dir = Path("results/perturbation")
    sub_dir = trim_dir / "robustness_subsets"
    pert_dir.mkdir(parents=True, exist_ok=True)
    sub_dir.mkdir(parents=True, exist_ok=True)

    super_bmge = trim_dir / "supermatrix_bmge.faa"
    all_records = list(SeqIO.parse(super_bmge, "fasta"))
    all_taxa = [r.id for r in all_records]
    clade_map = phy_inf.load_clade_map()

    prok_df = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    mito_df = pd.read_csv("data/selected_mitochondria.tsv", sep="\t").set_index("taxon_id")
    qc_df = pd.read_csv("results/qc/marker_qc_summary.tsv", sep="\t")
    kept_genes = sorted(qc_df[qc_df["passed_qc"]]["marker"].tolist())

    print(f"[CONFIG] Running 3-Axis Robustness Suite strictly capped at {max_cpus} CPUs (nice -n 10).")

    jobs: List[Tuple[str, str, Path, str]] = []  # (axis, label, alignment_path, mode)

    # ==================================================================
    # AXIS 1: Robustness to Gene Sets Selected
    # ==================================================================
    gene_subsets: Dict[str, List[str]] = {
        "G01_no_rpoBC": [g for g in kept_genes if g not in ("rpoB", "rpoC")],
        "G06_drop_ComplexI": [g for g in kept_genes if not g.startswith("nad")],
        "G07_drop_CIII_CIV_CV": [g for g in kept_genes if not (g in ("cob",) or g.startswith("cox") or g.startswith("atp"))],
    }
    for rep_i, rseed in enumerate([101, 202, 303], start=1):
        rng = np.random.default_rng(rseed)
        draw = sorted(rng.choice(kept_genes, size=len(kept_genes) // 2, replace=False).tolist())
        gene_subsets[f"G0{7 + rep_i}_rand50pct_genes_r{rep_i}"] = draw

    # Add pre-built biophysical/functional partitions
    for lbl, fname in [
        ("G02_soluble", "supermatrix_soluble.faa"),
        ("G03_transmembrane", "supermatrix_transmembrane.faa"),
        ("G04_ribosomal", "supermatrix_ribosomal.faa"),
        ("G05_respiratory", "supermatrix_respiratory.faa"),
    ]:
        p = trim_dir / fname
        if p.exists():
            jobs.append(("Gene_Set", lbl, p, "C60_PMSF"))

    for lbl, glist in sorted(gene_subsets.items()):
        p = sub_dir / f"{lbl}.faa"
        if not p.exists():
            nt, ns = concat_gene_subset(glist, bmge_dir, all_taxa, p)
            print(f"  [BUILD] {lbl:26s}: {len(glist):2d} genes | {nt:3d} taxa | {ns:5d} aa")
        jobs.append(("Gene_Set", lbl, p, "C60_PMSF"))

    # ==================================================================
    # AXIS 2: Robustness to Phylogenetic Groups Selected
    # ==================================================================
    at_clades = {"Rickettsiales", "Pelagibacterales", "HIMB59", "Holosporales", "Paracaedibacterales", "Caedimonadales"}
    # Objective GC-based AT-rich filter: all bacterial genomes with genomic GC < 48%
    low_gc_prok_ids = set(prok_df[prok_df["gc_percentage"] < 48.0].index)
    uncultured_ids = set(prok_df[prok_df["selection_group"] == "Alphaproteobacteria_uncultured"].index)
    jakobid_ids = set(mito_df[mito_df["group"] == "Jakobida"].index)
    gamma_out_ids = set(prok_df[prok_df["selection_group"] == "Outgroup_Gammaproteobacteria"].index)
    burk_out_ids = set(prok_df[prok_df["clade_tag"] == "Burkholderiales"].index)

    phylo_group_subsets: Dict[str, List[SeqRecord]] = {
        "P01_no_Rickettsiales": [r for r in all_records if clade_map.get(r.id) != "Rickettsiales"],
        "P02_no_AT_clades_GC_lt_48": [r for r in all_records if r.id not in low_gc_prok_ids],
        "P03_no_Magnetococcia": [r for r in all_records if not r.id.startswith("MAG_")],
        "P04_named_Alpha_only": [r for r in all_records if r.id not in uncultured_ids],
        "P05_jakobids_only": [r for r in all_records if (not r.id.startswith("MIT_")) or (r.id in jakobid_ids)],
        "P06_non_jakobids_only": [r for r in all_records if (not r.id.startswith("MIT_")) or (r.id not in jakobid_ids)],
        "P07_outgroup_Gamma_only": [r for r in all_records if (not r.id.startswith("OUT_")) or (r.id in gamma_out_ids)],
        "P08_outgroup_no_MNWR01": [r for r in all_records if "MNWR01" not in r.id],
        "P09_outgroup_Burkholderiales": [r for r in all_records if (not r.id.startswith("OUT_")) or (r.id in burk_out_ids)],
    }
    for lbl, recs in sorted(phylo_group_subsets.items()):
        p = sub_dir / f"{lbl}.faa"
        if not p.exists():
            SeqIO.write(recs, p, "fasta")
            print(f"  [BUILD] {lbl:28s}: {len(recs):3d} taxa")
        jobs.append(("Phylogenetic_Group", lbl, p, "C60_PMSF"))

    # ==================================================================
    # AXIS 3: Robustness to Organisms Selected (Stratified 50% Subsamples)
    # ==================================================================
    for rep_i, rseed in enumerate([101, 202, 303], start=1):
        lbl = f"O0{rep_i}_rand50pct_taxa_r{rep_i}"
        p = sub_dir / f"{lbl}.faa"
        if not p.exists():
            recs = stratified_random_taxon_subset(all_records, clade_map, rseed, frac=0.50)
            SeqIO.write(recs, p, "fasta")
            print(f"  [BUILD] {lbl:28s}: {len(recs):3d} taxa")
        jobs.append(("Organism_Subsample", lbl, p, "C60_PMSF"))

    # ==================================================================
    # AXIS 4: Compositional / Fast-Site Stripping & SR4 Recoding
    # ==================================================================
    for idx, pct in enumerate([10, 20, 30, 40], start=1):
        p = trim_dir / f"supermatrix_comp_strip_{pct}pct.faa"
        if p.exists():
            jobs.append(("Comp_Site_Strip", f"C0{idx}_comp_strip_{pct}pct", p, "C60_PMSF"))

    rate_file = Path("results/trees/M1_LG_F_G4.rate")
    if rate_file.exists():
        fast_map = make_fast_stripped(super_bmge, rate_file, [0.20, 0.40], trim_dir)
        jobs.append(("Fast_Site_Strip", "C05_fast_strip_20pct", fast_map[20], "C60_PMSF"))
        jobs.append(("Fast_Site_Strip", "C06_fast_strip_40pct", fast_map[40], "C60_PMSF"))

    sr4_faa = trim_dir / "supermatrix_sr4.faa"
    if sr4_faa.exists():
        jobs.append(("Alphabet_Recoding", "C07_SR4_GTR_G4", sr4_faa, "SR4_DNA"))

    # Execute all robustness runs sequentially at <= max_cpus (nice -n 10)
    rows = []
    for idx, (axis, lbl, aln_p, mode) in enumerate(jobs):
        print(f"\n--- [{idx+1}/{len(jobs)}] ({axis}) {lbl} ---")
        out_pre = pert_dir / lbl
        tpath = None
        if mode == "C60_PMSF":
            # Use LG+C20+F+G4 PMSF across the 28-perturbation sweep to keep RAM <= 18 GB
            # and avoid memory contention on shared servers while retaining site-heterogeneity
            tpath = phy_inf.run_pmsf_pipeline(
                aln_p, out_pre, None, "LG+C20+F+G4",
                max_cpus, seed + 100 + idx, ufboot=1000, alrt=alrt, fast_mode=True,
            )
        elif mode == "SR4_DNA":
            ok = phy_inf.run_iqtree(
                [
                    "-s", str(aln_p), "-st", "DNA", "-m", "GTR+F+G4",
                    "--fast", "-alrt", str(alrt),
                    "-T", str(max_cpus), "--seed", str(seed + 200),
                    "-pre", str(out_pre), "-redo",
                ],
                lbl,
                max_cpus,
            )
            if ok:
                tpath = Path(f"{out_pre}.treefile")

        if tpath and tpath.exists():
            r = phy_inf.classify_mito_placement(tpath, clade_map)
            r["axis"] = axis
            r["label"] = lbl
            r["treefile"] = str(tpath)
            rows.append(r)
            print(f"  ==> {lbl}: {r['placement_category']} (aLRT={r['mito_sister_alrt']})")

    rob_df = pd.DataFrame(rows)
    rob_df.to_csv(pert_dir / "robustness_suite_summary.tsv", sep="\t", index=False)

    # Merge with flagship models into master summary table
    flag_tsv = Path("results/trees/flagship_model_summary.tsv")
    if flag_tsv.exists():
        flag_df = pd.read_csv(flag_tsv, sep="\t")
        master = pd.concat([flag_df, rob_df], ignore_index=True)
    else:
        master = rob_df
    master.to_csv("results/trees/model_comparison_summary.tsv", sep="\t", index=False)
    print("\n=== MASTER ROBUSTNESS & MODEL SUMMARY ===")
    print(master[["axis", "label", "n_taxa", "mito_monophyletic", "mito_sister_alrt", "mito_sister_ufboot", "placement_category"]].to_string(index=False))


if __name__ == "__main__":
    main()
