#!/usr/bin/env python3
"""
07_simulation_and_rgc.py
========================
Performs two independent validation & corroboration analyses:
  1. Substitution Saturation & Parametric Simulation Control (IQ-TREE 3 AliSim):
     - Measures pairwise uncorrected p-distance vs. ML patristic distance to
       quantify substitution saturation at ~1.8-2.0 Gya depth.
     - Simulates synthetic supermatrices under H1 (stem-Alphaproteobacteria)
       and H4 (sister to Rickettsiales) with identical length & missing-data
       masking, then tests whether LG+F+G4 vs. LG+C60+F+G4 (PMSF) accurately
       recovers the true generating topology or falls into LBA traps.
  2. Orthogonal Non-Sequence Corroboration:
     - Scans cleaned full-length marker alignments for Conserved Signature
       Indels (CSIs) shared between Mitochondria and Proteobacterial clades.
     - Audits conserved bacterial ribosomal super-operon synteny (str/S10/spc)
       directly from Jakobid RefSeq mitochondrial GenBank files.

Outputs:
  - results/simulations/simulation_benchmark.tsv
  - results/diagnostics/saturation_summary.tsv
  - results/qc/conserved_indels_scan.tsv
  - results/qc/jakobid_operon_synteny.tsv
  - results/figures/fig4_saturation_and_simulations.png
"""

from __future__ import annotations

import argparse
import re
import subprocess
from pathlib import Path
from typing import Dict, List, Set, Tuple

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def load_clade_map() -> Dict[str, str]:
    cmap: Dict[str, str] = {}
    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t")
    for _, r in prok.iterrows():
        grp = str(r["selection_group"])
        ctag = str(r["clade_tag"])
        if grp.startswith("Outgroup"):
            cmap[r["taxon_id"]] = f"OUT:{ctag}"
        elif grp == "Magnetococcia":
            cmap[r["taxon_id"]] = "Magnetococcia"
        else:
            cmap[r["taxon_id"]] = ctag
    mito = pd.read_csv("data/selected_mitochondria.tsv", sep="\t")
    for _, r in mito.iterrows():
        cmap[r["taxon_id"]] = "Mitochondria"
    return cmap


def compute_saturation_data(super_faa: Path, ml_tree_path: Path) -> pd.DataFrame:
    """Compare pairwise uncorrected p-distances vs. ML patristic distances."""
    records = list(SeqIO.parse(super_faa, "fasta"))
    ids = [r.id for r in records]
    seq_arr = np.array([list(str(r.seq).upper()) for r in records])
    valid = (seq_arr != "-") & (seq_arr != "X") & (seq_arr != "?")

    tree = dendropy.Tree.get(path=str(ml_tree_path), schema="newick", preserve_underscores=True)
    pdm = tree.phylogenetic_distance_matrix()
    taxon_obj = {t.label: t for t in tree.taxon_namespace}

    def pair_category(a: str, b: str) -> str:
        ga = "MIT" if a.startswith("MIT_") else ("OUT" if a.startswith("OUT_") else ("MAG" if a.startswith("MAG_") else "ALP"))
        gb = "MIT" if b.startswith("MIT_") else ("OUT" if b.startswith("OUT_") else ("MAG" if b.startswith("MAG_") else "ALP"))
        pair = tuple(sorted([ga, gb]))
        if pair == ("MIT", "MIT"):
            return "Mitochondria vs. Mitochondria"
        if "MIT" in pair and ("ALP" in pair or "MAG" in pair):
            return "Mitochondria vs. Alpha/Magneto"
        if "MIT" in pair and "OUT" in pair:
            return "Mitochondria vs. Outgroups"
        if pair == ("ALP", "ALP") or pair == ("ALP", "MAG"):
            return "Alpha/Magneto vs. Alpha/Magneto"
        return "Bacteria vs. Outgroups"

    rows = []
    n = len(ids)
    # Sample evenly if huge, or compute all pairs (~7,000 pairs for 125 taxa -> fast!)
    for i in range(n):
        ti = taxon_obj.get(ids[i])
        if ti is None:
            continue
        for j in range(i + 1, n):
            tj = taxon_obj.get(ids[j])
            if tj is None:
                continue
            both = valid[i] & valid[j]
            n_both = int(both.sum())
            if n_both < 500:
                continue
            p_dist = float(np.mean(seq_arr[i, both] != seq_arr[j, both]))
            pat_dist = float(pdm.patristic_distance(ti, tj))
            rows.append(
                {
                    "taxon_a": ids[i],
                    "taxon_b": ids[j],
                    "pair_group": pair_category(ids[i], ids[j]),
                    "n_shared_sites": n_both,
                    "p_distance": p_dist,
                    "patristic_distance": pat_dist,
                }
            )
    return pd.DataFrame(rows)


def apply_gap_mask(sim_faa: Path, template_faa: Path, out_faa: Path) -> None:
    """Impose the exact missing-data gap mask of the empirical supermatrix onto a simulated alignment."""
    tmpl = {r.id: str(r.seq) for r in SeqIO.parse(template_faa, "fasta")}
    out_recs = []
    for rec in SeqIO.parse(sim_faa, "fasta"):
        tseq = tmpl.get(rec.id)
        sseq = str(rec.seq)
        if tseq and len(tseq) == len(sseq):
            masked = "".join("-" if tc in "-?X" else sc for tc, sc in zip(tseq, sseq))
            out_recs.append(SeqRecord(Seq(masked), id=rec.id, description=""))
        else:
            out_recs.append(rec)
    SeqIO.write(out_recs, out_faa, "fasta")


def classify_sim_recovery(tree_path: Path, clade_map: Dict[str, str]) -> str:
    """Classify the recovered mitochondrial placement in a simulated replicate tree."""
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    leaves = [lf.taxon.label for lf in tree.leaf_node_iter()]
    out_taxa = [t for t in leaves if t.startswith("OUT_") and "MNWR01" not in t]
    mito_taxa = [t for t in leaves if t.startswith("MIT_")]
    alpha_taxa = [t for t in leaves if t.startswith("ALP_")]
    mag_taxa = [t for t in leaves if t.startswith("MAG_")]

    try:
        mrca_out = tree.mrca(taxon_labels=out_taxa)
        if mrca_out is not None and mrca_out.edge is not None and mrca_out != tree.seed_node:
            tree.reroot_at_edge(mrca_out.edge, update_bipartitions=True)
    except Exception:
        pass

    mrca_mito = tree.mrca(taxon_labels=mito_taxa)
    if {lf.taxon.label for lf in mrca_mito.leaf_iter()} != set(mito_taxa):
        return "Non_monophyletic"
    parent = mrca_mito.parent_node
    sis = set()
    if parent is not None:
        for ch in parent.child_node_iter():
            if ch != mrca_mito:
                sis |= {lf.taxon.label for lf in ch.leaf_iter()}
    n_alp = sum(1 for t in sis if t.startswith("ALP_"))
    n_mag = sum(1 for t in sis if t.startswith("MAG_"))
    n_out = sum(1 for t in sis if t.startswith("OUT_"))
    clades = pd.Series([clade_map.get(t, "unk") for t in sis]).value_counts()

    if n_out == 0 and n_alp >= int(0.85 * len(alpha_taxa)) and n_mag >= max(1, int(0.8 * len(mag_taxa))):
        return "H1_Sister_All_Alpha_incl_Mag"
    if n_out == 0 and n_alp >= int(0.85 * len(alpha_taxa)) and n_mag == 0:
        return "H2_Post_Magnetococcia"
    if n_out == 0 and len(clades) > 0 and clades.index[0] == "Rickettsiales" and clades.iloc[0] / len(sis) >= 0.7:
        return "H4_Sister_Rickettsiales"
    if n_out == 0 and len(clades) > 0 and clades.index[0] == "Iodidimonas":
        return "H8_Sister_Iodidimonas"
    return f"Other({clades.index[0] if len(clades) else 'none'}:{len(sis)})"


def run_simulation_control(
    super_faa: Path,
    hyp_trees: Dict[str, Path],
    clade_map: Dict[str, str],
    sim_dir: Path,
    max_cpus: int,
    n_reps: int = 3,
) -> pd.DataFrame:
    """
    Simulate alignments under LG+C60+F+G4 on H1 (stem-Alpha) and H4 (Rickettsiales)
    using IQ-TREE 3 AliSim, impose real gap patterns, and test recovery under
    LG+F+G4 (site-homogeneous) vs. LG+C60+F+G4 PMSF (site-heterogeneous).
    """
    sim_dir.mkdir(parents=True, exist_ok=True)
    nsites = len(next(SeqIO.parse(super_faa, "fasta")).seq)
    rows = []

    for hname, tpath in hyp_trees.items():
        if not tpath.exists():
            continue
        for rep in range(1, n_reps + 1):
            rep_prefix = sim_dir / f"sim_{hname}_r{rep}"
            masked_faa = sim_dir / f"sim_{hname}_r{rep}.masked.faa"
            if not masked_faa.exists():
                cmd = [
                    "iqtree3", "--alisim", str(rep_prefix),
                    "-t", str(tpath),
                    "-m", "LG+C60+F+G4{0.8}",
                    "--length", str(nsites),
                    "--out-format", "fasta",
                    "--seed", str(1000 + rep * 37),
                    "-redo",
                ]
                res = subprocess.run(cmd, capture_output=True, text=True)
                raw_sim = Path(f"{rep_prefix}.fa")
                if res.returncode != 0 or not raw_sim.exists():
                    print(f"  [WARN] AliSim failed for {hname} r{rep}: {res.stderr[-300:]}")
                    continue
                apply_gap_mask(raw_sim, super_faa, masked_faa)

            from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter
            _, max_ram_gb, iq_mem_gb = load_compute_limits()
            mem_flags = iqtree_mem_args(iq_mem_gb)
            ram_lim = make_ram_limiter(max_ram_gb)
            lp_env = low_prio_env(max_cpus)

            # Inference 1: Site-homogeneous LG+F+G4 (--fast)
            lg_pre = sim_dir / f"inf_LG_{hname}_r{rep}"
            lg_tree = Path(f"{lg_pre}.treefile")
            if not lg_tree.exists():
                subprocess.run(
                    [
                        "nice", "-n", "10", "iqtree3", "-s", str(masked_faa), "-m", "LG+F+G4",
                        "--fast", *mem_flags, "-T", str(max_cpus), "--seed", str(42 + rep),
                        "-pre", str(lg_pre), "-redo",
                    ],
                    env=lp_env, preexec_fn=ram_lim, capture_output=True, text=True,
                )
            rec_lg = classify_sim_recovery(lg_tree, clade_map) if lg_tree.exists() else "FAILED"

            # Inference 2: Site-heterogeneous LG+C60+F+G4 PMSF
            sf_pre = sim_dir / f"inf_C60sf_{hname}_r{rep}"
            sf_file = Path(f"{sf_pre}.sitefreq")
            c60_pre = sim_dir / f"inf_C60_{hname}_r{rep}"
            c60_tree = Path(f"{c60_pre}.treefile")
            if not c60_tree.exists() and lg_tree.exists():
                subprocess.run(
                    [
                        "nice", "-n", "10", "iqtree3", "-s", str(masked_faa), "-m", "LG+C60+F+G4",
                        "-ft", str(lg_tree), "-n", "0", *mem_flags,
                        "-T", str(max_cpus), "--seed", str(42 + rep),
                        "-pre", str(sf_pre), "-redo",
                    ],
                    env=lp_env, preexec_fn=ram_lim, capture_output=True, text=True,
                )
                if sf_file.exists():
                    subprocess.run(
                        [
                            "nice", "-n", "10", "iqtree3", "-s", str(masked_faa), "-m", "LG+C60+F+G4",
                            "-fs", str(sf_file), "--fast", *mem_flags,
                            "-T", str(max_cpus), "--seed", str(42 + rep),
                            "-pre", str(c60_pre), "-redo",
                        ],
                        env=lp_env, preexec_fn=ram_lim, capture_output=True, text=True,
                    )
            rec_c60 = classify_sim_recovery(c60_tree, clade_map) if c60_tree.exists() else "FAILED"
            print(f"  [SIM] True={hname:28s} r{rep} | LG+F+G4 -> {rec_lg:28s} | C60-PMSF -> {rec_c60}")
            rows.append(
                {
                    "true_hypothesis": hname,
                    "replicate": rep,
                    "lg_recovered": rec_lg,
                    "lg_correct": rec_lg == hname,
                    "c60_recovered": rec_c60,
                    "c60_correct": rec_c60 == hname,
                }
            )
    return pd.DataFrame(rows)


def scan_conserved_indels(aln_dir: Path, clade_map: Dict[str, str]) -> pd.DataFrame:
    """
    Scan cleaned full-length single-gene alignments for clean Conserved Signature
    Indels (CSIs: 2–20 aa insertions/deletions flanked by conserved gap-free
    columns) showing clade-specific distribution between Mitochondria,
    Alphaproteobacteria, Magnetococcia, and Outgroups.
    """
    rows = []
    for aln_p in sorted(aln_dir.glob("*.clean.aln.faa")):
        mk = aln_p.name.replace(".clean.aln.faa", "")
        recs = list(SeqIO.parse(aln_p, "fasta"))
        if len(recs) < 50:
            continue
        arr = np.array([list(str(r.seq).upper()) for r in recs])
        ids = [r.id for r in recs]
        n_tax, n_col = arr.shape
        is_gap = (arr == "-")

        idx_mito = [i for i, t in enumerate(ids) if t.startswith("MIT_")]
        idx_alpha = [i for i, t in enumerate(ids) if t.startswith("ALP_")]
        idx_mag = [i for i, t in enumerate(ids) if t.startswith("MAG_")]
        idx_out = [i for i, t in enumerate(ids) if t.startswith("OUT_")]
        idx_rick = [i for i, t in enumerate(ids) if clade_map.get(t) == "Rickettsiales"]
        if len(idx_mito) < 5 or len(idx_alpha) < 30 or len(idx_out) < 5:
            continue

        # Identify conserved flanking columns (<10% gaps overall)
        gap_frac = is_gap.mean(axis=0)
        flank_ok = gap_frac < 0.12

        # Scan contiguous indel windows (length 2..15) flanked by conserved blocks (3 cols each side)
        c = 3
        while c < n_col - 5:
            if not all(flank_ok[c - 3 : c]):
                c += 1
                continue
            # Check if column c has partial indel presence (between 10% and 90% gapped)
            if 0.08 <= gap_frac[c] <= 0.92:
                end = c
                while end < n_col - 3 and 0.08 <= gap_frac[end] <= 0.92:
                    end += 1
                wlen = end - c
                if 2 <= wlen <= 15 and all(flank_ok[end : end + 3]):
                    # Presence = fraction of taxa with >=50% non-gap residues in window
                    win_pres = (~is_gap[:, c:end]).mean(axis=1) >= 0.5
                    p_mito = float(win_pres[idx_mito].mean())
                    p_alpha = float(win_pres[idx_alpha].mean())
                    p_mag = float(win_pres[idx_mag].mean()) if idx_mag else np.nan
                    p_out = float(win_pres[idx_out].mean())
                    p_rick = float(win_pres[idx_rick].mean()) if idx_rick else np.nan
                    # Flag strong clade-discriminating CSIs (e.g., Mito+Alpha vs Out, or Mito+Rick vs rest)
                    diff_mito_out = abs(p_mito - p_out)
                    diff_alpha_out = abs(p_alpha - p_out)
                    if max(diff_mito_out, diff_alpha_out) >= 0.55 and (p_mito >= 0.8 or p_mito <= 0.2):
                        # Classify pattern
                        if (p_mito >= 0.8 and p_alpha >= 0.7 and p_out <= 0.25) or (p_mito <= 0.2 and p_alpha <= 0.3 and p_out >= 0.75):
                            pat = "Shared_Mito+Alphaproteobacteria_vs_Outgroup"
                        elif (p_mito >= 0.8 and p_alpha <= 0.25 and p_out <= 0.25) or (p_mito <= 0.2 and p_alpha >= 0.75 and p_out >= 0.75):
                            pat = "Mitochondria_specific_indel"
                        elif (p_mito >= 0.8 and p_out >= 0.7 and p_alpha <= 0.25) or (p_mito <= 0.2 and p_out <= 0.3 and p_alpha >= 0.75):
                            pat = "Alphaproteobacteria_specific_vs_Mito+Outgroup"
                        else:
                            pat = "Complex_or_mixed"
                        rows.append(
                            {
                                "marker": mk,
                                "col_start": c + 1,
                                "col_end": end,
                                "indel_len_aa": wlen,
                                "pres_mito": round(p_mito, 3),
                                "pres_alpha": round(p_alpha, 3),
                                "pres_magneto": round(p_mag, 3) if not np.isnan(p_mag) else np.nan,
                                "pres_rickettsiales": round(p_rick, 3) if not np.isnan(p_rick) else np.nan,
                                "pres_outgroup": round(p_out, 3),
                                "pattern": pat,
                            }
                        )
                c = end + 1
            else:
                c += 1
    return pd.DataFrame(rows)


def audit_jakobid_operon_synteny(gbk_dir: Path) -> pd.DataFrame:
    """
    Extract physical CDS gene order from Jakobid mitochondrial GenBank files
    to verify retention of canonical bacterial ribosomal super-operons
    (str: rps12-rps7-tufA; S10-spc-alpha: rps10-rpl2-rpl16-rps3-rpl14-rpl5-rps8-rpl6-rps13-rps11).
    """
    ribosomal_focus = {
        "rps12", "rps7", "tufa", "rps10", "rpl2", "rps19", "rpl22", "rps3",
        "rpl16", "rpl14", "rpl5", "rps14", "rps8", "rpl6", "rpl18", "rps5",
        "rpl15", "secy", "rps13", "rps11", "rpoa", "rpl17", "rpob", "rpoc",
    }
    rows = []
    for gbk in sorted(gbk_dir.glob("*.gbk")):
        genes = []
        species = gbk.stem
        for rec in SeqIO.parse(gbk, "genbank"):
            species = rec.annotations.get("organism", gbk.stem)
            for feat in rec.features:
                if feat.type != "CDS":
                    continue
                g = feat.qualifiers.get("gene", [None])[0]
                if g:
                    strand = "+" if feat.location.strand == 1 else "-"
                    genes.append((g.lower(), f"{g}({strand})"))
        if not genes:
            continue
        # Extract contiguous runs containing ribosomal/RNAP operon genes
        ribo_order = [lbl for gl, lbl in genes if gl in ribosomal_focus]
        has_str = any("rps12" in x.lower() for x in ribo_order) and any("rps7" in x.lower() for x in ribo_order)
        has_s10_spc = sum(1 for g in ["rpl2", "rps19", "rps3", "rpl16", "rpl14", "rpl5", "rps8", "rpl6"] if any(g in x.lower() for x in ribo_order))
        has_rnap = any("rpob" in x.lower() for x in ribo_order) and any("rpoc" in x.lower() for x in ribo_order)
        rows.append(
            {
                "taxon_id": gbk.stem,
                "species": species,
                "total_cds": len(genes),
                "has_bacterial_rnap_rpoBC": has_rnap,
                "has_str_operon_genes": has_str,
                "n_S10_spc_operon_genes": has_s10_spc,
                "operon_gene_order": " -> ".join(ribo_order),
            }
        )
    return pd.DataFrame(rows).sort_values("n_S10_spc_operon_genes", ascending=False)


def plot_saturation_and_sims(sat_df: pd.DataFrame, sim_df: pd.DataFrame, out_fig: Path) -> None:
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.0), gridspec_kw={"width_ratios": [1.25, 1.0]})

    ax1 = axes[0]
    pal = {
        "Mitochondria vs. Alpha/Magneto": "#d62728",
        "Mitochondria vs. Outgroups": "#9467bd",
        "Mitochondria vs. Mitochondria": "#ff7f0e",
        "Alpha/Magneto vs. Alpha/Magneto": "#1f77b4",
        "Bacteria vs. Outgroups": "#7f7f7f",
    }
    for grp, color in pal.items():
        sub = sat_df[sat_df["pair_group"] == grp]
        if len(sub) > 1200:
            sub = sub.sample(1200, random_state=42)
        ax1.scatter(sub["patristic_distance"], sub["p_distance"], s=10, alpha=0.45, color=color, label=grp)
    # Reference y = x line (no saturation)
    xs = np.linspace(0, min(1.0, sat_df["patristic_distance"].max()), 100)
    ax1.plot(xs, xs, "k--", linewidth=1.1, alpha=0.7, label="Unsaturated (p = patristic)")
    ax1.set_xlabel("ML Patristic Distance (LG+C60+F+G4, substitutions/site)", fontsize=10.5)
    ax1.set_ylabel("Uncorrected Pairwise p-Distance (Observed Fraction Differing)", fontsize=10.5)
    ax1.set_title("A. Deep-Time Amino-Acid Saturation Curve (~2 Gya Divergence)", fontsize=11.5, fontweight="bold")
    ax1.legend(fontsize=8.2, loc="lower right", markerscale=1.8)

    ax2 = axes[1]
    if len(sim_df) > 0:
        agg = (
            sim_df.groupby("true_hypothesis")[["lg_correct", "c60_correct"]]
            .mean()
            .reset_index()
            .melt(id_vars="true_hypothesis", var_name="Model", value_name="Recovery_Rate")
        )
        agg["Model"] = agg["Model"].map({"lg_correct": "Site-Homogeneous (LG+F+G4)", "c60_correct": "Site-Heterogeneous (LG+C60+F+G4 PMSF)"})
        agg["Recovery_Pct"] = agg["Recovery_Rate"] * 100.0
        sns.barplot(data=agg, x="true_hypothesis", y="Recovery_Pct", hue="Model", palette=["#ff7f0e", "#2ca02c"], ax=ax2)
        ax2.set_ylim(0, 112)
        ax2.set_ylabel("True Topology Recovery Rate (%)", fontsize=10.5)
        ax2.set_xlabel("Generating Topology (AliSim LG+C60+F+G4 + Real Gap Mask)", fontsize=10.5)
        ax2.set_title("B. Parametric Simulation Control Benchmark", fontsize=11.5, fontweight="bold")
        ax2.tick_params(axis="x", rotation=12)
        ax2.legend(fontsize=8.5, loc="lower right")
    else:
        ax2.text(0.5, 0.5, "No simulation replicates completed", ha="center", va="center")

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run saturation analysis, AliSim parametric simulations, CSI scan, and synteny audit.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)

    super_faa = Path("data/trimmed/supermatrix_bmge.faa")
    ml_tree = Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile")
    if not ml_tree.exists():
        ml_tree = Path("results/trees/M2a_LG_C60_PMSF_iter1.treefile")
    clade_map = load_clade_map()

    print("=== [1/4] Computing Pairwise Saturation Curve (p-distance vs. ML patristic distance) ===")
    sat_df = compute_saturation_data(super_faa, ml_tree)
    sat_summary = (
        sat_df.groupby("pair_group")[["p_distance", "patristic_distance"]]
        .agg(["count", "mean", "median", "max"])
        .round(4)
    )
    for _d in ("results/diagnostics", "results/simulations", "results/qc", "results/figures"):
        Path(_d).mkdir(parents=True, exist_ok=True)
    sat_df.to_csv("results/diagnostics/saturation_pairs.tsv.gz", sep="\t", index=False, compression="gzip")
    sat_summary.to_csv("results/diagnostics/saturation_summary.tsv", sep="\t")
    print(sat_summary.to_string())

    print("\n=== [2/4] Running AliSim Parametric Simulation Control Benchmark ===")
    hyp_opt_dir = Path("results/hypothesis_tests/opt_trees")
    sim_targets = {
        "H1_Sister_All_Alpha_incl_Mag": hyp_opt_dir / "H1_Sister_All_Alpha_incl_Mag.treefile",
        "H4_Sister_Rickettsiales": hyp_opt_dir / "H4_Sister_Rickettsiales.treefile",
    }
    sim_df = run_simulation_control(super_faa, sim_targets, clade_map, Path("results/simulations"), max_cpus, n_reps=3)
    sim_df.to_csv("results/simulations/simulation_benchmark.tsv", sep="\t", index=False)

    print("\n=== [3/4] Scanning Cleaned Alignments for Conserved Signature Indels (CSIs) ===")
    csi_df = scan_conserved_indels(Path("data/alignments"), clade_map)
    csi_df.to_csv("results/qc/conserved_indels_scan.tsv", sep="\t", index=False)
    print(f"  -> Found {len(csi_df)} candidate clade-discriminating CSIs")
    if len(csi_df) > 0:
        print(csi_df["pattern"].value_counts().to_string())

    print("\n=== [4/4] Auditing Jakobid & Eukaryotic Mitochondrial Operon Synteny ===")
    syn_df = audit_jakobid_operon_synteny(Path("data/mitochondria/genbank"))
    syn_df.to_csv("results/qc/jakobid_operon_synteny.tsv", sep="\t", index=False)
    print(syn_df[["species", "total_cds", "has_bacterial_rnap_rpoBC", "has_str_operon_genes", "n_S10_spc_operon_genes"]].head(10).to_string(index=False))

    plot_saturation_and_sims(sat_df, sim_df, Path("results/figures/fig4_saturation_and_simulations.png"))
    print("\n[OK] Saved fig4_saturation_and_simulations.png and validation tables.")


if __name__ == "__main__":
    main()
