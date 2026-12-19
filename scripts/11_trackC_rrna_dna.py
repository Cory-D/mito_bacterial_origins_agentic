#!/usr/bin/env python3
"""
11_trackC_rrna_dna.py
=====================
TRACK C PRESSURE TEST: 16S + 23S Ribosomal RNA (Non-Coding DNA Alphabet).

Completely independent of protein-coding genetic codes, GARP/FYMINK codon bias,
and transmembrane hydrophobicity. Extracts 16S (SSU) and 23S (LSU) rRNA genes:
  - From all 23 slow-evolving eukaryotic mitochondrial GenBank records
    (data/mitochondria/genbank/*.gbk, rRNA features rns/rrnS and rnl/rrnL).
  - From all 107 GTDB v232 bacterial genome assemblies using Barrnap (<=10 CPUs).

Evaluates mitochondrial placement under four distinct nucleotide models:
  1. GTR+F+I+R4      (FreeRate stationary DNA)
  2. UNREST+FO+R4    (12-parameter time-nonreversible DNA)
  3. RY-Recoded DNA  (2-state Purine/Pyrimidine — immune to transition saturation)
  4. GHOST GTR+FO*H4 (Heterotachy DNA)
Plus formal constrained AU topology tests across H1–H10!

Outputs:
  - results/trackC_rrna_dna/trackC_rrna_summary.tsv
  - results/trackC_rrna_dna/trackC_model_summary.tsv
  - results/trackC_rrna_dna/trackC_hypothesis_tests.tsv
"""

from __future__ import annotations

import argparse
import concurrent.futures
import importlib.util
import os
import re
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import dendropy
import numpy as np
import pandas as pd
import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter


def run_barrnap_one(args: Tuple[str, Path, Path]) -> Tuple[str, Optional[str], Optional[str]]:
    """Extract longest 16S and 23S rRNA sequences from one bacterial assembly via Barrnap."""
    tid, fna_path, out_dir = args
    rrna_fa = out_dir / f"{tid}.rrna.fa"
    gff_path = out_dir / f"{tid}.rrna.gff"
    if not (rrna_fa.exists() and gff_path.exists() and rrna_fa.stat().st_size > 100):
        cmd = ["barrnap", "--kingdom", "bac", "--threads", "1", "--quiet", "--outseq", str(rrna_fa), str(fna_path)]
        with open(gff_path, "w") as gfh:
            subprocess.run(cmd, stdout=gfh, stderr=subprocess.DEVNULL)
    if not rrna_fa.exists() or rrna_fa.stat().st_size < 100:
        return (tid, None, None)

    # Map bedtools coordinate IDs ('contig:start0-end(strand)') to rRNA type from GFF3
    coord_to_type: Dict[str, str] = {}
    if gff_path.exists():
        for ln in gff_path.read_text(errors="ignore").splitlines():
            if ln.startswith("#") or not ln.strip():
                continue
            parts = ln.split("\t")
            if len(parts) < 9:
                continue
            seqid, start1, end1, strand, attrs = parts[0], int(parts[3]), int(parts[4]), parts[6], parts[8]
            key = f"{seqid}:{start1 - 1}-{end1}({strand})"
            if "16S_rRNA" in attrs or "SSU_rRNA" in attrs:
                coord_to_type[key] = "16S"
            elif "23S_rRNA" in attrs or "LSU_rRNA" in attrs:
                coord_to_type[key] = "23S"

    best_16, best_23 = None, None
    for rec in SeqIO.parse(rrna_fa, "fasta"):
        s = re.sub(r"[^ACGTN]", "N", str(rec.seq).upper())
        rtype = coord_to_type.get(rec.id)
        if rtype is None:
            # Fallback by header or canonical bacterial rRNA length
            hl = rec.id.lower()
            if hl.startswith("16s_rrna") or (1100 <= len(s) <= 1900):
                rtype = "16S"
            elif hl.startswith("23s_rrna") or (2200 <= len(s) <= 3600):
                rtype = "23S"
        if rtype == "16S" and 900 <= len(s) <= 2200:
            if best_16 is None or len(s) > len(best_16):
                best_16 = s
        elif rtype == "23S" and 1800 <= len(s) <= 4200:
            if best_23 is None or len(s) > len(best_23):
                best_23 = s
    return (tid, best_16, best_23)


def extract_mito_rrnas(gbk_dir: Path) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Extract rns (16S/SSU) and rnl (23S/LSU) rRNA sequences from mitochondrial GenBank files."""
    s16, s23 = {}, {}
    for gbk in sorted(gbk_dir.glob("*.gbk")):
        tid = gbk.stem
        for rec in SeqIO.parse(gbk, "genbank"):
            for feat in rec.features:
                if feat.type != "rRNA":
                    continue
                q = feat.qualifiers
                gene = " ".join(q.get("gene", []) + q.get("product", [])).lower()
                seq = re.sub(r"[^ACGTN]", "N", str(feat.extract(rec.seq)).upper())
                if any(k in gene for k in ["rns", "rrns", "small subunit", "16s", "12s", "ssu"]) and 700 <= len(seq) <= 3000:
                    if tid not in s16 or len(seq) > len(s16[tid]):
                        s16[tid] = seq
                elif any(k in gene for k in ["rnl", "rrnl", "large subunit", "23s", "16s large", "lsu"]) and 1500 <= len(seq) <= 5000:
                    if tid not in s23 or len(seq) > len(s23[tid]):
                        s23[tid] = seq
    return s16, s23


def ry_recode_fasta(in_faa: Path, out_faa: Path) -> None:
    """Recode DNA into 2-state Purine (R -> A) / Pyrimidine (Y -> C) alphabet."""
    rmap = {"A": "A", "G": "A", "R": "A", "C": "C", "T": "C", "U": "C", "Y": "C"}
    recs = []
    for r in SeqIO.parse(in_faa, "fasta"):
        s = "".join(rmap.get(ch, "-") for ch in str(r.seq).upper())
        recs.append(SeqRecord(Seq(s), id=r.id, description=""))
    SeqIO.write(recs, out_faa, "fasta")


def main() -> None:
    parser = argparse.ArgumentParser(description="Track C: 16S + 23S rRNA DNA pressure test.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    max_cpus, max_ram_gb, iq_mem_gb = load_compute_limits(args.config)
    ram_lim = make_ram_limiter(max_ram_gb)
    mem_flags = iqtree_mem_args(iq_mem_gb)
    seed = int(cfg["phylogenetics"]["random_seed"])

    res_dir = Path("results/trackC_rrna_dna")
    barr_dir = res_dir / "barrnap_raw"
    res_dir.mkdir(parents=True, exist_ok=True)
    barr_dir.mkdir(parents=True, exist_ok=True)

    # 1. Extract mitochondrial 16S + 23S rRNAs
    print("=== [TRACK C: STEP 1/4] Extracting 16S & 23S rRNA from 23 Mitochondrial GenBanks & 107 Bacteria ===")
    mito_16, mito_23 = extract_mito_rrnas(Path("data/mitochondria/genbank"))
    print(f"  [MITO] Extracted 16S from {len(mito_16)}/23 mtDNAs; 23S from {len(mito_23)}/23 mtDNAs")

    # Locate bacterial genomic .fna files from NCBI Datasets download
    prok_df = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t")
    data_root = Path("data/genomes/downloads/extracted/ncbi_dataset/data")
    b_jobs = []
    for _, row in prok_df.iterrows():
        acc_dir = data_root / row["ncbi_accession"]
        if acc_dir.exists():
            fnas = sorted(acc_dir.glob("*.fna"))
            if fnas:
                b_jobs.append((row["taxon_id"], fnas[0], barr_dir))

    bact_16, bact_23 = {}, {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for tid, s16, s23 in ex.map(run_barrnap_one, b_jobs):
            if s16:
                bact_16[tid] = s16
            if s23:
                bact_23[tid] = s23
    print(f"  [BACT] Extracted 16S from {len(bact_16)}/{len(b_jobs)} genomes; 23S from {len(bact_23)}/{len(b_jobs)} genomes")

    all_16 = {**bact_16, **mito_16}
    all_23 = {**bact_23, **mito_23}

    # 2. Align & BMGE-trim 16S and 23S separately, then concatenate
    print("\n=== [TRACK C: STEP 2/4] Aligning & BMGE-Trimming 16S + 23S rRNA DNA ===")
    trimmed_maps: Dict[str, Dict[str, str]] = {}
    for label, seq_dict in [("16S", all_16), ("23S", all_23)]:
        raw_p = res_dir / f"{label}.raw.fna"
        aln_p = res_dir / f"{label}.aln.fna"
        trm_p = res_dir / f"{label}.bmge.fna"
        SeqIO.write([SeqRecord(Seq(s), id=t, description="") for t, s in sorted(seq_dict.items())], raw_p, "fasta")
        with open(aln_p, "w") as out_fh:
            subprocess.run(["nice", "-n", "10", "mafft", "--thread", str(max_cpus), "--auto", "--quiet", str(raw_p)], stdout=out_fh, stderr=subprocess.DEVNULL)
        subprocess.run(["bmge", "-i", str(aln_p), "-t", "DNA", "-h", "0.55", "-g", "0.4", "-of", str(trm_p)], capture_output=True)
        d = {r.id: str(r.seq).upper() for r in SeqIO.parse(trm_p, "fasta")}
        trimmed_maps[label] = d
        alen = len(next(iter(d.values())))
        print(f"  [{label}] {len(d)} taxa | BMGE-trimmed = {alen} nt")

    # Keep taxa present in at least one rRNA (preferring both)
    kept_taxa = sorted(set(trimmed_maps["16S"]) | set(trimmed_maps["23S"]))
    len16 = len(next(iter(trimmed_maps["16S"].values())))
    len23 = len(next(iter(trimmed_maps["23S"].values())))
    super_fna = res_dir / "trackC_16S_23S_bmge.fna"
    out_recs = []
    for t in kept_taxa:
        s = trimmed_maps["16S"].get(t, "-" * len16) + trimmed_maps["23S"].get(t, "-" * len23)
        out_recs.append(SeqRecord(Seq(s), id=t, description=""))
    SeqIO.write(out_recs, super_fna, "fasta")

    ry_fna = res_dir / "trackC_16S_23S_RY.fna"
    ry_recode_fasta(super_fna, ry_fna)
    print(f"[TRACK C MATRIX] 16S+23S rRNA | {len(kept_taxa)} taxa ({sum(1 for t in kept_taxa if t.startswith('MIT_'))} mito) | {len16 + len23} nt")

    # Compute GC% of rRNA by clade
    spec5 = importlib.util.spec_from_file_location("phy_inf", Path(__file__).parent / "05_phylogenomic_inference.py")
    phy_inf = importlib.util.module_from_spec(spec5)
    assert spec5.loader is not None
    spec5.loader.exec_module(phy_inf)
    clade_map = phy_inf.load_clade_map()

    gc_rows = []
    for r in out_recs:
        s = str(r.seq)
        acgt = [c for c in s if c in "ACGT"]
        gc = 100.0 * sum(1 for c in acgt if c in "GC") / max(1, len(acgt))
        gc_rows.append({"taxon_id": r.id, "clade": clade_map.get(r.id, "unk"), "rrna_gc_pct": round(gc, 2)})
    gc_df = pd.DataFrame(gc_rows)
    gc_df.to_csv(res_dir / "trackC_rrna_gc_stats.tsv", sep="\t", index=False)

    # 3. Multi-Model DNA Inference (GTR+F+I+R4, UNREST+FO+R4, RY-recoded, GHOST GTR+FO*H4)
    print("\n=== [TRACK C: STEP 3/4] Multi-Model rRNA DNA Inference (<=10 CPUs, nice 10) ===")
    t_dir = res_dir / "trees"
    t_dir.mkdir(parents=True, exist_ok=True)
    runs = [
        ("TrackC_GTR_F_I_R4", super_fna, ["-st", "DNA", "-m", "GTR+F+I+R4", "-B", "1000", "-alrt", "1000", "-nstop", "50"]),
        ("TrackC_UNREST_FO_R4", super_fna, ["-st", "DNA", "-m", "UNREST+FO+R4", "--fast", "-alrt", "1000"]),
        ("TrackC_RY_Recoded", ry_fna, ["-st", "DNA", "-m", "F81+FO+R4", "-B", "1000", "-alrt", "1000", "-nstop", "50"]),
        ("TrackC_GHOST_GTR_H4", super_fna, ["-st", "DNA", "-m", "GTR+FO*H4", "--fast", "-alrt", "1000", "-safe"]),
    ]
    completed = []
    for idx, (lbl, fna_in, mflags) in enumerate(runs):
        pre = t_dir / lbl
        if phy_inf.run_iqtree(
            ["-s", str(fna_in), *mflags, *mem_flags, "-T", str(max_cpus), "--seed", str(seed + idx), "-pre", str(pre), "-redo"],
            lbl, max_cpus,
        ):
            completed.append((lbl, Path(f"{pre}.treefile")))

    sum_rows = []
    for lbl, tp in completed:
        r = phy_inf.classify_mito_placement(tp, clade_map)
        r["label"] = lbl
        sum_rows.append(r)
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(res_dir / "trackC_model_summary.tsv", sep="\t", index=False)
    print("\n=== [TRACK C] rRNA DNA MODEL SUMMARY ===")
    print(sum_df[["label", "n_taxa", "mito_monophyletic", "mito_sister_alrt", "mito_sister_ufboot", "placement_category"]].to_string(index=False))

    # 4. Constrained AU Tests on 16S+23S rRNA (GTR+F+I+R4)
    print("\n=== [TRACK C: STEP 4/4] Constrained Hypothesis AU Tests (16S+23S rRNA DNA) ===")
    spec6 = importlib.util.spec_from_file_location("s6", Path(__file__).parent / "06_hypothesis_tests_gfmix.py")
    s6 = importlib.util.module_from_spec(spec6)
    assert spec6.loader is not None
    spec6.loader.exec_module(s6)

    kept_set = set(kept_taxa)
    prok_k = prok_df[prok_df["taxon_id"].isin(kept_set)]
    mito_l = [t for t in kept_taxa if t.startswith("MIT_")]
    out_l = [t for t in kept_taxa if t.startswith("OUT_")]
    mag_l = [t for t in kept_taxa if t.startswith("MAG_")]
    alp_l = [t for t in kept_taxa if t.startswith("ALP_")]
    all_am = alp_l + mag_l

    def cl(xs: List[str]) -> str:
        return "(" + ",".join(xs) + ")"

    hyp_nwks = {
        "H1_Sister_All_Alpha_incl_Mag": f"({cl(out_l)},({cl(mito_l)},{cl(all_am)}));",
        "H2_Post_Magnetococcia": f"({cl(out_l)},({cl(mag_l)},({cl(mito_l)},{cl(alp_l)})));",
        "H3_Sister_Magnetococcia": f"({cl(out_l)},({cl(alp_l)},({cl(mito_l)},{cl(mag_l)})));",
    }
    for hn, tags in [
        ("H4_Sister_Rickettsiales", ["Rickettsiales"]),
        ("H5_Sister_Pelagibacterales", ["Pelagibacterales"]),
        ("H6_Sister_HIMB59", ["HIMB59"]),
        ("H7_Sister_Holosporales", ["Holosporales", "Paracaedibacterales", "Caedimonadales"]),
        ("H8_Sister_Iodidimonas", ["Iodidimonas"]),
        ("H9_Sister_Rhodospirillales", ["Rhodospirillales"]),
        ("H10_Sister_RsD84", ["Rs-D84"]),
    ]:
        tgt = prok_k[prok_k["clade_tag"].isin(tags)]["taxon_id"].tolist()
        if len(tgt) >= 2:
            other = [t for t in all_am if t not in set(tgt)]
            hyp_nwks[hn] = f"({cl(out_l)},({cl(other)},({cl(mito_l)},{cl(tgt)})));"

    opt_dir = res_dir / "opt_trees"
    c_dir = res_dir / "constraints"
    opt_dir.mkdir(parents=True, exist_ok=True)
    c_dir.mkdir(parents=True, exist_ok=True)

    opt_list: List[Tuple[str, Path]] = [("H0_TrackC_Unconstrained_GTR", t_dir / "TrackC_GTR_F_I_R4.treefile")]
    for idx, (hn, nwk) in enumerate(sorted(hyp_nwks.items())):
        cp = c_dir / f"{hn}.nwk"
        cp.write_text(nwk + "\n")
        pre = opt_dir / hn
        tf = Path(f"{pre}.treefile")
        if not tf.exists():
            subprocess.run(
                ["nice", "-n", "10", "iqtree3", "-s", str(super_fna), "-st", "DNA", "-m", "GTR+F+I+R4", *mem_flags, "-g", str(cp), "--fast", "-T", str(max_cpus), "--seed", str(seed + idx), "-pre", str(pre), "-redo"],
                env=low_prio_env(max_cpus), preexec_fn=ram_lim, capture_output=True, text=True,
            )
        if tf.exists():
            opt_list.append((hn, tf))

    trees_f = res_dir / "trackC_all_hyps.trees"
    trees_f.write_text("\n".join(tp.read_text().strip() for _, tp in opt_list if tp.exists()) + "\n")
    h_names = [h for h, tp in opt_list if tp.exists()]
    au_pre = res_dir / "TrackC_AU_GTR"
    subprocess.run(
        ["nice", "-n", "10", "iqtree3", "-s", str(super_fna), "-st", "DNA", "-m", "GTR+F+I+R4", *mem_flags, "-te", str(t_dir / "TrackC_GTR_F_I_R4.treefile"), "-z", str(trees_f), "-zb", "10000", "-au", "-zw", "-n", "0", "-T", str(max_cpus), "--seed", str(seed), "-pre", str(au_pre), "-redo"],
        env=low_prio_env(max_cpus), preexec_fn=ram_lim, capture_output=True, text=True,
    )
    au_df = s6.parse_iqtree_au_table(Path(f"{au_pre}.iqtree"), h_names)
    au_df.to_csv(res_dir / "trackC_hypothesis_tests.tsv", sep="\t", index=False)
    print(au_df.to_string(index=False))


if __name__ == "__main__":
    main()
