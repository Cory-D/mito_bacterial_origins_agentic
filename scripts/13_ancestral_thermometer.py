#!/usr/bin/env python3
"""
13_ancestral_thermometer.py
===========================
EXPLORATORY ANALYSIS: Genomic & Ancestral-Sequence-Reconstruction (ASR)
"Molecular Thermometers" for Testing the Thermogenic ("Heat-Providing")
Protomitochondrion Hypothesis (e.g., Dunn 2017, J. Mol. Evol.).

Computes four complementary thermal-adaptation proxies across BOTH extant
clades AND IQ-TREE 3 maximum-likelihood Ancestral Sequence Reconstructions
(--asr) at deep evolutionary nodes (Root of Alphaproteobacteria+Magnetococcia,
Crown Alphaproteobacteria, Magnetococcia, and LECA / Mitochondrial stem):

  1. CvP Bias = freq(D,E,K,R) - freq(N,Q,S,T)  [Suhre & Claverie 2003]
     Robust to genomic GC/AT drift; increases in thermophiles/hyperthermophiles
     as salt bridges replace heat-labile polar uncharged residues (N, Q).
  2. (E+K)/(Q+H) Ratio  [Farias & Bonato 2003]
     Tracks thermal deamidation resistance.
  3. Raw IVYWREL & GC-Residualized IVYWREL  [Zeldovich et al. 2007]
     Explicitly regresses out GARP/FYMINK across bacteria so AT-rich mesophiles
     (like Rickettsia) cannot mimic thermophily.
  4. 16S+23S rRNA GC% (Track C)  [Galtier & Lobry 1997; Boussau et al. 2008]
     Non-coding RNA thermal stability metric decoupled from protein codon bias.

Strictly CPU-only, lightweight (< 1 GiB RAM, <= 10 CPUs, nice -n 10).

Outputs:
  - results/thermometer/ancestral_thermometer_proteins.tsv
  - results/thermometer/ancestral_thermometer_rrna.tsv
  - results/figures/fig9_ancestral_thermometer.png
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import SeqIO

from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter

AA_SET = set("ACDEFGHIKLMNPQRSTVWY")
IVYWREL = set("IVYWREL")
CHARGED = set("DEKR")
POLAR_UNCHARGED = set("NQST")
GARP = set("GARP")
FYMINK = set("FYMINK")


def protein_thermo_metrics(seq: str) -> Dict[str, float]:
    """Compute CvP, (E+K)/(Q+H), IVYWREL, and GARP/FYMINK on a protein sequence."""
    valid = [c for c in seq.upper() if c in AA_SET]
    n = max(1, len(valid))
    f_ivywrel = sum(1 for c in valid if c in IVYWREL) / n
    f_charged = sum(1 for c in valid if c in CHARGED) / n
    f_polar = sum(1 for c in valid if c in POLAR_UNCHARGED) / n
    cvp = f_charged - f_polar
    ek = sum(1 for c in valid if c in ("E", "K"))
    qh = sum(1 for c in valid if c in ("Q", "H"))
    ek_qh = ek / max(1, qh)
    g = sum(1 for c in valid if c in GARP)
    f = sum(1 for c in valid if c in FYMINK)
    gf_ratio = g / max(1, f)
    return {
        "n_aa": len(valid),
        "ivywrel_pct": round(100.0 * f_ivywrel, 3),
        "cvp_pct": round(100.0 * cvp, 3),
        "ek_qh_ratio": round(ek_qh, 4),
        "garp_fymink": round(gf_ratio, 4),
    }


def dna_gc_pct(seq: str) -> Tuple[int, float]:
    valid = [c for c in seq.upper() if c in "ACGT"]
    n = len(valid)
    gc = 100.0 * sum(1 for c in valid if c in "GC") / max(1, n)
    return n, round(gc, 3)


def parse_iqtree_state_file(state_path: Path) -> Dict[str, str]:
    """Parse IQ-TREE .state file into {NodeName: ML_ancestral_sequence}."""
    node_chars: Dict[str, List[str]] = {}
    with open(state_path) as fh:
        for ln in fh:
            if ln.startswith("#") or ln.startswith("Node\t") or ln.startswith("Node ") or not ln.strip():
                continue
            parts = ln.split("\t")
            if len(parts) < 3:
                parts = ln.split()
            nd, state = parts[0], parts[2]
            node_chars.setdefault(nd, []).append(state)
    return {nd: "".join(chars) for nd, chars in node_chars.items()}


def run_asr_and_extract_nodes(
    aln_path: Path,
    tree_path: Path,
    model: str,
    stype: str,
    pre: Path,
    euk_prefix: str,
    max_cpus: int,
    max_ram_gb: int,
    iq_mem_gb: int,
) -> Tuple[Optional[Path], Dict[str, str]]:
    """Run IQ-TREE 3 --asr on a fixed tree and return (.treefile, {NodeName: seq})."""
    state_f = Path(f"{pre}.state")
    tree_out = Path(f"{pre}.treefile")
    if not (state_f.exists() and tree_out.exists()):
        cmd = [
            "nice", "-n", "10", "iqtree3",
            "-s", str(aln_path), "-st", stype, "-m", model,
            "-te", str(tree_path), "-asr", "-n", "0",
            *iqtree_mem_args(iq_mem_gb),
            "-T", str(max_cpus), "--seed", "42",
            "-pre", str(pre), "-redo",
        ]
        print(f"  [ASR] Running {pre.name} ({model}) ...")
        res = subprocess.run(
            cmd, env=low_prio_env(max_cpus), preexec_fn=make_ram_limiter(max_ram_gb),
            capture_output=True, text=True,
        )
        if res.returncode != 0 or not state_f.exists():
            print(f"  [WARN] ASR failed for {pre.name}: {res.stderr[-300:]}")
            return None, {}
    return tree_out, parse_iqtree_state_file(state_f)


def identify_key_ancestral_nodes(asr_tree_path: Path, euk_prefix: str) -> Dict[str, str]:
    """
    Map biological ancestral clades to exact IQ-TREE Node IDs (e.g., Node14)
    by matching exact bipartition leaf sets on the unrooted ASR tree (avoids
    DendroPy reroot_at_edge clearing internal node labels!).
    """
    t = dendropy.Tree.get(path=str(asr_tree_path), schema="newick", preserve_underscores=True)
    all_leaves = {lf.taxon.label for lf in t.leaf_node_iter()}

    euk_set = {x for x in all_leaves if x.startswith(euk_prefix)}
    mag_set = {x for x in all_leaves if x.startswith("MAG_")}
    alp_set = {x for x in all_leaves if x.startswith("ALP_")}
    am_set = alp_set | mag_set

    # Map every internal node with a 'NodeX' label to its two complementary split sides
    node_splits: List[Tuple[str, set, set]] = []
    for nd in t.internal_nodes():
        if nd.label and str(nd.label).startswith("Node"):
            side1 = {lf.taxon.label for lf in nd.leaf_iter()}
            side2 = all_leaves - side1
            node_splits.append((str(nd.label), side1, side2))

    def best_matching_node(target: set) -> Optional[str]:
        if len(target) < 2:
            return None
        best_jacc, best_lbl = 0.0, None
        for lbl, s1, s2 in node_splits:
            for s in (s1, s2):
                inter = len(s & target)
                union = len(s | target)
                jacc = inter / max(1, union)
                if jacc > best_jacc:
                    best_jacc = jacc
                    best_lbl = lbl
        return best_lbl if best_jacc >= 0.85 else None

    mapping: Dict[str, str] = {}
    for name, tset in [
        ("Anc_LECA_Mitochondria", euk_set),
        ("Anc_Magnetococcia", mag_set),
        ("Anc_Crown_Alphaproteobacteria", alp_set),
        ("Anc_Alpha_plus_Magnetococcia", am_set),
    ]:
        lbl = best_matching_node(tset)
        if lbl:
            mapping[name] = lbl
    return mapping


def analyze_protein_track(
    track_name: str,
    aln_path: Path,
    tree_path: Path,
    euk_prefix: str,
    out_dir: Path,
    max_cpus: int,
    max_ram_gb: int,
    iq_mem_gb: int,
) -> pd.DataFrame:
    """Compute extant + ASR thermometer metrics and GC-residualized IVYWREL for one protein track."""
    if not (aln_path.exists() and tree_path.exists()):
        print(f"  [SKIP] {track_name}: missing alignment or tree")
        return pd.DataFrame()

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    recs = list(SeqIO.parse(aln_path, "fasta"))

    rows = []
    # Extant tips
    for r in recs:
        m = protein_thermo_metrics(str(r.seq))
        if r.id.startswith(euk_prefix):
            grp = "Extant_Eukaryotes_Mito"
        elif r.id.startswith("MAG_"):
            grp = "Extant_Magnetococcia"
        elif r.id.startswith("OUT_"):
            grp = "Extant_Outgroups"
        elif r.id in prok.index and prok.loc[r.id, "clade_tag"] == "Rickettsiales":
            grp = "Extant_Rickettsiales"
        elif r.id in prok.index and prok.loc[r.id, "clade_tag"] in ("Pelagibacterales", "HIMB59"):
            grp = "Extant_Pelagibacterales_HIMB59"
        elif r.id in prok.index and prok.loc[r.id, "clade_tag"] == "Iodidimonas":
            grp = "Extant_Iodidimonas"
        else:
            grp = "Extant_Other_Alphaproteobacteria"
        rows.append({"track": track_name, "entity": r.id, "group": grp, "is_ancestral": False, **m})

    # Ancestral Sequence Reconstruction via IQ-TREE 3 (--asr under LG+F+G4)
    asr_tree, node_seqs = run_asr_and_extract_nodes(
        aln_path, tree_path, "LG+F+G4", "AA", out_dir / f"asr_{track_name}",
        euk_prefix, max_cpus, max_ram_gb, iq_mem_gb,
    )
    if asr_tree and node_seqs:
        key_nodes = identify_key_ancestral_nodes(asr_tree, euk_prefix)
        for label, nid in key_nodes.items():
            if nid in node_seqs:
                m = protein_thermo_metrics(node_seqs[nid])
                rows.append({"track": track_name, "entity": nid, "group": label, "is_ancestral": True, **m})

    df = pd.DataFrame(rows)
    # Fit linear regression of IVYWREL ~ GARP/FYMINK on extant bacteria to compute GC-residualized IVYWREL!
    bact = df[(~df["is_ancestral"]) & (df["group"] != "Extant_Eukaryotes_Mito")]
    if len(bact) >= 10:
        slope, intercept = np.polyfit(bact["garp_fymink"], bact["ivywrel_pct"], 1)
        df["ivywrel_gc_residual"] = (df["ivywrel_pct"] - (slope * df["garp_fymink"] + intercept)).round(3)
    else:
        df["ivywrel_gc_residual"] = np.nan
    return df


def analyze_rrna_track(
    aln_path: Path,
    tree_path: Path,
    out_dir: Path,
    max_cpus: int,
    max_ram_gb: int,
    iq_mem_gb: int,
) -> pd.DataFrame:
    """Compute extant + ASR 16S+23S rRNA GC% across clades and ancestral nodes."""
    if not (aln_path.exists() and tree_path.exists()):
        print("  [SKIP] Track C rRNA thermometer: missing alignment or tree")
        return pd.DataFrame()

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    rows = []
    for r in SeqIO.parse(aln_path, "fasta"):
        n_nt, gc = dna_gc_pct(str(r.seq))
        if r.id.startswith("MIT_"):
            grp = "Extant_Mitochondria"
        elif r.id.startswith("MAG_"):
            grp = "Extant_Magnetococcia"
        elif r.id.startswith("OUT_"):
            grp = "Extant_Outgroups"
        elif r.id in prok.index and prok.loc[r.id, "clade_tag"] == "Rickettsiales":
            grp = "Extant_Rickettsiales"
        elif r.id in prok.index and prok.loc[r.id, "clade_tag"] in ("Pelagibacterales", "HIMB59"):
            grp = "Extant_Pelagibacterales_HIMB59"
        else:
            grp = "Extant_Other_Alphaproteobacteria"
        rows.append({"entity": r.id, "group": grp, "is_ancestral": False, "n_nt": n_nt, "rrna_gc_pct": gc})

    asr_tree, node_seqs = run_asr_and_extract_nodes(
        aln_path, tree_path, "GTR+F+I+R4", "DNA", out_dir / "asr_TrackC_rRNA",
        "MIT_", max_cpus, max_ram_gb, iq_mem_gb,
    )
    if asr_tree and node_seqs:
        key_nodes = identify_key_ancestral_nodes(asr_tree, "MIT_")
        for label, nid in key_nodes.items():
            if nid in node_seqs:
                n_nt, gc = dna_gc_pct(node_seqs[nid])
                rows.append({"entity": nid, "group": label, "is_ancestral": True, "n_nt": n_nt, "rrna_gc_pct": gc})
    return pd.DataFrame(rows)


def plot_thermometer_summary(prot_df: pd.DataFrame, rrna_df: pd.DataFrame, out_fig: Path) -> None:
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.2))

    # Panel A: CvP Bias (Charged - Polar Uncharged) across Track A Soluble & Track B Nuclear-EGT
    ax1 = axes[0]
    if len(prot_df) > 0:
        agg = prot_df.groupby(["track", "group", "is_ancestral"])["cvp_pct"].mean().reset_index()
        sns.barplot(data=agg, y="group", x="cvp_pct", hue="track", palette=["#1f77b4", "#2ca02c"], ax=ax1)
        ax1.axvline(0, color="black", linestyle="--", linewidth=0.8)
        ax1.set_xlim(-0.5, 16.8)
        ax1.set_xlabel("CvP Bias (%): (D+E+K+R) − (N+Q+S+T)  [Higher = Warmer]", fontsize=9.8)
        ax1.set_ylabel("")
        ax1.set_title("A. GC-Independent Protein Thermometer (CvP)\nExtant Clades vs. Reconstructed Ancestors", fontsize=10.8, fontweight="bold")
        ax1.legend(title="Proteome Track", fontsize=7.8, loc="lower right", framealpha=0.95)

    # Panel B: GC-Residualized IVYWREL (AT-bias removed!)
    ax2 = axes[1]
    if len(prot_df) > 0:
        agg2 = prot_df.groupby(["track", "group"])["ivywrel_gc_residual"].mean().reset_index()
        sns.barplot(data=agg2, y="group", x="ivywrel_gc_residual", hue="track", palette=["#1f77b4", "#2ca02c"], ax=ax2)
        ax2.axvline(0, color="black", linestyle="--", linewidth=0.8)
        ax2.set_xlabel("GC-Residualized IVYWREL (%)  [AT-Bias Controlled]", fontsize=9.8)
        ax2.set_ylabel("")
        ax2.set_title("B. GC-Controlled IVYWREL Residual\n(Positive = Warmer Than Expected for GC%)", fontsize=10.8, fontweight="bold")
        ax2.legend(title="Proteome Track", fontsize=8.2)

    # Panel C: 16S+23S rRNA GC% (Extant vs. Ancestral Nodes)
    ax3 = axes[2]
    if len(rrna_df) > 0:
        agg3 = rrna_df.groupby(["group", "is_ancestral"])["rrna_gc_pct"].mean().reset_index().sort_values("rrna_gc_pct")
        colors = ["#d62728" if a else "#555555" for a in agg3["is_ancestral"]]
        ax3.barh(np.arange(len(agg3)), agg3["rrna_gc_pct"], color=colors, alpha=0.85, edgecolor="black", linewidth=0.5)
        ax3.set_yticks(np.arange(len(agg3)))
        ax3.set_yticklabels(agg3["group"], fontsize=9)
        ax3.set_xlabel("16S + 23S rRNA GC Content (%)  [Red = Ancestral ASR]", fontsize=9.8)
        ax3.set_title("C. Non-Coding rRNA GC% Thermometer\n(Decoupled from Protein Codon Bias)", fontsize=10.8, fontweight="bold")
        ax3.set_xlim(30, 65)

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Exploratory Ancestral Molecular Thermometer Analysis.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    max_cpus, max_ram_gb, iq_mem_gb = load_compute_limits(args.config)
    out_dir = Path("results/thermometer")
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"=== [EXPLORATORY] Ancestral Molecular Thermometer Audit (<= {max_cpus} CPUs, -mem {iq_mem_gb}G) ===")
    df_a = analyze_protein_track(
        "TrackA_Soluble_mtDNA",
        Path("data/trimmed/supermatrix_soluble.faa"),
        Path("results/perturbation/G02_soluble.treefile"),
        "MIT_", out_dir, max_cpus, max_ram_gb, iq_mem_gb,
    )
    df_b = analyze_protein_track(
        "TrackB_Nuclear_EGT",
        Path("results/trackB_nuclear_egt/trackB_supermatrix_bmge.faa"),
        Path("results/trackB_nuclear_egt/trees/TrackB_LG_C60_PMSF.treefile"),
        "EUK_", out_dir, max_cpus, max_ram_gb, iq_mem_gb,
    )
    prot_df = pd.concat([d for d in [df_a, df_b] if len(d) > 0], ignore_index=True)
    prot_df.to_csv(out_dir / "ancestral_thermometer_proteins.tsv", sep="\t", index=False)

    if len(prot_df) > 0:
        print("\n=== PROTEIN THERMOMETER SUMMARY (GROUP MEANS) ===")
        print(
            prot_df.groupby(["track", "group"])[["cvp_pct", "ek_qh_ratio", "ivywrel_pct", "ivywrel_gc_residual", "garp_fymink"]]
            .mean()
            .round(3)
            .to_string()
        )

    rrna_df = analyze_rrna_track(
        Path("results/trackC_rrna_dna/trackC_16S_23S_bmge.fna"),
        Path("results/trackC_rrna_dna/trees/TrackC_GTR_F_I_R4.treefile"),
        out_dir, max_cpus, max_ram_gb, iq_mem_gb,
    )
    rrna_df.to_csv(out_dir / "ancestral_thermometer_rrna.tsv", sep="\t", index=False)
    if len(rrna_df) > 0:
        print("\n=== 16S+23S rRNA GC% THERMOMETER SUMMARY ===")
        print(rrna_df.groupby(["group", "is_ancestral"])["rrna_gc_pct"].agg(["count", "mean"]).round(2).to_string())

    plot_thermometer_summary(prot_df, rrna_df, Path("results/figures/fig9_ancestral_thermometer.png"))
    print("\n[OK] Saved results/thermometer/* and results/figures/fig9_ancestral_thermometer.png")


if __name__ == "__main__":
    main()
