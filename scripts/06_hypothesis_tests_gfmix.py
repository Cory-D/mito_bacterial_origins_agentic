#!/usr/bin/env python3
"""
06_hypothesis_tests_gfmix.py
============================
Formally tests competing phylogenetic hypotheses for the origin of mitochondria
using BOTH:
  1. Stationary site-heterogeneous Maximum Likelihood topology tests in
     IQ-TREE 3 (Approximately Unbiased [AU], Kishino-Hasegawa [KH],
     Shimodaira-Hasegawa [SH], and weighted Expected Likelihood Weight [wELW]
     under full LG+C60+F+G4 mixture and GHOST LG+FO*H4).
  2. Non-stationary site-and-branch-heterogeneous likelihood evaluation via
     GFmix (Muñoz-Gómez, Susko & Roger 2022, Nature Ecology & Evolution),
     which adjusts C60 mixture amino-acid frequencies along every branch to
     account for lineage-specific GARP/FYMINK (GC/AT) compositional shifts.

Candidate Hypotheses Tested (constrained ML optimization under LG+C60+F+G4 PMSF):
  H1_Sister_All_Alpha_incl_Mag : Mitochondria sister to (Alphaproteobacteria + Magnetococcia)
  H2_Post_Magnetococcia        : Mitochondria sister to crown Alphaproteobacteria (outside Magnetococcia)
  H3_Sister_Magnetococcia      : Mitochondria sister to Magnetococcia
  H4_Sister_Rickettsiales      : Mitochondria nested as sister to Rickettsiales
  H5_Sister_Pelagibacterales   : Mitochondria nested as sister to Pelagibacterales (SAR11)
  H6_Sister_HIMB59             : Mitochondria nested as sister to HIMB59
  H7_Sister_Holosporales       : Mitochondria nested as sister to Holosporales s.l.
  H8_Sister_Iodidimonas        : Mitochondria nested as sister to Iodidimonas (Geiger et al. 2023)
  H9_Sister_Rhodospirillales   : Mitochondria nested as sister to Rhodospirillales
  H0_Unconstrained_C60_ML      : Best unconstrained LG+C60+F+G4 (Iter 2) ML tree

Outputs:
  - results/hypothesis_tests/topology_test_comparison.tsv
  - results/hypothesis_tests/gfmix_results.tsv
  - results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png
"""

from __future__ import annotations

import argparse
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import yaml
from Bio import SeqIO


def load_taxon_groups(supermatrix_faa: Path) -> Dict[str, List[str]]:
    """Classify kept taxa in the supermatrix into hypothesis constraint sets."""
    kept = [r.id for r in SeqIO.parse(supermatrix_faa, "fasta")]
    kept_set = set(kept)

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t")
    prok = prok[prok["taxon_id"].isin(kept_set)]

    groups: Dict[str, List[str]] = {
        "all_taxa": kept,
        "mito": [t for t in kept if t.startswith("MIT_")],
        "outgroups": [t for t in kept if t.startswith("OUT_")],
        "outgroups_strict": [t for t in kept if t.startswith("OUT_") and "MNWR01" not in t],
        "magnetococcia": [t for t in kept if t.startswith("MAG_")],
        "crown_alpha": [t for t in kept if t.startswith("ALP_")],
        "rickettsiales": prok[prok["clade_tag"] == "Rickettsiales"]["taxon_id"].tolist(),
        "pelagibacterales": prok[prok["clade_tag"] == "Pelagibacterales"]["taxon_id"].tolist(),
        "himb59": prok[prok["clade_tag"] == "HIMB59"]["taxon_id"].tolist(),
        "holosporales": prok[prok["clade_tag"].isin(["Holosporales", "Paracaedibacterales", "Caedimonadales"])]["taxon_id"].tolist(),
        "iodidimonas": prok[prok["clade_tag"] == "Iodidimonas"]["taxon_id"].tolist(),
        "rhodospirillales": prok[prok["clade_tag"] == "Rhodospirillales"]["taxon_id"].tolist(),
        "rs_d84": prok[prok["clade_tag"] == "Rs-D84"]["taxon_id"].tolist(),
    }
    return groups


def make_clade_str(taxa: List[str]) -> str:
    return "(" + ",".join(taxa) + ")"


def build_constraints(groups: Dict[str, List[str]], out_dir: Path) -> Dict[str, Path]:
    """
    Create multifurcating Newick constraint trees enforcing ONLY the target
    mitochondrial sister relationship while leaving all internal relationships
    free to optimize under ML.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    mito = groups["mito"]
    out = groups["outgroups"]
    mag = groups["magnetococcia"]
    alpha = groups["crown_alpha"]
    all_alpha_mag = alpha + mag

    def rest(excluded: List[str]) -> List[str]:
        ex = set(excluded)
        return [t for t in groups["all_taxa"] if t not in ex]

    hyp_newicks: Dict[str, str] = {}

    # H1: Mitochondria sister to ALL Alphaproteobacteria + Magnetococcia (stem-Alpha)
    hyp_newicks["H1_Sister_All_Alpha_incl_Mag"] = (
        f"({make_clade_str(out)},({make_clade_str(mito)},{make_clade_str(all_alpha_mag)}));"
    )

    # H2: Mitochondria branching AFTER Magnetococcia, sister to crown Alphaproteobacteria
    hyp_newicks["H2_Post_Magnetococcia"] = (
        f"({make_clade_str(out)},({make_clade_str(mag)},({make_clade_str(mito)},{make_clade_str(alpha)})));"
    )

    # H3: Mitochondria sister specifically to Magnetococcia
    hyp_newicks["H3_Sister_Magnetococcia"] = (
        f"({make_clade_str(out)},({make_clade_str(alpha)},({make_clade_str(mito)},{make_clade_str(mag)})));"
    )

    # H4–H9: Mitochondria nested inside crown Alphaproteobacteria as sister to specific clades
    nested_targets = [
        ("H4_Sister_Rickettsiales", groups["rickettsiales"]),
        ("H5_Sister_Pelagibacterales", groups["pelagibacterales"]),
        ("H6_Sister_HIMB59", groups["himb59"]),
        ("H7_Sister_Holosporales", groups["holosporales"]),
        ("H8_Sister_Iodidimonas", groups["iodidimonas"]),
        ("H9_Sister_Rhodospirillales", groups["rhodospirillales"]),
        ("H10_Sister_RsD84", groups["rs_d84"]),
    ]
    for hname, target in nested_targets:
        if len(target) < 2:
            continue
        other_alpha = [t for t in all_alpha_mag if t not in set(target)]
        # Unrooted multifurcating constraint: ((mito, target), other_alpha, outgroups)
        hyp_newicks[hname] = (
            f"({make_clade_str(out)},({make_clade_str(other_alpha)},({make_clade_str(mito)},{make_clade_str(target)})));"
        )

    paths: Dict[str, Path] = {}
    for hname, nwk in hyp_newicks.items():
        p = out_dir / f"{hname}.constraint.nwk"
        p.write_text(nwk + "\n")
        paths[hname] = p
    return paths


def optimize_constrained_trees(
    super_faa: Path,
    sitefreq: Path,
    constraints: Dict[str, Path],
    out_dir: Path,
    max_cpus: int,
    seed: int,
) -> Dict[str, Path]:
    """Optimize each constrained topology under LG+C60+F+G4 (PMSF) in IQ-TREE 3."""
    out_dir.mkdir(parents=True, exist_ok=True)
    opt_trees: Dict[str, Path] = {}
    for idx, (hname, c_path) in enumerate(constraints.items()):
        pre = out_dir / hname
        tfile = Path(f"{pre}.treefile")
        if tfile.exists() and tfile.stat().st_size > 50:
            print(f"  [CACHE] {hname} -> {tfile}")
            opt_trees[hname] = tfile
            continue
        print(f"  [OPT]   Optimizing {hname} under LG+C60+F+G4 (PMSF) ...")
        from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter
        _, max_ram_gb, iq_mem_gb = load_compute_limits()
        cmd = [
            "nice", "-n", "10", "iqtree3", "-s", str(super_faa),
            "-m", "LG+C60+F+G4", "-fs", str(sitefreq),
            "-g", str(c_path), "--fast",
            *iqtree_mem_args(iq_mem_gb),
            "-T", str(max_cpus), "--seed", str(seed + idx),
            "-pre", str(pre), "-redo",
        ]
        res = subprocess.run(cmd, env=low_prio_env(max_cpus), preexec_fn=make_ram_limiter(max_ram_gb), capture_output=True, text=True)
        if res.returncode == 0 and tfile.exists():
            opt_trees[hname] = tfile
        else:
            print(f"  [ERR]   Failed optimizing {hname}: {res.stderr[-400:]}")
    return opt_trees


def parse_iqtree_au_table(iqtree_file: Path, hyp_names: List[str]) -> pd.DataFrame:
    """Parse IQ-TREE 3 AU/KH/SH/wELW topology test table from .iqtree output."""
    text = iqtree_file.read_text()
    lines = text.splitlines()
    start_idx = None
    for i, ln in enumerate(lines):
        if "Tree" in ln and "logL" in ln and "p-AU" in ln:
            start_idx = i + 2  # skip dashed separator
            break
    if start_idx is None:
        return pd.DataFrame()

    rows = []
    for ln in lines[start_idx:]:
        if not ln.strip() or ln.startswith("---") or ln.startswith("deltaL"):
            break
        # Strip '+' / '-' significance flags so numeric columns align cleanly
        tokens = [tok for tok in ln.split() if tok not in ("+", "-")]
        if len(tokens) < 10:
            continue
        try:
            tree_idx = int(tokens[0]) - 1
            rows.append(
                {
                    "hypothesis": hyp_names[tree_idx] if 0 <= tree_idx < len(hyp_names) else f"Tree_{tree_idx+1}",
                    "logL": float(tokens[1]),
                    "deltaL": float(tokens[2]),
                    "bp_RELL": float(tokens[3]),
                    "p_KH": float(tokens[4]),
                    "p_SH": float(tokens[5]),
                    "c_ELW": float(tokens[8]) if len(tokens) >= 10 else np.nan,
                    "p_AU": float(tokens[9]) if len(tokens) >= 10 else float(tokens[-1]),
                }
            )
        except Exception:
            continue
    return pd.DataFrame(rows)


def extract_c60_params_from_iqtree(iqtree_file: Path) -> Tuple[float, np.ndarray]:
    """
    Robustly parse Gamma shape alpha and 61 mixture weights (F + C1..C60)
    from an IQ-TREE 3 full-mixture LG+C60+F+G4 .iqtree report.
    """
    txt = iqtree_file.read_text()
    m_alpha = re.search(r"Gamma shape alpha:\s*([0-9.eE+-]+)", txt)
    if not m_alpha:
        raise RuntimeError(f"Could not find Gamma shape alpha in {iqtree_file}")
    alpha = float(m_alpha.group(1))

    # Parse mixture table rows: "  1  F          1.000      0.0123    ..."
    # Weights appear after "Mixture model of substitution:" table header
    weights_f: Optional[float] = None
    weights_c: List[Tuple[int, float]] = []
    in_table = False
    for line in txt.splitlines():
        if "No" in line and "Component" in line and "Weight" in line:
            in_table = True
            continue
        if in_table:
            if not line.strip():
                if weights_c:
                    break
                continue
            parts = line.split()
            if len(parts) >= 4 and parts[0].isdigit():
                comp = parts[1]
                wt = float(parts[3])
                if comp == "F" or comp.startswith("F"):
                    weights_f = wt
                else:
                    # Extract class number if present (e.g. C1..C60)
                    m_c = re.search(r"(\d+)", comp)
                    cnum = int(m_c.group(1)) if m_c else len(weights_c) + 1
                    weights_c.append((cnum, wt))

    weights_c.sort(key=lambda x: x[0])
    # GFmix expects C1..C60 followed by F at the end (matching C60.aafreq.dat + empirical F row)
    wt_list = [w for _, w in weights_c]
    if weights_f is not None:
        wt_list.append(weights_f)
    wt_arr = np.array(wt_list, dtype=np.float64)
    wt_arr = wt_arr / wt_arr.sum()
    return alpha, wt_arr


def write_strict_phylip_and_map(super_faa: Path, out_phy: Path) -> Dict[str, str]:
    """
    Write strict sequential PHYLIP with exact 10-char padded short names
    ('T0001     ') as required by GFmix's rinterleave() & treecns C binaries.
    """
    records = list(SeqIO.parse(super_faa, "fasta"))
    nsites = len(records[0].seq)
    id_map: Dict[str, str] = {}
    with open(out_phy, "w") as fh:
        fh.write(f" {len(records)} {nsites}\n")
        for idx, rec in enumerate(records):
            short = f"T{idx:04d}"  # 5 chars, padded to 10 chars
            id_map[rec.id] = short
            fh.write(f"{short:<10s}{str(rec.seq)}\n")
    return id_map


def run_gfmix_on_tree(
    phy_path: Path,
    tree_path: Path,
    id_map: Dict[str, str],
    outgroup_ids: List[str],
    alpha: float,
    weights: np.ndarray,
    c60_freq_file: Path,
    gfmix_dir: Path,
    est_branch_lengths: bool = False,
) -> float:
    """
    Run the compiled GFmix C pipeline (treecns -> rert -> Fmatb in R -> alpha_est_mix_rt)
    cleanly in an isolated temp directory, returning the site-and-branch-heterogeneous
    log-likelihood under C60+F+G4+GFmix.
    """
    # Remap tree leaf labels to 5-char short IDs and remove node support labels
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    for nd in tree.internal_nodes():
        nd.label = None
    for lf in tree.leaf_node_iter():
        lf.taxon.label = id_map[lf.taxon.label]

    # 0-based indices of outgroup taxa in PHYLIP order (matching GFmix -r rootfile)
    short_order = [f"T{i:04d}" for i in range(len(id_map))]
    out_short = {id_map[t] for t in outgroup_ids if t in id_map}
    root_indices = [i for i, s in enumerate(short_order) if s in out_short]

    with tempfile.TemporaryDirectory(prefix="gfmix_run_") as tmpdir:
        tmp = Path(tmpdir)
        t_clean = tmp / "tree.nwk"
        tree.write(path=str(t_clean), schema="newick", suppress_rooting=True, suppress_internal_node_labels=True)

        wt_file = tmp / "weights.dat"
        np.savetxt(wt_file, weights, fmt="%.17e")
        root_file = tmp / "root_taxa.dat"
        root_file.write_text(" ".join(str(x) for x in root_indices) + "\n")

        # Run R helper reusing exact GFmix Fmatb() math from tools/gfmix/gfmix
        r_script = tmp / "eval_gfmix.R"
        est_flag = "TRUE" if est_branch_lengths else "FALSE"
        r_code = f"""
bindir <- "{gfmix_dir.resolve()}/"
treecns <- paste0(bindir, "treecns")
rert <- paste0(bindir, "rert")
mixc <- paste0(bindir, "alpha_est_mix_rt")

# Source helper functions directly from official gfmix script (lines 4-215)
gf_lines <- readLines(paste0(bindir, "gfmix"))
eval(parse(text = gf_lines[4:215]))

aal <- c("A", "R", "N", "D", "C", "Q", "E", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")
aall <- tolower(aal)

seqfile <- "{phy_path.resolve()}"
treefile <- "{t_clean.resolve()}"
frfile <- "{c60_freq_file.resolve()}"
wtfile <- "{wt_file.resolve()}"
taxa <- scan("{root_file.resolve()}", quiet=TRUE)
alpha <- {alpha:.10f}

system(paste(treecns, treefile, "tmp.utreecu -1 <", seqfile, "> tmp.names"))
utreec <- matrix(scan("tmp.utreecu", quiet=TRUE), ncol=4, byrow=TRUE)
root_node <- LocateRoot(utreec, taxa)
system(paste(rert, root_node, dim(utreec)[1]+1, "< tmp.utreecu > tmp.utreec"))
utreec <- matrix(scan("tmp.utreec", quiet=TRUE), ncol=4, byrow=TRUE)

fmat <- matrix(scan(frfile, quiet=TRUE), ncol=20, byrow=TRUE)
fr <- charfreq(rinterleave(seqfile, nchar=20, as.int=TRUE)$seq, nchar=20)
fmat <- rbind(fmat, fr)

wtc <- scan(wtfile, quiet=TRUE)
wtc <- wtc / sum(wtc)
nclass <- dim(fmat)[1]

l <- Fmatb(wtc, fmat, utreec, seqfile)
write(l$fa, file="tmp.fra", ncol=20)
write(format(wtc, digits=17, scientific=TRUE), ncol=1, file="tmp.wtfile")

cmdline <- paste(mixc, "-i", seqfile, "-a", alpha, "-u tmp.utreec -f tmp.fra -c", nclass, "-w tmp.wtfile")
if (!{est_flag}) cmdline <- paste(cmdline, "-n")
cmdline <- paste(cmdline, "> tmp.out")
system(cmdline)
lnl <- scan("tmp.out", n=1, quiet=TRUE)
cat(sprintf("GFMIX_LNL=%.10f\\n", lnl))
"""
        r_script.write_text(r_code)
        res = subprocess.run(["Rscript", str(r_script)], cwd=str(tmp), capture_output=True, text=True)
        m = re.search(r"GFMIX_LNL=([-0-9.eE+]+)", res.stdout)
        if not m:
            raise RuntimeError(f"GFmix failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
        return float(m.group(1))


def plot_hypothesis_comparison(df: pd.DataFrame, out_fig: Path) -> None:
    """Plot side-by-side delta-logL under Stationary C60+F+G4 vs Non-Stationary GFmix."""
    sns.set_theme(style="whitegrid", context="notebook")
    dfp = df.sort_values("gfmix_deltaL").copy()

    fig, axes = plt.subplots(1, 2, figsize=(16, 6.2), sharey=True)
    y_pos = np.arange(len(dfp))

    # Panel A: Stationary LG+C60+F+G4 (AU test p-values annotated)
    ax1 = axes[0]
    colors1 = ["#2ca02c" if p >= 0.05 else "#d62728" for p in dfp["p_AU"]]
    min_dl1 = float((-dfp["deltaL"]).min())
    ax1.barh(y_pos, -dfp["deltaL"], color=colors1, alpha=0.85, edgecolor="black", linewidth=0.5)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(dfp["hypothesis"], fontsize=9.5)
    ax1.set_xlim(min_dl1 * 1.24, 60)
    ax1.axvline(0, color="black", linewidth=0.8)
    ax1.set_xlabel("Log-Likelihood Difference vs. Best Stationary Tree  (ΔlnL ≤ 0)", fontsize=10.5)
    ax1.set_title("A. Stationary Site-Heterogeneous (LG+C60+F+G4)\n(Green: p-AU ≥ 0.05; Red: Rejected p-AU < 0.05)", fontsize=11, fontweight="bold")
    for i, (_, r) in enumerate(dfp.iterrows()):
        ax1.text(-r["deltaL"] - 25, i, f"p-AU={r['p_AU']:.3g}", va="center", ha="right", fontsize=8.5, color="black")

    # Panel B: Non-Stationary Site-and-Branch-Heterogeneous GFmix
    ax2 = axes[1]
    colors2 = ["#1f77b4" if dl <= 10.0 else "#ff7f0e" for dl in dfp["gfmix_deltaL"]]
    min_dl2 = float((-dfp["gfmix_deltaL"]).min())
    ax2.barh(y_pos, -dfp["gfmix_deltaL"], color=colors2, alpha=0.85, edgecolor="black", linewidth=0.5)
    ax2.set_xlim(min_dl2 * 1.22, 60)
    ax2.axvline(0, color="black", linewidth=0.8)
    ax2.set_xlabel("Log-Likelihood Difference vs. Best GFmix Tree  (ΔlnL ≤ 0)", fontsize=10.5)
    ax2.set_title("B. Site- & Branch-Heterogeneous GFmix (C60+F+G4+GFmix)\n(Corrects Lineage-Specific GARP/FYMINK Drift)", fontsize=11, fontweight="bold")
    for i, (_, r) in enumerate(dfp.iterrows()):
        ax2.text(-r["gfmix_deltaL"] - 25, i, f"Δ={-r['gfmix_deltaL']:.1f}", va="center", ha="right", fontsize=8.5, color="black")

    plt.tight_layout()
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run constrained ML AU tests and non-stationary GFmix hypothesis testing.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    seed = int(cfg["phylogenetics"]["random_seed"])

    super_faa = Path("data/trimmed/supermatrix_bmge.faa")
    sf_file = Path("results/trees/M2b_LG_C60_PMSF_iter2_sf.sitefreq")
    if not sf_file.exists():
        sf_file = Path("results/trees/M2a_LG_C60_PMSF_iter1_sf.sitefreq")
    best_unconstrained = Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile")
    if not best_unconstrained.exists():
        best_unconstrained = Path("results/trees/M2a_LG_C60_PMSF_iter1.treefile")

    hyp_dir = Path("results/hypothesis_tests")
    hyp_dir.mkdir(parents=True, exist_ok=True)

    groups = load_taxon_groups(super_faa)
    constraints = build_constraints(groups, hyp_dir / "constraints")

    print("\n=== STEP 1: Optimizing Constrained Hypothesis Topologies (LG+C60+F+G4 PMSF) ===")
    opt_trees = optimize_constrained_trees(super_faa, sf_file, constraints, hyp_dir / "opt_trees", max_cpus, seed)
    # Include the unconstrained best C60 ML tree as H0
    all_hyps: List[Tuple[str, Path]] = [("H0_Unconstrained_C60_ML", best_unconstrained)] + [
        (k, opt_trees[k]) for k in sorted(opt_trees.keys())
    ]

    # Combine all hypothesis trees into one multi-tree file for IQ-TREE AU test
    trees_file = hyp_dir / "all_hypotheses.trees"
    with open(trees_file, "w") as fh:
        for _, tp in all_hyps:
            fh.write(tp.read_text().strip() + "\n")
    hyp_names = [h for h, _ in all_hyps]

    # Step 2: Full-mixture LG+C60+F+G4 AU / KH / SH / wELW test in IQ-TREE 3
    print("\n=== STEP 2: Full-Mixture LG+C60+F+G4 Topology Tests (AU, KH, SH, wELW) ===")
    from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter
    _, max_ram_gb, iq_mem_gb = load_compute_limits()
    au_pre = hyp_dir / "AU_full_LG_C60_F_G4"
    au_iqtree = Path(f"{au_pre}.iqtree")
    if not au_iqtree.exists():
        cmd = [
            "nice", "-n", "10", "iqtree3", "-s", str(super_faa),
            "-m", "LG+C60+F+G4",
            "-te", str(best_unconstrained),
            "-z", str(trees_file),
            "-zb", "10000", "-au", "-zw", "-n", "0",
            *iqtree_mem_args(iq_mem_gb),
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(au_pre), "-redo",
        ]
        print("  [RUN]", " ".join(cmd))
        res = subprocess.run(cmd, env=low_prio_env(max_cpus), preexec_fn=make_ram_limiter(max_ram_gb), capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"IQ-TREE AU test failed:\n{res.stderr[-600:]}")

    au_df = parse_iqtree_au_table(au_iqtree, hyp_names)
    print(au_df.to_string(index=False))

    # Also run GHOST (heterotachy) AU test!
    print("\n=== STEP 2b: Heterotachy (GHOST LG+FO*H4) Topology Tests (AU) ===")
    ghost_pre = hyp_dir / "AU_GHOST_LG_H4"
    ghost_iqtree = Path(f"{ghost_pre}.iqtree")
    if not ghost_iqtree.exists():
        cmd = [
            "nice", "-n", "10", "iqtree3", "-s", str(super_faa),
            "-m", "LG+FO*H4", "-safe",
            "-te", str(best_unconstrained),
            "-z", str(trees_file),
            "-zb", "10000", "-au", "-zw", "-n", "0",
            *iqtree_mem_args(iq_mem_gb),
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(ghost_pre), "-redo",
        ]
        print("  [RUN]", " ".join(cmd))
        subprocess.run(cmd, env=low_prio_env(max_cpus), preexec_fn=make_ram_limiter(max_ram_gb), capture_output=True, text=True)
    ghost_df = parse_iqtree_au_table(ghost_iqtree, hyp_names) if ghost_iqtree.exists() else pd.DataFrame()
    if len(ghost_df) > 0:
        ghost_df = ghost_df.rename(columns={"logL": "ghost_logL", "deltaL": "ghost_deltaL", "p_AU": "ghost_p_AU"})[
            ["hypothesis", "ghost_logL", "ghost_deltaL", "ghost_p_AU"]
        ]

    # Step 3: Non-stationary site-and-branch-heterogeneous GFmix evaluation
    print("\n=== STEP 3: Site- & Branch-Heterogeneous GFmix Evaluation (C60+F+G4+GFmix) ===")
    alpha, weights = extract_c60_params_from_iqtree(au_iqtree)
    print(f"  [GFMIX] Parsed from full LG+C60+F+G4 fit: alpha={alpha:.4f}, n_classes={len(weights)}")

    strict_phy = hyp_dir / "supermatrix_gfmix_strict.phy"
    id_map = write_strict_phylip_and_map(super_faa, strict_phy)
    pd.DataFrame([{"taxon_id": k, "short_id": v} for k, v in id_map.items()]).to_csv(
        hyp_dir / "gfmix_taxon_id_map.tsv", sep="\t", index=False
    )

    gfmix_dir = Path("tools/gfmix")
    c60_freq = gfmix_dir / "C60.aafreq.dat"

    # Evaluate GFmix likelihood for every hypothesis tree (using parallel CPU workers <= max_cpus!)
    gf_rows = []
    for hname, tpath in all_hyps:
        # Use strict Gammaproteobacteria + Zetaproteobacteria outgroups as the root split
        # Wait: ensure the root split exists in the tree; fall back to full outgroups if needed
        try:
            lnl_gf = run_gfmix_on_tree(
                strict_phy, tpath, id_map, groups["outgroups"], alpha, weights, c60_freq, gfmix_dir, est_branch_lengths=False
            )
        except Exception as exc:
            print(f"  [WARN] GFmix root with full outgroups failed for {hname} ({exc}); retrying with strict outgroups ...")
            lnl_gf = run_gfmix_on_tree(
                strict_phy, tpath, id_map, groups["outgroups_strict"], alpha, weights, c60_freq, gfmix_dir, est_branch_lengths=False
            )
        print(f"  [GFMIX] {hname:32s}: lnL_GFmix = {lnl_gf:.4f}")
        gf_rows.append({"hypothesis": hname, "gfmix_logL": lnl_gf})

    gf_df = pd.DataFrame(gf_rows)
    best_gf = gf_df["gfmix_logL"].max()
    gf_df["gfmix_deltaL"] = best_gf - gf_df["gfmix_logL"]
    gf_df["gfmix_rank"] = gf_df["gfmix_deltaL"].rank(method="min").astype(int)
    gf_df.to_csv(hyp_dir / "gfmix_results.tsv", sep="\t", index=False)

    # Merge Stationary AU + GHOST AU + GFmix into one master comparison table
    merged = au_df.merge(gf_df, on="hypothesis", how="outer")
    if len(ghost_df) > 0:
        merged = merged.merge(ghost_df, on="hypothesis", how="outer")
    merged = merged.sort_values("gfmix_deltaL")
    merged.to_csv(hyp_dir / "topology_test_comparison.tsv", sep="\t", index=False)

    print("\n=== MASTER HYPOTHESIS COMPARISON (Stationary C60 vs GHOST vs Non-Stationary GFmix) ===")
    print(merged.to_string(index=False))

    plot_hypothesis_comparison(merged, Path("results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png"))
    print("\n[OK] Saved results/hypothesis_tests/topology_test_comparison.tsv and fig3")


if __name__ == "__main__":
    main()
