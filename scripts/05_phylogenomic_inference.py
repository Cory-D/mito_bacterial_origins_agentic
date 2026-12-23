#!/usr/bin/env python3
"""
05_phylogenomic_inference.py
============================
Runs the flagship multi-model phylogenomic inference comparisons using IQ-TREE 3
(strictly CPU-only, capped at compute.max_cpus from config/config.yaml, and
executed at nice -n 10 to avoid competing with higher-priority server jobs).

Flagship Models Compared:
  M1.  Baseline Site-Homogeneous:        LG+F+G4 (+ empirical site rates --rate)
  M2a. Site-Heterogeneous PMSF (Iter 1): LG+C60+F+G4 (guide tree = M1)
  M2b. Site-Heterogeneous PMSF (Iter 2): LG+C60+F+G4 (guide tree = M2a; removes guide bias)
  M2c. Linked Exchangeability Mixture:   ELM+C60+G4  (PMSF; Baños et al. 2024)
  M3.  Heterotachy Model (GHOST):        LG+FO*H4    (Crotty et al. 2020)
  M4.  Trimming Sensitivity:             ClipKIT alignment under LG+C60+F+G4 (PMSF)

Supports automatic IQ-TREE checkpoint resumption (if .ckp.gz exists and final
.iqtree is absent) so interrupted long runs never lose progress.

Outputs:
  - results/trees/M*.*
  - results/trees/flagship_model_summary.tsv
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import dendropy
import pandas as pd
import yaml


def build_low_prio_env(max_cpus: int) -> Dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(max_cpus)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    return env


def is_iqtree_complete(prefix: Path) -> bool:
    """True only if .iqtree report AND .treefile exist and contain final log-likelihood."""
    iq = Path(f"{prefix}.iqtree")
    tf = Path(f"{prefix}.treefile")
    if not (iq.exists() and tf.exists() and tf.stat().st_size > 50):
        return False
    return "Log-likelihood of the tree:" in iq.read_text(errors="ignore")


def run_iqtree(args: List[str], label: str, max_cpus: int) -> bool:
    """Execute IQ-TREE 3 at nice -n 10, resuming from checkpoint when present."""
    pre_idx = args.index("-pre") + 1
    prefix = Path(args[pre_idx])
    if is_iqtree_complete(prefix):
        print(f"  [CACHE] {label} -> {prefix}.treefile already complete")
        return True

    ckp = Path(f"{prefix}.ckp.gz")
    cmd_args = [a for a in args if a != "-redo"] if ckp.exists() else list(args)
    if ckp.exists():
        print(f"  [RESUME] {label} resuming from checkpoint {ckp} ({max_cpus} CPUs, nice 10)")
    else:
        print(f"  [RUN]    {label}: iqtree3 {' '.join(cmd_args)} ({max_cpus} CPUs, nice 10)")

    from resource_guard import iqtree_mem_args, load_compute_limits, make_ram_limiter
    _, max_ram_gb, iq_mem_gb = load_compute_limits()
    if "-mem" not in cmd_args:
        cmd_args = cmd_args + iqtree_mem_args(iq_mem_gb)

    res = subprocess.run(
        ["nice", "-n", "10", "iqtree3"] + cmd_args,
        env=build_low_prio_env(max_cpus),
        preexec_fn=make_ram_limiter(max_ram_gb),
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 or not is_iqtree_complete(prefix):
        print(f"  [ERR]    {label} failed (rc={res.returncode}): {res.stderr[-500:]}")
        return False
    return True


def run_pmsf_pipeline(
    aln_path: Path,
    out_prefix: Path,
    guide_tree: Optional[Path],
    model: str,
    max_cpus: int,
    seed: int,
    ufboot: int = 1000,
    alrt: int = 1000,
    fast_mode: bool = False,
) -> Optional[Path]:
    """Run 2-step PMSF sitefreq profile estimation + ML tree search in IQ-TREE 3."""
    final_tree = Path(f"{out_prefix}.treefile")
    if is_iqtree_complete(out_prefix):
        print(f"  [CACHE] PMSF {out_prefix.name} already complete")
        return final_tree

    # Step 0: Fast LG+F+G4 guide tree if not provided
    if guide_tree is None or not guide_tree.exists():
        g_pre = Path(f"{out_prefix}_guide")
        ok = run_iqtree(
            [
                "-s", str(aln_path), "-m", "LG+F+G4",
                "-T", str(max_cpus), "--fast", "--seed", str(seed),
                "-pre", str(g_pre), "-redo",
            ],
            f"{out_prefix.name} (guide)",
            max_cpus,
        )
        if not ok:
            return None
        guide_tree = Path(f"{g_pre}.treefile")

    # Step 1: Compute PMSF sitefreq profiles on guide tree
    sf_pre = Path(f"{out_prefix}_sf")
    sitefreq = Path(f"{sf_pre}.sitefreq")
    if not (sitefreq.exists() and sitefreq.stat().st_size > 100):
        from resource_guard import iqtree_mem_args, load_compute_limits, make_ram_limiter
        _, max_ram_gb, iq_mem_gb = load_compute_limits()
        # +R6 (6 FreeRate classes x C60) allocates an extra ~7 GiB EM buffer;
        # cap -mem at 12G so total virtual address space stays comfortably under 24 GiB.
        sf_mem_gb = min(iq_mem_gb, 12) if "+R6" in model else iq_mem_gb
        cmd_sf = [
            "nice", "-n", "10", "iqtree3",
            "-s", str(aln_path), "-m", model,
            "-ft", str(guide_tree), "-n", "0",
            *iqtree_mem_args(sf_mem_gb),
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(sf_pre), "-redo",
        ]
        print(f"  [RUN]    {out_prefix.name} (sitefreq {model}, {max_cpus} CPUs, -mem {sf_mem_gb}G, nice 10)")
        res_sf = subprocess.run(
            cmd_sf,
            env=build_low_prio_env(max_cpus),
            preexec_fn=make_ram_limiter(max_ram_gb),
            capture_output=True,
            text=True,
        )
        if res_sf.returncode != 0 or not sitefreq.exists():
            print(f"  [ERR]    {out_prefix.name} sitefreq failed: {res_sf.stderr[-400:]}")
            return None

    # Step 2: ML tree search with PMSF
    search_flags = (
        ["--fast", "-alrt", str(alrt)]
        if fast_mode
        else ["-B", str(ufboot), "-alrt", str(alrt), "-nstop", "50"]
    )
    ok = run_iqtree(
        [
            "-s", str(aln_path), "-m", model,
            "-fs", str(sitefreq),
            *search_flags,
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(out_prefix), "-redo",
        ],
        f"{out_prefix.name} (ML PMSF)",
        max_cpus,
    )
    return final_tree if ok else None


def load_clade_map() -> Dict[str, str]:
    """Map every taxon_id to a clean clade label for automated tree classification."""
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


def parse_support(label: Optional[str]) -> Tuple[Optional[float], Optional[float]]:
    """Parse IQ-TREE 'SH-aLRT/UFBoot' or single 'SH-aLRT' node support label."""
    if not label:
        return (None, None)
    m = re.match(r"^\s*([0-9.]+)/([0-9.]+)\s*$", str(label))
    if m:
        return (float(m.group(1)), float(m.group(2)))
    try:
        v = float(label)
        return (v, None)
    except ValueError:
        return (None, None)


def classify_mito_placement(tree_path: Path, clade_map: Dict[str, str]) -> Dict[str, object]:
    """
    Programmatically root an IQ-TREE tree on non-alpha Proteobacteria outgroups
    and classify the exact phylogenetic placement and support of Mitochondria.
    """
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    all_leaves = [lf.taxon.label for lf in tree.leaf_node_iter()]
    out_taxa = [t for t in all_leaves if t.startswith("OUT_") and "MNWR01" not in t]
    if not out_taxa:
        out_taxa = [t for t in all_leaves if t.startswith("OUT_")]
    mito_taxa = [t for t in all_leaves if t.startswith("MIT_")]
    alpha_taxa = [t for t in all_leaves if t.startswith("ALP_")]
    mag_taxa = [t for t in all_leaves if t.startswith("MAG_")]

    try:
        mrca_out = tree.mrca(taxon_labels=out_taxa)
        if mrca_out is not None and mrca_out.edge is not None and mrca_out != tree.seed_node:
            tree.reroot_at_edge(mrca_out.edge, update_bipartitions=True)
        else:
            gamma_lf = next((lf for lf in tree.leaf_node_iter() if lf.taxon.label in out_taxa), None)
            if gamma_lf is not None:
                tree.reroot_at_edge(gamma_lf.edge, update_bipartitions=True)
    except Exception:
        pass

    mrca_mito = tree.mrca(taxon_labels=mito_taxa)
    mito_desc = {lf.taxon.label for lf in mrca_mito.leaf_iter()}
    mito_mono = (mito_desc == set(mito_taxa))
    mito_alrt, mito_ufb = parse_support(mrca_mito.label)

    parent = mrca_mito.parent_node
    sister_leaves: Set[str] = set()
    parent_alrt, parent_ufb = (None, None)
    if parent is not None:
        parent_alrt, parent_ufb = parse_support(parent.label)
        for ch in parent.child_node_iter():
            if ch != mrca_mito:
                sister_leaves |= {lf.taxon.label for lf in ch.leaf_iter()}

    sister_clades = pd.Series([clade_map.get(t, "unknown") for t in sister_leaves]).value_counts()
    n_sis = len(sister_leaves)
    n_sis_alpha = sum(1 for t in sister_leaves if t.startswith("ALP_"))
    n_sis_mag = sum(1 for t in sister_leaves if t.startswith("MAG_"))
    n_sis_out = sum(1 for t in sister_leaves if t.startswith("OUT_"))

    top_clades = list(sister_clades.index[:3])
    if not mito_mono:
        placement = f"Non-monophyletic_mito (n_desc={len(mito_desc)})"
    elif n_sis_out == 0 and n_sis_alpha >= int(0.85 * len(alpha_taxa)) and (len(mag_taxa) == 0 or n_sis_mag >= max(1, int(0.8 * len(mag_taxa)))):
        placement = "Sister to ALL Alphaproteobacteria + Magnetococcia (stem-Alpha)"
    elif n_sis_out == 0 and n_sis_alpha >= int(0.85 * len(alpha_taxa)) and n_sis_mag == 0:
        placement = "Sister to crown Alphaproteobacteria (post-Magnetococcia)"
    elif n_sis_out == 0 and set(top_clades[:1]) == {"Rickettsiales"} and sister_clades.iloc[0] / n_sis >= 0.7:
        placement = "Nested: Sister to Rickettsiales"
    elif n_sis_out == 0 and set(top_clades[:1]) <= {"Pelagibacterales", "HIMB59"} and sister_clades.iloc[0] / n_sis >= 0.7:
        placement = "Nested: Sister to Pelagibacterales/HIMB59"
    elif n_sis_out == 0 and "Iodidimonas" in top_clades and n_sis <= 10:
        placement = "Nested: Near Iodidimonas"
    elif n_sis_out == 0 and set(top_clades[:1]) == {"Magnetococcia"}:
        placement = "Sister to Magnetococcia"
    elif n_sis_out > 0 and n_sis_alpha == 0:
        placement = "Deep outside Alphaproteobacteria (near outgroups)"
    else:
        summary_str = ", ".join(f"{k}({v})" for k, v in sister_clades.head(4).items())
        placement = f"Nested/Other: {summary_str}"

    iq_file = tree_path.with_suffix(".iqtree")
    lnl = None
    if iq_file.exists():
        m = re.search(r"Log-likelihood of the tree:\s*([-0-9.]+)", iq_file.read_text(errors="ignore"))
        if m:
            lnl = float(m.group(1))

    mito_stem_bl = round(float(mrca_mito.edge_length or 0.0), 4)
    return {
        "run_name": tree_path.stem,
        "n_taxa": len(all_leaves),
        "n_mito": len(mito_taxa),
        "logL": lnl,
        "mito_monophyletic": mito_mono,
        "mito_stem_bl": mito_stem_bl,
        "mito_clade_alrt": mito_alrt,
        "mito_clade_ufboot": mito_ufb,
        "mito_sister_alrt": parent_alrt,
        "mito_sister_ufboot": parent_ufb,
        "n_sister_leaves": n_sis,
        "top_sister_clades": "; ".join(f"{k}:{v}" for k, v in sister_clades.head(4).items()),
        "placement_category": placement,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run flagship multi-model phylogenomic inference in IQ-TREE 3.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    seed = int(cfg["phylogenetics"]["random_seed"])
    ufboot = int(cfg["phylogenetics"]["ufboot_replicates"])
    alrt = int(cfg["phylogenetics"]["alrt_replicates"])

    trim_dir = Path("data/trimmed")
    tree_dir = Path("results/trees")
    tree_dir.mkdir(parents=True, exist_ok=True)

    super_bmge = trim_dir / "supermatrix_bmge.faa"
    clade_map = load_clade_map()
    completed: List[Tuple[str, Path]] = []

    print(f"[CONFIG] Running flagship inference strictly capped at {max_cpus} CPUs (nice -n 10).")

    # M1: Baseline Site-Homogeneous (LG+F+G4) + site evolutionary rates
    print("\n=== [M1] Baseline Site-Homogeneous ML (LG+F+G4) ===")
    m1_pre = tree_dir / "M1_LG_F_G4"
    if run_iqtree(
        [
            "-s", str(super_bmge), "-m", "LG+F+G4",
            "-B", str(ufboot), "-alrt", str(alrt), "--rate",
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(m1_pre), "-redo",
        ],
        "M1_LG_F_G4",
        max_cpus,
    ):
        completed.append(("M1_LG_F_G4", Path(f"{m1_pre}.treefile")))

    # M2a: Site-Heterogeneous Mixture (LG+C60+F+G4 PMSF, Iter 1)
    print("\n=== [M2a] Site-Heterogeneous ML (LG+C60+F+G4 PMSF, Iter 1) ===")
    m2a_tree = run_pmsf_pipeline(
        super_bmge, tree_dir / "M2a_LG_C60_PMSF_iter1",
        Path(f"{m1_pre}.treefile"), "LG+C60+F+G4", max_cpus, seed, ufboot, alrt,
    )
    if m2a_tree:
        completed.append(("M2a_LG_C60_PMSF_iter1", m2a_tree))

    # M2b: Iterative PMSF (LG+C60+F+G4 PMSF, Iter 2 — guide-tree bias check)
    print("\n=== [M2b] Site-Heterogeneous ML (LG+C60+F+G4 PMSF, Iter 2) ===")
    m2b_tree = run_pmsf_pipeline(
        super_bmge, tree_dir / "M2b_LG_C60_PMSF_iter2",
        m2a_tree, "LG+C60+F+G4", max_cpus, seed + 1, ufboot, alrt,
    )
    if m2b_tree:
        completed.append(("M2b_LG_C60_PMSF_iter2", m2b_tree))

    # M2c: Modern Linked Exchangeability Mixture (ELM+C60+G4 PMSF)
    print("\n=== [M2c] Linked Exchangeability Mixture (ELM+C60+G4 PMSF) ===")
    m2c_tree = run_pmsf_pipeline(
        super_bmge, tree_dir / "M2c_ELM_C60_PMSF",
        m2b_tree or m2a_tree, "ELM+C60+G4", max_cpus, seed + 2, ufboot, alrt,
    )
    if m2c_tree:
        completed.append(("M2c_ELM_C60_PMSF", m2c_tree))

    # M3: Heterotachy Model (GHOST: LG+FO*H4; -safe prevents underflow on deep branches)
    print("\n=== [M3] Heterotachy Model (GHOST: LG+FO*H4) ===")
    m3_pre = tree_dir / "M3_GHOST_LG_H4"
    if run_iqtree(
        [
            "-s", str(super_bmge), "-m", "LG+FO*H4",
            "--fast", "-alrt", str(alrt), "-safe",
            "-T", str(max_cpus), "--seed", str(seed + 3),
            "-pre", str(m3_pre), "-redo",
        ],
        "M3_GHOST_LG_H4",
        max_cpus,
    ):
        completed.append(("M3_GHOST_LG_H4", Path(f"{m3_pre}.treefile")))

    # M4: Alternative Trimming Sensitivity (ClipKIT smart-gap under LG+C20+F+G4 PMSF;
    # uses C20 because ClipKIT retains 18,648 aa where full C60 requires >80 GB RAM)
    print("\n=== [M4] Trimming Sensitivity (ClipKIT under LG+C20+F+G4 PMSF) ===")
    clip_faa = trim_dir / "supermatrix_clipkit.faa"
    if clip_faa.exists():
        m4_tree = run_pmsf_pipeline(
            clip_faa, tree_dir / "M4_ClipKIT_LG_C20_PMSF",
            m2b_tree, "LG+C20+F+G4", max_cpus, seed + 4, ufboot, alrt,
            fast_mode=True,
        )
        if m4_tree:
            completed.append(("M4_ClipKIT_LG_C20_PMSF", m4_tree))

    rows = []
    for label, tp in completed:
        r = classify_mito_placement(tp, clade_map)
        r["axis"] = "Flagship_Model"
        r["label"] = label
        r["treefile"] = str(tp)
        rows.append(r)

    df = pd.DataFrame(rows)
    out_tsv = tree_dir / "flagship_model_summary.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    print("\n=== FLAGSHIP MODEL COMPARISON ===")
    print(df[["label", "n_taxa", "mito_monophyletic", "mito_sister_alrt", "mito_sister_ufboot", "placement_category"]].to_string(index=False))


if __name__ == "__main__":
    main()
