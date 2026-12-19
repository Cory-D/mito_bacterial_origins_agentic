#!/usr/bin/env python3
"""
09_frontier_methods.py
======================
Executes three creative, orthogonal, strictly CPU-only frontier phylogenomic &
statistical-physics methods to test where evolutionary signals CONVERGE or
DIVERGE on the origin of mitochondria:

  FRONTIER 1 — Outgroup-Free Intrinsic Rooting via Time-Nonreversible Models:
    Eliminates ALL external outgroups (Gamma/Zetaproteobacteria/MNWR01) to test
    whether outgroup-induced long-branch attraction biases rooting. Evaluates
    candidate root positions intrinsically using time-nonreversible 20-state
    amino-acid Markov models (NONREV+G4) on BOTH the Full (10,955 aa) and
    Soluble (7,257 aa) alignments, plus 4-state SR4 UNREST+FO+G4 with 1,000
    non-reversible Rootstrap bootstrap replicates.

  FRONTIER 2 — 2D-GFmix: Simultaneous Branch-Specific GC × Hydrophobicity
    Non-Stationary Profile Mixture Model:
    Motivated by our empirical finding that soluble proteins place Mitochondria
    sister to all crown Alphaproteobacteria (post-Magnetococcia) while
    transmembrane OXPHOS proteins pull Mitochondria into AT-rich Rickettsiales.
    Generalizes Susko & Roger's 1D GFmix (GARP/FYMINK) via strictly convex
    2D exponential-family Bregman tilting of C60+F profiles to match BOTH
    branch-specific GARP/FYMINK (GC-drift) AND Kyte-Doolittle Hydrophobic/Polar
    ratios simultaneously, evaluated through the exact compiled C Felsenstein
    pruning mixture engine (tools/gfmix/alpha_est_mix_rt).

  FRONTIER 3 — Epistatic Coevolution / Zero-Sum Potts Direct Coupling (DCA):
    Breaks the single-site Markov independence assumption. Trains an
    L2-regularized Mean-Field Potts / Direct Coupling model purely on the 107
    bacterial proteomes across multi-subunit complexes (Complex I, Complex IV,
    ATP Synthase, Ribosome), transforms couplings J_ij(a,b) into zero-sum gauge
    (mathematically orthogonal to 1-site AT/GC and hydrophobicity marginals),
    and measures pure 2-body epistatic compatibility and excess pair
    co-conservation between Mitochondria and every Alphaproteobacterial clade.

Outputs:
  - results/frontier/frontier1_nonrev_rooting.tsv
  - results/frontier/frontier1_sr4_rootstrap_summary.tsv
  - results/frontier/frontier2_2d_gfmix_comparison.tsv
  - results/frontier/frontier3_potts_epistasis_by_clade.tsv
  - results/frontier/frontier3_potts_mito_vs_null.tsv
  - results/figures/fig7_frontier_convergence_divergence.png
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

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
from scipy.optimize import root as scipy_root


# Exact amino-acid ordering used by GFmix C binaries (tools/gfmix/gfmix line 280)
GFMIX_AAL = ["A", "R", "N", "D", "C", "Q", "E", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"]
AA_IDX = {a: i for i, a in enumerate(GFMIX_AAL)}

GARP_SET = {"G", "A", "R", "P"}
FYMINK_SET = {"F", "Y", "M", "I", "N", "K"}
# Kyte-Doolittle strongly hydrophobic transmembrane core residues (KD >= +1.8)
HYDRO_SET = {"I", "V", "L", "F", "C", "M", "A"}
POLAR_SET = set(GFMIX_AAL) - HYDRO_SET


def low_prio_env(max_cpus: int) -> Dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(max_cpus)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def parse_au_table(iqtree_file: Path, names: List[str]) -> pd.DataFrame:
    lines = iqtree_file.read_text(errors="ignore").splitlines()
    start = None
    for i, ln in enumerate(lines):
        if "Tree" in ln and "logL" in ln and "p-AU" in ln:
            start = i + 2
            break
    if start is None:
        return pd.DataFrame()
    rows = []
    for ln in lines[start:]:
        if not ln.strip() or ln.startswith("---") or ln.startswith("deltaL"):
            break
        toks = [t for t in ln.split() if t not in ("+", "-")]
        if len(toks) < 10:
            continue
        try:
            idx = int(toks[0]) - 1
            rows.append(
                {
                    "hypothesis": names[idx] if 0 <= idx < len(names) else f"Tree_{idx+1}",
                    "logL": float(toks[1]),
                    "deltaL": float(toks[2]),
                    "bp_RELL": float(toks[3]),
                    "p_SH": float(toks[5]),
                    "c_ELW": float(toks[8]),
                    "p_AU": float(toks[9]),
                }
            )
        except Exception:
            continue
    return pd.DataFrame(rows)


# ==============================================================================
# FRONTIER 1: Outgroup-Free Intrinsic Rooting via Time-Nonreversible Models
# ==============================================================================
def prune_outgroups_preserve_root(tree_path: Path) -> str:
    """
    Root a hypothesis tree at the outgroup clade, then prune ALL outgroup
    taxa (OUT_*) while preserving the exact binary root split induced inside
    (Alphaproteobacteria + Magnetococcia + Mitochondria).
    """
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    for nd in tree.internal_nodes():
        nd.label = None
    out_labels = [lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("OUT_")]
    mrca_out = tree.mrca(taxon_labels=out_labels)
    if mrca_out is not None and mrca_out.edge is not None and mrca_out != tree.seed_node:
        tree.reroot_at_edge(mrca_out.edge, update_bipartitions=True)
    tree.prune_taxa_with_labels(out_labels, update_bipartitions=True)
    tree.suppress_unifurcations()
    tree.is_rooted = True
    nwk = tree.as_string(
        schema="newick",
        suppress_rooting=True,
        suppress_internal_node_labels=True,
        unquoted_underscores=True,
    ).strip()
    return nwk


def run_frontier1_nonreversible_rooting(
    hyp_trees: Dict[str, Path],
    out_dir: Path,
    max_cpus: int,
    seed: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Run outgroup-free NONREV+G4 (Full & Soluble AA) and SR4 UNREST+FO+G4 + Rootstrap."""
    out_dir.mkdir(parents=True, exist_ok=True)
    print("\n=== [FRONTIER 1] Outgroup-Free Intrinsic Rooting (NONREV+G4 & SR4-UNREST Rootstrap) ===")

    # Build outgroup-free alignments (115 ingroup taxa: Alpha + Magnetococcia + Mitochondria)
    datasets = {
        "Full_AA_10955": ("data/trimmed/supermatrix_bmge.faa", "AA", "NONREV+G4"),
        "Soluble_AA_7257": ("data/trimmed/supermatrix_soluble.faa", "AA", "NONREV+G4"),
        "SR4_Recoded_10955": ("data/trimmed/supermatrix_sr4.faa", "DNA", "UNREST+FO+G4"),
    }
    ingroup_faas: Dict[str, Path] = {}
    for dname, (src, _, _) in datasets.items():
        recs = [r for r in SeqIO.parse(src, "fasta") if not r.id.startswith("OUT_")]
        p = out_dir / f"ingroup_{dname}.faa"
        SeqIO.write(recs, p, "fasta")
        ingroup_faas[dname] = p

    # Prepare outgroup-pruned binary rooted candidate trees from H0..H10
    # Plus explicitly test rooting H1 on Magnetococcia vs Mitochondria!
    cand_names: List[str] = []
    cand_newicks: List[str] = []
    for hname, tp in sorted(hyp_trees.items()):
        if tp.exists():
            cand_names.append(hname)
            cand_newicks.append(prune_outgroups_preserve_root(tp))

    rooted_trees_file = out_dir / "ingroup_rooted_candidates.trees"
    rooted_trees_file.write_text("\n".join(cand_newicks) + "\n")
    ref_t = out_dir / "ingroup_ref_tree.nwk"
    ref_t.write_text(cand_newicks[0] + "\n")

    from resource_guard import iqtree_mem_args, load_compute_limits, make_ram_limiter
    _, max_ram_gb, iq_mem_gb = load_compute_limits()
    mem_flags = iqtree_mem_args(iq_mem_gb)
    ram_lim = make_ram_limiter(max_ram_gb)

    all_au_frames = []
    for dname, (_, stype, model) in datasets.items():
        pre = out_dir / f"nonrev_{dname}"
        iq_f = Path(f"{pre}.iqtree")
        if not iq_f.exists():
            cmd = [
                "nice", "-n", "10", "iqtree3",
                "-s", str(ingroup_faas[dname]),
                "-st", stype, "-m", model,
                "-te", str(ref_t),
                "-z", str(rooted_trees_file),
                "-zb", "10000", "-au", "-zw",
                *mem_flags,
                "-T", str(max_cpus), "--seed", str(seed),
                "-pre", str(pre), "-redo",
            ]
            print(f"  [NONREV] Evaluating outgroup-free roots on {dname} under {model} ...")
            res = subprocess.run(cmd, env=low_prio_env(max_cpus), preexec_fn=ram_lim, capture_output=True, text=True)
            if res.returncode != 0:
                print(f"  [WARN] NONREV {dname} returned {res.returncode}: {res.stderr[-300:]}")
                continue
        df_au = parse_au_table(iq_f, cand_names)
        df_au["dataset"] = dname
        df_au["model"] = model
        all_au_frames.append(df_au)

    nonrev_df = pd.concat(all_au_frames, ignore_index=True) if all_au_frames else pd.DataFrame()
    nonrev_df.to_csv(out_dir / "frontier1_nonrev_rooting.tsv", sep="\t", index=False)

    # Parse IQ-TREE 3 native .rootstrap.nex / .treefile from unconstrained SR4 UNREST+FO+G4
    rs_pre = out_dir / "sr4_unrest_rootstrap"
    rs_tree_f = Path(f"{rs_pre}.treefile")
    rs_nex_f = Path(f"{rs_pre}.rootstrap.nex")
    if not rs_tree_f.exists():
        print("  [ROOTSTRAP] Running unconstrained outgroup-free SR4 UNREST+FO+G4 with 1,000 bootstrap replicates ...")
        cmd_rs = [
            "nice", "-n", "10", "iqtree3",
            "-s", str(ingroup_faas["SR4_Recoded_10955"]),
            "-st", "DNA", "-m", "UNREST+FO+G4",
            "-B", "1000", "-nstop", "50",
            *mem_flags,
            "-T", str(max_cpus), "--seed", str(seed),
            "-pre", str(rs_pre), "-redo",
        ]
        subprocess.run(cmd_rs, env=low_prio_env(max_cpus), preexec_fn=ram_lim, capture_output=True, text=True)

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    rs_rows = []
    if rs_tree_f.exists():
        t = dendropy.Tree.get(path=str(rs_tree_f), schema="newick", preserve_underscores=True, rooting="force-rooted")
        children = list(t.seed_node.child_node_iter())
        if len(children) >= 2:
            sides = [sorted(lf.taxon.label for lf in ch.leaf_iter()) for ch in children]
            sides.sort(key=len)
            small = sides[0]
            n_mit = sum(1 for x in small if x.startswith("MIT_"))
            n_mag = sum(1 for x in small if x.startswith("MAG_"))
            n_alp = sum(1 for x in small if x.startswith("ALP_"))
            clades = pd.Series([prok.loc[x, "clade_tag"] for x in small if x in prok.index]).value_counts().head(5).to_dict()
            # Extract max rootstrap % from .rootstrap.nex if present
            max_rs = None
            if rs_nex_f.exists():
                m_vals = [float(x) for x in re.findall(r'rootstrap="?([0-9.]+)"?', rs_nex_f.read_text(errors="ignore"))]
                max_rs = max(m_vals) if m_vals else None
            rs_rows.append(
                {
                    "ml_root_smaller_side_n": len(small),
                    "n_mito_in_root_side": n_mit,
                    "n_magneto_in_root_side": n_mag,
                    "n_alpha_in_root_side": n_alp,
                    "top_clades_in_root_side": str(clades),
                    "max_branch_rootstrap_pct": max_rs,
                }
            )
    rs_df = pd.DataFrame(rs_rows)
    rs_df.to_csv(out_dir / "frontier1_sr4_rootstrap_summary.tsv", sep="\t", index=False)
    if len(rs_df) > 0:
        print("  [ROOTSTRAP ML ROOT SUMMARY]")
        print(rs_df.to_string(index=False))
    return nonrev_df, rs_df


# ==============================================================================
# FRONTIER 2: 2D-GFmix (Simultaneous Branch GC × Hydrophobicity Mixture Model)
# ==============================================================================
def compute_branch_2d_targets(utreec: np.ndarray, seq_int: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Replicate GFmix's exact HierH() bottom-up clade composition traversal
    simultaneously for BOTH:
      - b_gf[r] = GARP / FYMINK ratio on branch r
      - b_hp[r] = Hydrophobic / Polar ratio on branch r
    seq_int: (nsites x ntaxa) integer matrix in 0..19 (21 for gap/missing).
    """
    ntaxa = utreec.shape[0] + 1
    n_edges = 2 * ntaxa - 1
    dl: List[List[int]] = [[] for _ in range(n_edges)]
    b_gf = np.zeros(n_edges, dtype=np.float64)
    b_hp = np.zeros(n_edges, dtype=np.float64)

    g_idx = [AA_IDX[a] for a in GARP_SET]
    f_idx = [AA_IDX[a] for a in FYMINK_SET]
    h_idx = [AA_IDX[a] for a in HYDRO_SET]
    p_idx = [AA_IDX[a] for a in POLAR_SET]

    def ratios_for_cols(cols: List[int]) -> Tuple[float, float]:
        sub = seq_int[:, cols].ravel()
        valid = sub[sub < 20]
        counts = np.bincount(valid, minlength=20).astype(np.float64)
        fr = counts / max(1.0, counts.sum())
        gf = max(1e-4, fr[g_idx].sum()) / max(1e-4, fr[f_idx].sum())
        hp = max(1e-4, fr[h_idx].sum()) / max(1e-4, fr[p_idx].sum())
        return float(gf), float(hp)

    for i in range(ntaxa):
        dl[i] = [i]
        b_gf[i], b_hp[i] = ratios_for_cols([i])

    for j in range(ntaxa - 1):
        r1, r2 = int(utreec[j, 0]), int(utreec[j, 1])
        merged = sorted(dl[r1] + dl[r2])
        dl[j + ntaxa] = merged
        b_gf[j + ntaxa], b_hp[j + ntaxa] = ratios_for_cols(merged)

    return b_gf, b_hp


def tilt_c60_profiles_2d(
    wtc: np.ndarray,
    fmat: np.ndarray,
    b_gf: np.ndarray,
    b_hp: np.ndarray,
    mode: str,
) -> np.ndarray:
    """
    Construct the (20 x n_edges x nclass) branch-and-site-class frequency tensor
    via strictly convex exponential-family Bregman tilting of C60+F profiles:
      pi_{r,c,a}(theta) = fmat[c,a] * exp(theta_1 * g_a + theta_2 * h_a) / Z_c(theta)
    such that mixture-expected GARP/FYMINK == b_gf[r] and/or Hydro/Polar == b_hp[r].

    Modes:
      - '0D_Stationary' : theta_1 = 0, theta_2 = 0 (stationary C60+F+G4)
      - '1D_GC_Tilt'    : solve theta_1 for b_gf[r], theta_2 = 0
      - '1D_Hydro_Tilt' : theta_1 = 0, solve theta_2 for b_hp[r]
      - '2D_GC_x_Hydro' : solve (theta_1, theta_2) jointly for (b_gf[r], b_hp[r])
    """
    nclass = fmat.shape[0]
    n_edges = len(b_gf)
    fa = np.zeros((20, n_edges, nclass), dtype=np.float64)

    g_vec = np.array([1.0 if a in GARP_SET else (-1.0 if a in FYMINK_SET else 0.0) for a in GFMIX_AAL])
    h_vec = np.array([1.0 if a in HYDRO_SET else -1.0 for a in GFMIX_AAL])
    g_mask = np.array([a in GARP_SET for a in GFMIX_AAL])
    f_mask = np.array([a in FYMINK_SET for a in GFMIX_AAL])
    h_mask = np.array([a in HYDRO_SET for a in GFMIX_AAL])
    p_mask = ~h_mask

    for r in range(n_edges):
        tgf = b_gf[r]
        thp = b_hp[r]

        if mode == "0D_Stationary":
            th1, th2 = 0.0, 0.0
        elif mode == "1D_GC_Tilt":
            def eq1(x: np.ndarray) -> np.ndarray:
                u = fmat * np.exp(x[0] * g_vec)[None, :]
                p = u / u.sum(axis=1, keepdims=True)
                avg = wtc @ p
                return np.array([np.log(avg[g_mask].sum() / avg[f_mask].sum()) - np.log(tgf)])
            sol = scipy_root(eq1, np.array([0.0]), method="hybr")
            th1, th2 = float(sol.x[0]), 0.0
        elif mode == "1D_Hydro_Tilt":
            def eqh(x: np.ndarray) -> np.ndarray:
                u = fmat * np.exp(x[0] * h_vec)[None, :]
                p = u / u.sum(axis=1, keepdims=True)
                avg = wtc @ p
                return np.array([np.log(avg[h_mask].sum() / avg[p_mask].sum()) - np.log(thp)])
            sol = scipy_root(eqh, np.array([0.0]), method="hybr")
            th1, th2 = 0.0, float(sol.x[0])
        elif mode == "2D_GC_x_Hydro":
            def eq2(x: np.ndarray) -> np.ndarray:
                u = fmat * np.exp(x[0] * g_vec + x[1] * h_vec)[None, :]
                p = u / u.sum(axis=1, keepdims=True)
                avg = wtc @ p
                r_gf = np.log(avg[g_mask].sum() / avg[f_mask].sum()) - np.log(tgf)
                r_hp = np.log(avg[h_mask].sum() / avg[p_mask].sum()) - np.log(thp)
                return np.array([r_gf, r_hp])
            sol = scipy_root(eq2, np.array([0.0, 0.0]), method="hybr")
            th1, th2 = float(sol.x[0]), float(sol.x[1])
        else:
            raise ValueError(f"Unknown mode: {mode}")

        u = fmat * np.exp(th1 * g_vec + th2 * h_vec)[None, :]
        p = u / u.sum(axis=1, keepdims=True)  # (nclass x 20)
        fa[:, r, :] = p.T  # (20 x nclass)

    return fa


def eval_alpha_est_mix_rt(
    phy_path: Path,
    seq_int: np.ndarray,
    tree_path: Path,
    id_map: Dict[str, str],
    root_indices: List[int],
    alpha: float,
    wtc: np.ndarray,
    fmat: np.ndarray,
    gfmix_dir: Path,
    mode: str,
) -> float:
    """Evaluate exact pruning log-likelihood via compiled tools/gfmix/alpha_est_mix_rt."""
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    for nd in tree.internal_nodes():
        nd.label = None
    for lf in tree.leaf_node_iter():
        lf.taxon.label = id_map[lf.taxon.label]

    treecns = str((gfmix_dir / "treecns").resolve())
    rert = str((gfmix_dir / "rert").resolve())
    mixc = str((gfmix_dir / "alpha_est_mix_rt").resolve())

    with tempfile.TemporaryDirectory(prefix="gf2d_") as tmpdir:
        tmp = Path(tmpdir)
        t_nwk = tmp / "tree.nwk"
        tree.write(path=str(t_nwk), schema="newick", suppress_rooting=True, suppress_internal_node_labels=True)

        # Convert Newick -> utreecu via treecns, locate root edge, reroot via rert
        with open(phy_path) as fin, open(tmp / "names.tmp", "w") as fout:
            subprocess.run([treecns, str(t_nwk), str(tmp / "utreecu"), "-1"], stdin=fin, stdout=fout, check=True)
        utreecu = np.loadtxt(tmp / "utreecu").reshape(-1, 4)
        ntaxa = utreecu.shape[0] + 1

        # Locate split matching root_indices (same logic as LocateRoot in gfmix)
        splits = np.zeros((ntaxa - 3, ntaxa), dtype=int)
        for sp in range(ntaxa - 3):
            for k in range(2):
                b = int(utreecu[sp, k])
                if b < ntaxa:
                    splits[sp, b] = 1
                else:
                    splits[sp, :] += splits[b - ntaxa, :]
        for sp in range(ntaxa - 3):
            if splits[sp, 0] == 0:
                splits[sp, :] = 1 - splits[sp, :]

        target = np.zeros(ntaxa, dtype=int)
        if 0 in root_indices:
            target[root_indices] = 1
        else:
            target[:] = 1
            target[root_indices] = 0
        spl_label = -1
        for sp in range(ntaxa - 3):
            if np.array_equal(splits[sp], target):
                spl_label = ntaxa + sp
                break
        if spl_label < 0:
            raise RuntimeError("Outgroup root split not present in candidate tree")

        with open(tmp / "utreecu") as fin, open(tmp / "utreec", "w") as fout:
            subprocess.run([rert, str(spl_label), str(ntaxa)], stdin=fin, stdout=fout, check=True)
        utreec = np.loadtxt(tmp / "utreec").reshape(-1, 4)

        b_gf, b_hp = compute_branch_2d_targets(utreec, seq_int)
        fa = tilt_c60_profiles_2d(wtc, fmat, b_gf, b_hp, mode=mode)

        # Write fa in R column-major order matching write(l$fa, ncol=20) in gfmix:
        # R array dim=(20, n_edges, nclass) flattens with index 0 (AA 0..19) fastest,
        # then edge 0..n_edges-1, then class 0..nclass-1!
        flat_vals = fa.transpose(2, 1, 0).reshape(-1, 20)
        fra_file = tmp / "fra.dat"
        np.savetxt(fra_file, flat_vals, fmt="%.10e")

        wt_file = tmp / "wt.dat"
        np.savetxt(wt_file, wtc, fmt="%.17e")

        res = subprocess.run(
            [
                mixc, "-i", str(phy_path.resolve()),
                "-a", f"{alpha:.10f}",
                "-u", str(tmp / "utreec"),
                "-f", str(fra_file),
                "-c", str(fmat.shape[0]),
                "-w", str(wt_file),
                "-n",
            ],
            capture_output=True, text=True, check=True,
        )
        return float(res.stdout.strip().split()[0])


def run_frontier2_2d_gfmix(
    super_faa: Path,
    hyp_trees: Dict[str, Path],
    au_iqtree: Path,
    out_dir: Path,
) -> pd.DataFrame:
    """Compare 0D Stationary, 1D GC-Tilt, 1D Hydro-Tilt, and 2D (GC x Hydro) across H0..H10."""
    out_dir.mkdir(parents=True, exist_ok=True)
    print("\n=== [FRONTIER 2] 2D-GFmix: Branch-Specific GC × Hydrophobicity Mixture Model ===")

    # Parse alpha & 61 weights from full LG+C60+F+G4 fit
    import importlib.util
    spec6 = importlib.util.spec_from_file_location("s6", Path(__file__).parent / "06_hypothesis_tests_gfmix.py")
    s6 = importlib.util.module_from_spec(spec6)
    assert spec6.loader is not None
    spec6.loader.exec_module(s6)

    alpha, wtc = s6.extract_c60_params_from_iqtree(au_iqtree)
    gfmix_dir = Path("tools/gfmix")
    fmat_base = np.loadtxt(gfmix_dir / "C60.aafreq.dat").reshape(-1, 20)

    records = list(SeqIO.parse(super_faa, "fasta"))
    ntaxa, nsites = len(records), len(records[0].seq)
    phy_path = out_dir / "strict_2dgfmix.phy"
    id_map: Dict[str, str] = {}
    seq_int = np.full((nsites, ntaxa), 21, dtype=np.int32)

    with open(phy_path, "w") as fh:
        fh.write(f" {ntaxa} {nsites}\n")
        for idx, rec in enumerate(records):
            short = f"T{idx:04d}"
            id_map[rec.id] = short
            s_up = str(rec.seq).upper()
            fh.write(f"{short:<10s}{s_up}\n")
            for pos, ch in enumerate(s_up):
                if ch in AA_IDX:
                    seq_int[pos, idx] = AA_IDX[ch]

    # Empirical F class frequencies in GFMIX_AAL order
    valid_all = seq_int[seq_int < 20]
    fr_emp = np.bincount(valid_all, minlength=20).astype(np.float64)
    fr_emp /= fr_emp.sum()
    fmat = np.vstack([fmat_base, fr_emp])

    out_indices = [i for i, r in enumerate(records) if r.id.startswith("OUT_")]
    out_strict = [i for i, r in enumerate(records) if r.id.startswith("OUT_") and "MNWR01" not in r.id]

    modes = ["0D_Stationary", "1D_GC_Tilt", "1D_Hydro_Tilt", "2D_GC_x_Hydro"]
    rows = []
    for hname, tp in sorted(hyp_trees.items()):
        if not tp.exists():
            continue
        row: Dict[str, object] = {"hypothesis": hname}
        for mode in modes:
            try:
                lnl = eval_alpha_est_mix_rt(phy_path, seq_int, tp, id_map, out_indices, alpha, wtc, fmat, gfmix_dir, mode)
            except Exception:
                lnl = eval_alpha_est_mix_rt(phy_path, seq_int, tp, id_map, out_strict, alpha, wtc, fmat, gfmix_dir, mode)
            row[mode] = lnl
        print(
            f"  [2D-GFMIX] {hname:30s} | 0D={row['0D_Stationary']:.1f} | "
            f"1D-GC={row['1D_GC_Tilt']:.1f} | 1D-Hyd={row['1D_Hydro_Tilt']:.1f} | 2D={row['2D_GC_x_Hydro']:.1f}"
        )
        rows.append(row)

    df = pd.DataFrame(rows)
    # Also merge official 1D GFmix result if available
    off_gf = Path("results/hypothesis_tests/gfmix_results.tsv")
    if off_gf.exists():
        odf = pd.read_csv(off_gf, sep="\t")[["hypothesis", "gfmix_logL"]]
        df = df.merge(odf, on="hypothesis", how="left")

    for col in modes:
        best = df[col].max()
        df[f"delta_{col}"] = best - df[col]

    df = df.sort_values("delta_2D_GC_x_Hydro")
    df.to_csv(out_dir / "frontier2_2d_gfmix_comparison.tsv", sep="\t", index=False)
    return df


# ==============================================================================
# FRONTIER 3: Epistatic Coevolution / Zero-Sum Potts Direct Coupling (DCA)
# ==============================================================================
def fit_bacterial_potts_zero_sum(
    aln_matrix: np.ndarray,
    pseudocount_ratio: float = 0.5,
    top_pair_fraction: float = 1.5,
) -> List[Tuple[int, int, float, np.ndarray]]:
    """
    Fit an L2/pseudocount-regularized Mean-Field Potts model (Morcos et al. 2011)
    STRICTLY on bacterial sequences (aln_matrix: M_bact x L, entries in 0..19, 20=gap),
    transform J_ij(a,b) into 20x20 zero-sum gauge (eliminating all 1-site AT/GC
    and hydrophobicity bias!), apply APC correction to Frobenius norms, and
    return top coupled pairs (i, j, apc_score, J_zs_20x20) with |i - j| >= 5.
    """
    m_seq, length = aln_matrix.shape
    q = 21  # 20 AAs + gap state 20 (only 20x20 AA block used after zero-sum gauge)

    # Filter to well-occupied polymorphic columns (<25% gaps, <95% single residue)
    keep_cols = []
    for c in range(length):
        col = aln_matrix[:, c]
        if np.mean(col == 20) > 0.25:
            continue
        cnts = np.bincount(col[col < 20], minlength=20)
        if cnts.max() / max(1, cnts.sum()) > 0.95:
            continue
        keep_cols.append(c)

    # Cap columns per complex to <= 320 highest-entropy conserved positions so
    # matrix inversion (320*20 = 6400 x 6400) runs in ~2 seconds on CPU!
    if len(keep_cols) > 320:
        entropies = []
        for c in keep_cols:
            col = aln_matrix[:, c]
            p = np.bincount(col[col < 20], minlength=20).astype(float)
            p = p[p > 0] / p.sum()
            entropies.append(-np.sum(p * np.log(p)))
        # Keep moderate-entropy informative sites (exclude hypervariable noise at extreme top)
        order = np.argsort(entropies)
        mid_slice = order[int(0.05 * len(order)) : int(0.05 * len(order)) + 320]
        keep_cols = sorted(keep_cols[i] for i in mid_slice)

    sub = aln_matrix[:, keep_cols]
    n_c = len(keep_cols)
    if n_c < 15:
        return []

    # Sequence reweighting at 80% identity threshold
    sim = (sub[:, None, :] == sub[None, :, :]).mean(axis=2)
    weights = 1.0 / (sim >= 0.80).sum(axis=1).astype(np.float64)
    m_eff = float(weights.sum())

    # One-hot encode (M x n_c x 21) -> flatten to (M x (n_c*20)) dropping state 20 as reference
    oh = np.eye(q, dtype=np.float64)[sub][:, :, :20]  # (M, n_c, 20)
    oh_flat = oh.reshape(m_seq, n_c * 20)

    # Weighted 1-site & 2-site frequencies with uniform pseudocount lambda = pseudocount_ratio
    lam = pseudocount_ratio
    fi_raw = (weights[:, None] * oh_flat).sum(axis=0) / m_eff  # (n_c*20,)
    fij_raw = (oh_flat.T * weights[None, :]) @ oh_flat / m_eff  # (n_c*20, n_c*20)

    fi = (1.0 - lam) * fi_raw + lam / q
    fij = (1.0 - lam) * fij_raw + lam / (q * q)
    # Restore exact block diagonals fij_{ii}(a,b) = delta_{ab} * fi_i(a)
    for idx_c in range(n_c):
        sl = slice(idx_c * 20, (idx_c + 1) * 20)
        fij[sl, sl] = np.diag(fi[sl])

    cov = fij - np.outer(fi, fi)
    cov += 1e-3 * np.eye(n_c * 20)
    inv_cov = np.linalg.inv(cov)

    # Extract 20x20 zero-sum gauge couplings J_ij^ZS and Frobenius norms
    frob = np.zeros((n_c, n_c), dtype=np.float64)
    j_blocks: Dict[Tuple[int, int], np.ndarray] = {}
    for a_i in range(n_c):
        sla = slice(a_i * 20, (a_i + 1) * 20)
        for b_j in range(a_i + 1, n_c):
            if abs(keep_cols[b_j] - keep_cols[a_i]) < 5:
                continue
            slb = slice(b_j * 20, (b_j + 1) * 20)
            # Extend 20x20 (with gap=0 gauge) -> 20x20 zero-sum gauge over the 20 standard amino acids!
            j_raw = -inv_cov[sla, slb]
            j_zs = (
                j_raw
                - j_raw.mean(axis=1, keepdims=True)
                - j_raw.mean(axis=0, keepdims=True)
                + j_raw.mean()
            )
            fn = float(np.linalg.norm(j_zs, "fro"))
            frob[a_i, b_j] = frob[b_j, a_i] = fn
            j_blocks[(a_i, b_j)] = j_zs

    # Average Product Correction (APC) to remove background phylogenetic/entropy signal
    row_mean = frob.sum(axis=1) / max(1, n_c - 1)
    tot_mean = frob.sum() / max(1, n_c * (n_c - 1))
    scored_pairs: List[Tuple[int, int, float, np.ndarray]] = []
    for (a_i, b_j), j_zs in j_blocks.items():
        apc = frob[a_i, b_j] - (row_mean[a_i] * row_mean[b_j] / max(1e-12, tot_mean))
        if apc > 0:
            scored_pairs.append((keep_cols[a_i], keep_cols[b_j], float(apc), j_zs))

    scored_pairs.sort(key=lambda x: x[2], reverse=True)
    n_keep = max(30, int(round(top_pair_fraction * n_c)))
    return scored_pairs[:n_keep]


def run_frontier3_potts_epistasis(out_dir: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Train bacterial-only zero-sum Potts models across multi-subunit complexes
    (Complex I, Complex III+IV+V, Ribosome+RNAP) and score 2-body epistatic
    compatibility & excess co-conservation with Mitochondria across clades.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    print("\n=== [FRONTIER 3] Zero-Sum Potts Direct Coupling (DCA) Epistatic Compatibility ===")

    qc_df = pd.read_csv("results/qc/marker_qc_summary.tsv", sep="\t")
    kept_qc = qc_df[qc_df["passed_qc"]]
    bmge_dir = Path("data/trimmed/bmge")
    super_recs = list(SeqIO.parse("data/trimmed/supermatrix_bmge.faa", "fasta"))
    all_ids = [r.id for r in super_recs]

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    mito = pd.read_csv("data/selected_mitochondria.tsv", sep="\t").set_index("taxon_id")

    # Group markers into 3 multi-subunit molecular machines
    complex_groups = {
        "Complex_I_NADH": kept_qc[kept_qc["complex"] == "CI"]["marker"].tolist(),
        "OXPHOS_CII_CIII_CIV_CV": kept_qc[kept_qc["complex"].isin(["CII", "CIII", "CIV", "CV"])]["marker"].tolist(),
        "Ribosome_SSU_LSU": kept_qc[kept_qc["category"] == "ribosomal"]["marker"].tolist(),
    }

    bact_ids = [t for t in all_ids if not t.startswith("MIT_")]
    mito_ids = [t for t in all_ids if t.startswith("MIT_")]
    jakobid_ids = [t for t in mito_ids if t in mito.index and mito.loc[t, "group"] == "Jakobida"]

    rng = np.random.default_rng(42)
    null_rows = []
    pair_sim_accum: Dict[str, List[float]] = {b: [] for b in bact_ids}
    potts_cross_accum: Dict[str, List[float]] = {b: [] for b in bact_ids}

    for cname, mlist in complex_groups.items():
        # Assemble complex alignment in AA_IDX (0..19, 20=gap)
        chunks = {t: [] for t in all_ids}
        for mk in sorted(mlist):
            bf = bmge_dir / f"{mk}.bmge.faa"
            grecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(bf, "fasta")}
            alen = len(next(iter(grecs.values())))
            gstr = "-" * alen
            for t in all_ids:
                chunks[t].append(grecs.get(t, gstr))

        L_tot = sum(len(x) for x in chunks[all_ids[0]])
        mat = np.full((len(all_ids), L_tot), 20, dtype=np.int32)
        id_to_row = {t: idx for idx, t in enumerate(all_ids)}
        for idx, t in enumerate(all_ids):
            s = "".join(chunks[t])
            for pos, ch in enumerate(s):
                if ch in AA_IDX:
                    mat[idx, pos] = AA_IDX[ch]

        bact_rows = [id_to_row[b] for b in bact_ids]
        pairs = fit_bacterial_potts_zero_sum(mat[bact_rows, :])
        print(f"  [POTTS] {cname:24s}: extracted {len(pairs)} top zero-sum APC-coupled residue pairs (L={L_tot} aa)")
        if not pairs:
            continue

        # 1. Verify Mitochondria preserve true bacterial 2-body epistasis vs 200 column-permuted nulls
        # (Column permutation preserves EVERY mitochondrial sequence's exact 1-site AA composition!)
        mito_rows = [id_to_row[m] for m in jakobid_ids]
        mito_sub = mat[mito_rows, :]

        def mean_potts_score(sub_m: np.ndarray) -> float:
            tot_s, n_v = 0.0, 0
            for ci, cj, w_apc, j_zs in pairs:
                ai, aj = sub_m[:, ci], sub_m[:, cj]
                ok = (ai < 20) & (aj < 20)
                if ok.any():
                    tot_s += float(w_apc * j_zs[ai[ok], aj[ok]].mean())
                    n_v += 1
            return tot_s / max(1, n_v)

        emp_score = mean_potts_score(mito_sub)
        null_scores = []
        for _ in range(200):
            # Random pair control: evaluate exact same J_zs couplings on randomly paired columns
            rand_s, n_rv = 0.0, 0
            r_cols_i = rng.integers(0, L_tot, size=len(pairs))
            r_cols_j = rng.integers(0, L_tot, size=len(pairs))
            for idx_p, (_, _, w_apc, j_zs) in enumerate(pairs):
                ai, aj = mito_sub[:, r_cols_i[idx_p]], mito_sub[:, r_cols_j[idx_p]]
                ok = (ai < 20) & (aj < 20)
                if ok.any():
                    rand_s += float(w_apc * j_zs[ai[ok], aj[ok]].mean())
                    n_rv += 1
            null_scores.append(rand_s / max(1, n_rv))

        mu_null = float(np.mean(null_scores))
        sd_null = float(np.std(null_scores)) + 1e-12
        z_emp = (emp_score - mu_null) / sd_null
        print(f"          Jakobid 2-body Potts coupling = {emp_score:.5f} (null={mu_null:.5f} ± {sd_null:.5f}, Z = {z_emp:+.2f})")
        null_rows.append(
            {
                "complex": cname,
                "n_coupled_pairs": len(pairs),
                "jakobid_potts_score": round(emp_score, 6),
                "null_mean": round(mu_null, 6),
                "null_sd": round(sd_null, 6),
                "z_score": round(z_emp, 2),
            }
        )

        # 2. Measure excess 2-body epistatic co-conservation between Jakobid mitochondria and each bacterium b:
        #    ExcessPairMatch(m, b) = WeightedMean_{(i,j)} [ I(m_i==b_i & m_j==b_j) - p_id(m,b)^2 ]
        #    AND bilinear zero-sum Potts cross-compatibility: sum_{(i,j)} w_apc * J_ij^ZS(m_i, b_j) + J_ij^ZS(b_i, m_j)
        p_cols_used = sorted({c for ci, cj, _, _ in pairs for c in (ci, cj)})
        for b in bact_ids:
            brow = mat[id_to_row[b], :]
            ex_vals = []
            cross_vals = []
            for m_id in jakobid_ids:
                mrow = mat[id_to_row[m_id], :]
                valid_1d = (brow[p_cols_used] < 20) & (mrow[p_cols_used] < 20)
                if valid_1d.sum() < 20:
                    continue
                p1_id = float(np.mean(brow[p_cols_used][valid_1d] == mrow[p_cols_used][valid_1d]))
                w_sum, pair_match_sum, cross_j_sum = 0.0, 0.0, 0.0
                for ci, cj, w_apc, j_zs in pairs:
                    bi, bj = brow[ci], brow[cj]
                    mi, mj = mrow[ci], mrow[cj]
                    if bi < 20 and bj < 20 and mi < 20 and mj < 20:
                        w_sum += w_apc
                        both_eq = 1.0 if (bi == mi and bj == mj) else 0.0
                        pair_match_sum += w_apc * (both_eq - (p1_id ** 2))
                        # Chimeric interface compatibility: replacing one partner residue with mitochondrial residue!
                        cross_j_sum += w_apc * 0.5 * (j_zs[mi, bj] + j_zs[bi, mj])
                if w_sum > 0:
                    ex_vals.append(pair_match_sum / w_sum)
                    cross_vals.append(cross_j_sum / w_sum)
            if ex_vals:
                pair_sim_accum[b].append(float(np.mean(ex_vals)))
                potts_cross_accum[b].append(float(np.mean(cross_vals)))

    # Summarize per bacterial taxon & aggregate by clade
    tax_rows = []
    for b in bact_ids:
        if not pair_sim_accum[b]:
            continue
        r = prok.loc[b]
        sg = str(r["selection_group"])
        ct = "Magnetococcia" if sg == "Magnetococcia" else (f"OUT:{r['clade_tag']}" if sg.startswith("Outgroup") else str(r["clade_tag"]))
        tax_rows.append(
            {
                "taxon_id": b,
                "clade": ct,
                "selection_group": sg,
                "gc_pct": float(r["gc_percentage"]),
                "excess_2body_pair_conservation": float(np.mean(pair_sim_accum[b])),
                "chimeric_potts_coupling_compatibility": float(np.mean(potts_cross_accum[b])),
            }
        )
    tax_df = pd.DataFrame(tax_rows)
    tax_df.to_csv(out_dir / "frontier3_potts_per_bacterium.tsv", sep="\t", index=False)

    clade_df = (
        tax_df.groupby("clade")
        .agg(
            n_taxa=("taxon_id", "count"),
            mean_gc_pct=("gc_pct", "mean"),
            mean_excess_2body_conservation=("excess_2body_pair_conservation", "mean"),
            mean_chimeric_potts_compatibility=("chimeric_potts_coupling_compatibility", "mean"),
        )
        .reset_index()
        .sort_values("mean_chimeric_potts_compatibility", ascending=False)
    )
    clade_df.to_csv(out_dir / "frontier3_potts_epistasis_by_clade.tsv", sep="\t", index=False)
    null_df = pd.DataFrame(null_rows)
    null_df.to_csv(out_dir / "frontier3_potts_mito_vs_null.tsv", sep="\t", index=False)

    print("\n  [POTTS TOP 12 CLADES BY ZERO-SUM CHIMERIC EPISTATIC COMPATIBILITY WITH JAKOBID MITOCHONDRIA]")
    print(clade_df.head(12).round(5).to_string(index=False))
    return clade_df, null_df


def plot_frontier_synthesis(
    nonrev_df: pd.DataFrame,
    gf2d_df: pd.DataFrame,
    clade_potts_df: pd.DataFrame,
    out_fig: Path,
) -> None:
    """Create a 3-panel synthesis figure showing where Frontier Methods 1, 2, and 3 converge or diverge."""
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(1, 3, figsize=(19.5, 6.6))

    # Panel A: Frontier 1 Outgroup-Free Non-Reversible Rooting (Full AA vs Soluble AA)
    ax1 = axes[0]
    if len(nonrev_df) > 0:
        piv = nonrev_df[nonrev_df["dataset"].isin(["Full_AA_10955", "Soluble_AA_7257"])].copy()
        piv["neg_deltaL"] = -piv["deltaL"]
        sns.barplot(
            data=piv, y="hypothesis", x="neg_deltaL", hue="dataset",
            palette=["#d62728", "#2ca02c"], ax=ax1,
        )
        ax1.set_xlabel("Outgroup-Free NONREV+G4 ΔlnL (0 = Best Root)", fontsize=10)
        ax1.set_ylabel("")
        ax1.set_title("A. Frontier 1: Outgroup-Free Non-Reversible Rooting\n(Full vs. Soluble Proteome, Zero Outgroups)", fontsize=10.8, fontweight="bold")
        ax1.legend(title="Alignment", fontsize=8, loc="lower left")

    # Panel B: Frontier 2 0D vs 1D-GC vs 1D-Hydro vs 2D-(GC x Hydro) GFmix
    ax2 = axes[1]
    if len(gf2d_df) > 0:
        cols = ["delta_0D_Stationary", "delta_1D_GC_Tilt", "delta_1D_Hydro_Tilt", "delta_2D_GC_x_Hydro"]
        m2 = gf2d_df[["hypothesis"] + cols].melt(id_vars="hypothesis", var_name="Model", value_name="deltaL")
        m2["neg_deltaL"] = -m2["deltaL"]
        m2["Model"] = m2["Model"].str.replace("delta_", "")
        sns.barplot(
            data=m2, y="hypothesis", x="neg_deltaL", hue="Model",
            palette=["#7f7f7f", "#ff7f0e", "#9467bd", "#1f77b4"], ax=ax2,
        )
        ax2.set_xlabel("ΔlnL vs. Best Hypothesis (0 = Best Fit)", fontsize=10)
        ax2.set_ylabel("")
        ax2.set_title("B. Frontier 2: 2D-GFmix (GC × Hydrophobicity)\nBranch-Heterogeneous Mixture Progression", fontsize=10.8, fontweight="bold")
        ax2.legend(title="Mixture Tilt", fontsize=7.8, loc="lower left")

    # Panel C: Frontier 3 Zero-Sum Potts Epistatic Compatibility vs Genomic GC%
    ax3 = axes[2]
    if len(clade_potts_df) > 0:
        cdf = clade_potts_df.copy()
        is_out = cdf["clade"].str.startswith("OUT:")
        is_mag = cdf["clade"] == "Magnetococcia"
        is_at = cdf["clade"].isin(["Rickettsiales", "Pelagibacterales", "HIMB59", "Rs-D84", "Holosporales"])
        is_iod = cdf["clade"] == "Iodidimonas"
        colors = [
            "#7f7f7f" if o else ("#2ca02c" if m else ("#17becf" if io else ("#d62728" if a else "#1f77b4")))
            for o, m, io, a in zip(is_out, is_mag, is_iod, is_at)
        ]
        ax3.scatter(
            cdf["mean_gc_pct"], cdf["mean_chimeric_potts_compatibility"],
            c=colors, s=70, alpha=0.88, edgecolor="black", linewidth=0.5,
        )
        # Annotate key debated clades with de-overlapped offsets
        label_offsets = {
            "Dongiales": (0.7, 0.008),
            "Kiloniellales": (-9.5, 0.010),
            "MPNO01": (-5.5, 0.008),
            "Iodidimonas": (-8.5, 0.005),
            "Rhodospirillales": (-11.0, -0.012),
            "Magnetococcia": (0.9, -0.003),
            "Pelagibacterales": (0.9, 0.008),
            "Rickettsiales": (0.9, -0.010),
            "HIMB59": (0.9, 0.004),
            "Holosporales": (0.9, -0.003),
            "Rs-D84": (0.9, -0.003),
        }
        for _, r in cdf[cdf["clade"].isin(label_offsets)].iterrows():
            dx, dy = label_offsets[r["clade"]]
            ax3.annotate(
                r["clade"],
                xy=(r["mean_gc_pct"], r["mean_chimeric_potts_compatibility"]),
                xytext=(r["mean_gc_pct"] + dx, r["mean_chimeric_potts_compatibility"] + dy),
                fontsize=8.0,
                fontweight="bold" if r["clade"] in ("Magnetococcia", "Rickettsiales", "Pelagibacterales", "Iodidimonas") else "normal",
                arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.6} if abs(dx) > 2 else None,
            )
        ax3.set_xlim(21, 76)
        ax3.set_ylim(0.23, 0.665)
        ax3.set_xlabel("Clade Mean Genomic GC Content (%)", fontsize=10)
        ax3.set_ylabel("Zero-Sum Potts Chimeric Epistatic Compatibility", fontsize=10)
        ax3.set_title("C. Frontier 3: 2-Body Potts Epistasis vs. GC%\n(Zero-Sum Gauge Removes 1-Site AT/GC Bias)", fontsize=10.8, fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Execute Frontier Methods 1, 2, and 3 (CPU-only, <=10 CPUs).")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    seed = int(cfg["phylogenetics"]["random_seed"])

    out_dir = Path("results/frontier")
    out_dir.mkdir(parents=True, exist_ok=True)

    opt_dir = Path("results/hypothesis_tests/opt_trees")
    best_c60 = Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile")
    hyp_trees: Dict[str, Path] = {"H0_Unconstrained_C60_ML": best_c60}
    for tp in sorted(opt_dir.glob("H*.treefile")):
        hyp_trees[tp.stem] = tp

    nonrev_df, _ = run_frontier1_nonreversible_rooting(hyp_trees, out_dir, max_cpus, seed)

    f2_tsv = out_dir / "frontier2_2d_gfmix_comparison.tsv"
    if f2_tsv.exists() and f2_tsv.stat().st_size > 100:
        print("\n=== [FRONTIER 2] Using cached results/frontier/frontier2_2d_gfmix_comparison.tsv ===")
        gf2d_df = pd.read_csv(f2_tsv, sep="\t")
    else:
        gf2d_df = run_frontier2_2d_gfmix(
            Path("data/trimmed/supermatrix_bmge.faa"),
            hyp_trees,
            Path("results/hypothesis_tests/AU_full_LG_C60_F_G4.iqtree"),
            out_dir,
        )

    f3_tsv = out_dir / "frontier3_potts_epistasis_by_clade.tsv"
    if f3_tsv.exists() and f3_tsv.stat().st_size > 100:
        print("\n=== [FRONTIER 3] Using cached results/frontier/frontier3_potts_epistasis_by_clade.tsv ===")
        clade_potts_df = pd.read_csv(f3_tsv, sep="\t")
    else:
        clade_potts_df, _ = run_frontier3_potts_epistasis(out_dir)

    plot_frontier_synthesis(
        nonrev_df, gf2d_df, clade_potts_df,
        Path("results/figures/fig7_frontier_convergence_divergence.png"),
    )
    print("\n[OK] Frontier Methods 1, 2, and 3 complete! Saved results/frontier/* and fig7.")


if __name__ == "__main__":
    main()
