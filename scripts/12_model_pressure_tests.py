#!/usr/bin/env python3
"""
12_model_pressure_tests.py
==========================
Deep Phase-2 Model & Multi-Gene Pressure-Testing Suite (strictly CPU-only,
<= 10 CPUs, nice -n 10):

  1. Apples-to-Apples Topological Graft Surgery Test (Zero Backbone Confounding):
     Extracts the exact bacterial backbone from M2b (LG+C60+F+G4 PMSF) and
     grafts ONLY the monophyletic Mitochondria subtree onto 10 candidate
     attachment edges (G1 Stem-Alpha, G2 Post-Magnetococcia, G3 Magnetococcia,
     G4 AT-Rickettsiales, G5 Pelagibacterales, G6 HIMB59, G7 Holosporales,
     G8 Iodidimonas, G9 Rhodospirillales, G10 Rs-D84) WITHOUT altering a single
     bacterial internal split. Evaluates all 10 grafted trees under FIVE
     genuinely distinct evolutionary model families:
       - LG+C60+F+G4      (empirical site-profile mixture + Gamma)
       - Q.pfam+C60+F+R6  (Pfam exchangeabilities + 6-class FreeRate)
       - WAG+C60+F+R6     (WAG exchangeabilities + 6-class FreeRate)
       - EX_EHO+F+R4      (structural-environment mixture: Exposed/Buried x Helix/Sheet/Other)
       - GFmix            (non-stationary site-and-branch-heterogeneous mixture)

  2. Gene & Site Concordance Factors (gCF / sCF) + ASTRAL-IV Coalescent Summary:
     Infers individual ML gene trees for all 38 Track A genes (and Track B
     nuclear-EGT genes when present), runs quartet-based ASTRAL-IV (giving
     every gene an equal vote), and computes IQ-TREE 3 gCF and likelihood-based
     sCF across G1, G2, G4, and G8.

  3. Bayesian Infinite-Mixture PhyloBayes-MPI (CAT-GTR+G4) + Posterior
     Predictive Simulations (PPS: -comp & -div):
     Runs 2 independent MCMC chains (2 x 5 MPI ranks = 10 CPUs total, nice 10)
     on a balanced 34-taxon core alignment of 2,500 conserved soluble sites,
     computes convergence (bpcomp / tracecomp), and runs readpb_mpi Posterior
     Predictive Simulations to test model adequacy directly.

  4. Master Cross-Track Synthesis Figure (fig8_phase2_pressure_tests.png).

Outputs:
  - results/pressure_tests/graft_test_5models.tsv
  - results/pressure_tests/concordance_gcf_scf.tsv
  - results/pressure_tests/astral_summary.tsv
  - results/pressure_tests/phylobayes_catgtr_summary.tsv
  - results/figures/fig8_phase2_pressure_tests.png
"""

from __future__ import annotations

import argparse
import concurrent.futures
import importlib.util
import os
import re
import subprocess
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
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter


def graft_mitochondria_onto_backbone(
    base_tree_path: Path,
    target_taxa_sets: Dict[str, List[str]],
    out_dir: Path,
) -> Dict[str, Path]:
    """
    Create 10 strictly apples-to-apples grafted trees:
      - Start from the exact M2b tree, root on outgroups.
      - Detach the monophyletic Mitochondria subtree.
      - Re-graft the identical Mitochondria subtree onto the stem edge of each
        target bacterial clade (leaving every bacterial split 100% unchanged!).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    grafted_paths: Dict[str, Path] = {}

    # Read once to extract clean Mitochondria subtree Newick
    t0 = dendropy.Tree.get(path=str(base_tree_path), schema="newick", preserve_underscores=True)
    for nd in t0.internal_nodes():
        nd.label = None
    out_taxa = [lf.taxon.label for lf in t0.leaf_node_iter() if lf.taxon.label.startswith("OUT_") and "MNWR01" not in lf.taxon.label]
    t0.reroot_at_edge(t0.mrca(taxon_labels=out_taxa).edge, update_bipartitions=True)
    mito_taxa = [lf.taxon.label for lf in t0.leaf_node_iter() if lf.taxon.label.startswith("MIT_")]

    # Extract Mitochondria subtree as standalone tree string
    mito_tree = dendropy.Tree.get(path=str(base_tree_path), schema="newick", preserve_underscores=True)
    for nd in mito_tree.internal_nodes():
        nd.label = None
    non_mito = [lf.taxon.label for lf in mito_tree.leaf_node_iter() if not lf.taxon.label.startswith("MIT_")]
    mito_tree.prune_taxa_with_labels(non_mito, update_bipartitions=True)
    mito_tree.suppress_unifurcations()

    for gname, tgt_labels in target_taxa_sets.items():
        # Fresh copy of bacterial backbone (base tree minus Mitochondria)
        bt = dendropy.Tree.get(path=str(base_tree_path), schema="newick", preserve_underscores=True)
        for nd in bt.internal_nodes():
            nd.label = None
        bt.reroot_at_edge(bt.mrca(taxon_labels=out_taxa).edge, update_bipartitions=True)
        bt.prune_taxa_with_labels(mito_taxa, update_bipartitions=True)
        bt.suppress_unifurcations()

        # Find target node on bacterial backbone
        present_tgt = [x for x in tgt_labels if bt.find_node_with_taxon_label(x) is not None]
        if not present_tgt:
            continue
        tgt_node = bt.mrca(taxon_labels=present_tgt)
        if tgt_node is None or tgt_node.parent_node is None:
            continue

        # Parse fresh mitochondria subtree into bt's taxon_namespace
        mt = dendropy.Tree.get(
            data=mito_tree.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True),
            schema="newick",
            taxon_namespace=bt.taxon_namespace,
            preserve_underscores=True,
        )
        m_root = mt.seed_node
        m_root.edge_length = 0.50

        # Splice m_root onto tgt_node's incoming edge
        par = tgt_node.parent_node
        orig_len = float(tgt_node.edge_length or 0.05)
        par.remove_child(tgt_node)

        new_internal = dendropy.Node(edge_length=max(1e-4, orig_len * 0.5))
        tgt_node.edge_length = max(1e-4, orig_len * 0.5)
        new_internal.add_child(tgt_node)
        new_internal.add_child(m_root)
        par.add_child(new_internal)

        out_p = out_dir / f"{gname}.nwk"
        out_p.write_text(
            bt.as_string(
                schema="newick",
                suppress_rooting=True,
                suppress_internal_node_labels=True,
                unquoted_underscores=True,
            ).strip()
            + "\n"
        )
        grafted_paths[gname] = out_p
    return grafted_paths


def run_apples_to_apples_graft_tests(
    super_faa: Path,
    base_tree: Path,
    out_dir: Path,
    max_cpus: int,
    max_ram_gb: int,
    iq_mem_gb: int,
    seed: int,
) -> pd.DataFrame:
    """Evaluate 10 identical-backbone grafted trees across 5 distinct model families."""
    print(f"\n=== [PRESSURE TEST 1] Apples-to-Apples Graft Surgery Across 5 Model Families (<= {max_cpus} CPUs, -mem {iq_mem_gb}G, RLIMIT_AS={max_ram_gb}G) ===")
    out_dir.mkdir(parents=True, exist_ok=True)
    ram_lim = make_ram_limiter(max_ram_gb)
    mem_flags = iqtree_mem_args(iq_mem_gb)

    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    all_recs = list(SeqIO.parse(super_faa, "fasta"))
    kept = [r.id for r in all_recs]
    kept_set = set(kept)
    prok = prok[prok.index.isin(kept_set)]

    alpha_all = [t for t in kept if t.startswith("ALP_")]
    mag_all = [t for t in kept if t.startswith("MAG_")]
    at_rick5 = [t for t in prok[prok["clade_tag"] == "Rickettsiales"].index if prok.loc[t, "gc_percentage"] < 45.0]

    target_sets = {
        "G1_Sister_All_Alpha_incl_Mag": alpha_all + mag_all,
        "G2_Post_Magnetococcia": alpha_all,
        "G3_Sister_Magnetococcia": mag_all,
        "G4_Sister_AT_Rickettsiales5": at_rick5,
        "G5_Sister_Pelagibacterales": prok[prok["clade_tag"] == "Pelagibacterales"].index.tolist(),
        "G6_Sister_HIMB59": prok[prok["clade_tag"] == "HIMB59"].index.tolist(),
        "G7_Sister_Holosporales": prok[prok["clade_tag"] == "Holosporales"].index.tolist(),
        "G8_Sister_Iodidimonas": prok[prok["clade_tag"] == "Iodidimonas"].index.tolist(),
        "G9_Sister_Rhodospirillales": prok[prok["clade_tag"] == "Rhodospirillales"].index.tolist(),
        "G10_Sister_RsD84": prok[prok["clade_tag"] == "Rs-D84"].index.tolist(),
    }

    grafted = graft_mitochondria_onto_backbone(base_tree, target_sets, out_dir / "grafted_trees")
    g_names = sorted(grafted.keys())
    trees_file = out_dir / "all_grafted.trees"
    trees_file.write_text("\n".join(grafted[g].read_text().strip() for g in g_names) + "\n")
    ref_tree = grafted[g_names[0]]

    spec6 = importlib.util.spec_from_file_location("s6", Path(__file__).parent / "06_hypothesis_tests_gfmix.py")
    s6 = importlib.util.module_from_spec(spec6)
    assert spec6.loader is not None
    spec6.loader.exec_module(s6)

    models = [
        ("LG_C60_F_G4", "LG+C60+F+G4"),
        ("Qpfam_C60_F_R4", "Q.pfam+C60+F+R4"),
        ("WAG_C60_F_R4", "WAG+C60+F+R4"),
        ("EX_EHO_F_R4", "EX_EHO+F+R4"),
    ]
    master = pd.DataFrame({"graft_position": g_names})

    for mlabel, mstr in models:
        pre = out_dir / f"graft_AU_{mlabel}"
        iq_f = Path(f"{pre}.iqtree")
        if not iq_f.exists():
            print(f"  [GRAFT-MODEL] Evaluating 10 grafted trees under {mstr} (AU test, <= {max_cpus} CPUs, -mem {iq_mem_gb}G) ...")
            subprocess.run(
                [
                    "nice", "-n", "10", "iqtree3", "-s", str(super_faa),
                    "-m", mstr, *mem_flags, "-te", str(ref_tree),
                    "-z", str(trees_file), "-zb", "10000", "-au", "-zw", "-n", "0",
                    "-T", str(max_cpus), "--seed", str(seed), "-pre", str(pre), "-redo",
                ],
                env=low_prio_env(max_cpus), preexec_fn=ram_lim, capture_output=True, text=True,
            )
        if iq_f.exists():
            df_m = s6.parse_iqtree_au_table(iq_f, g_names)
            if len(df_m) > 0:
                df_m = df_m.rename(columns={"hypothesis": "graft_position", "deltaL": f"dL_{mlabel}", "p_AU": f"pAU_{mlabel}"})[
                    ["graft_position", f"dL_{mlabel}", f"pAU_{mlabel}"]
                ]
                master = master.merge(df_m, on="graft_position", how="left")

    # 5th Model Family: Non-stationary GFmix on the exact same 10 branch-length-optimized grafted trees!
    # First get branch-length-optimized trees from graft_AU_LG_C60_F_G4.trees (written by IQ-TREE -z!)
    opt_graft_trees_file = out_dir / "graft_AU_LG_C60_F_G4.trees"
    au_c60_iq = out_dir / "graft_AU_LG_C60_F_G4.iqtree"
    if opt_graft_trees_file.exists() and au_c60_iq.exists():
        print("  [GRAFT-MODEL] Evaluating exact same 10 grafted trees under Non-Stationary GFmix ...")
        alpha, wtc = s6.extract_c60_params_from_iqtree(au_c60_iq)
        strict_phy = out_dir / "graft_gfmix.phy"
        id_map = s6.write_strict_phylip_and_map(super_faa, strict_phy)
        out_l = [t for t in kept if t.startswith("OUT_")]
        out_strict = [t for t in out_l if "MNWR01" not in t]
        opt_lines = [ln.strip() for ln in opt_graft_trees_file.read_text().splitlines() if ln.strip()]

        gf_vals = []
        for gname, nwk_ln in zip(g_names, opt_lines):
            tp = out_dir / "grafted_trees" / f"{gname}.opt.nwk"
            tp.write_text(nwk_ln + "\n")
            lnl = np.nan
            for root_cand in [out_l, out_strict, [out_strict[0]] if out_strict else [out_l[0]]]:
                try:
                    lnl = s6.run_gfmix_on_tree(strict_phy, tp, id_map, root_cand, alpha, wtc, Path("tools/gfmix/C60.aafreq.dat"), Path("tools/gfmix"), False)
                    break
                except Exception:
                    continue
            gf_vals.append({"graft_position": gname, "lnL_GFmix": lnl})
        gf_df = pd.DataFrame(gf_vals)
        gf_df["dL_GFmix"] = gf_df["lnL_GFmix"].max() - gf_df["lnL_GFmix"]
        master = master.merge(gf_df, on="graft_position", how="left")

    master = master.sort_values("dL_GFmix" if "dL_GFmix" in master.columns else "dL_LG_C60_F_G4")
    master.to_csv(out_dir / "graft_test_5models.tsv", sep="\t", index=False)
    print("\n=== APPLES-TO-APPLES GRAFT TEST ACROSS 5 MODEL FAMILIES ===")
    print(master.to_string(index=False))
    return master


def infer_one_gene_tree(args: Tuple[Path, Path]) -> Optional[Path]:
    faa, pre = args
    tf = Path(f"{pre}.treefile")
    if tf.exists() and tf.stat().st_size > 30:
        return tf
    subprocess.run(
        ["nice", "-n", "10", "iqtree3", "-s", str(faa), "-m", "LG+G4", "--fast", "-T", "2", "--seed", "42", "-pre", str(pre), "-redo"],
        env=low_prio_env(2), capture_output=True, text=True,
    )
    return tf if tf.exists() else None


def run_concordance_and_astral(
    super_faa: Path,
    graft_dir: Path,
    out_dir: Path,
    max_cpus: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Run per-gene ML trees -> ASTRAL-IV quartet species tree & IQ-TREE gCF/sCF."""
    print("\n=== [PRESSURE TEST 2] Gene/Site Concordance Factors (gCF/sCF) & ASTRAL-IV ===")
    out_dir.mkdir(parents=True, exist_ok=True)

    spec5 = importlib.util.spec_from_file_location("phy_inf", Path(__file__).parent / "05_phylogenomic_inference.py")
    phy_inf = importlib.util.module_from_spec(spec5)
    assert spec5.loader is not None
    spec5.loader.exec_module(phy_inf)
    clade_map = phy_inf.load_clade_map()

    # Build clean BMGE single-gene ML trees for all 38 Track A markers (5 x 2 = 10 CPUs)
    gt_dir = out_dir / "gene_trees_trackA"
    gt_dir.mkdir(parents=True, exist_ok=True)
    bmge_files = sorted(Path("data/trimmed/bmge").glob("*.bmge.faa"))
    jobs = [(bf, gt_dir / bf.name.replace(".bmge.faa", "")) for bf in bmge_files]
    tfiles = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, max_cpus // 2)) as ex:
        for tf in ex.map(infer_one_gene_tree, jobs):
            if tf is not None:
                tfiles.append(tf)

    all_gt_a = out_dir / "trackA_38_genetrees.nwk"
    all_gt_a.write_text("\n".join(tf.read_text().strip() for tf in tfiles) + "\n")

    # Run ASTRAL-IV on Track A 38 genes (and Track B nuclear EGT genes if available!)
    astral_rows = []
    a4_trackA = out_dir / "astral4_trackA.treefile"
    subprocess.run(["astral4", "-t", str(max_cpus), "-i", str(all_gt_a), "-o", str(a4_trackA)], capture_output=True, text=True)
    if a4_trackA.exists() and a4_trackA.stat().st_size > 50:
        r_a = phy_inf.classify_mito_placement(a4_trackA, clade_map)
        r_a["dataset"] = "TrackA_38_mtDNA_genes"
        astral_rows.append(r_a)
        print(f"  [ASTRAL-IV Track A] {r_a['placement_category']} (mono={r_a['mito_monophyletic']}, sis={r_a['top_sister_clades']})")

    # Also check Track B single-gene trees if Track B completed
    tb_bmge = sorted(Path("data/trackB_nuclear_egt/trimmed").glob("*.bmge.faa"))
    tb_qc = Path("results/trackB_nuclear_egt/trackB_gene_qc_and_origin.tsv")
    if tb_bmge and tb_qc.exists():
        qdf = pd.read_csv(tb_qc, sep="\t")
        kept_b = set(qdf[qdf["passed_alpha_egt"]]["marker"])
        if len(kept_b) < 5:
            kept_b = set(qdf[qdf["phylogenetic_origin"].isin(["Alphaproteobacterial_EGT", "Mixed_or_Deep_Proteobacterial"])]["marker"])
        gt_b_dir = out_dir / "gene_trees_trackB"
        gt_b_dir.mkdir(parents=True, exist_ok=True)
        b_jobs = [(bf, gt_b_dir / bf.name.replace(".bmge.faa", "")) for bf in tb_bmge if bf.name.replace(".bmge.faa", "") in kept_b]
        b_tfs = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, max_cpus // 2)) as ex:
            for tf in ex.map(infer_one_gene_tree, b_jobs):
                if tf is not None:
                    b_tfs.append(tf)
        if b_tfs:
            all_gt_b = out_dir / "trackB_genetrees.nwk"
            all_gt_b.write_text("\n".join(tf.read_text().strip() for tf in b_tfs) + "\n")
            a4_b = out_dir / "astral4_trackB.treefile"
            subprocess.run(["astral4", "-t", str(max_cpus), "-i", str(all_gt_b), "-o", str(a4_b)], capture_output=True, text=True)
            if a4_b.exists() and a4_b.stat().st_size > 50:
                spec10 = importlib.util.spec_from_file_location("s10", Path(__file__).parent / "10_trackB_nuclear_egt.py")
                s10 = importlib.util.module_from_spec(spec10)
                assert spec10.loader is not None
                spec10.loader.exec_module(s10)
                rb = s10.classify_trackB_placement(a4_b, clade_map)
                rb["dataset"] = f"TrackB_{len(b_tfs)}_nuclear_EGT_genes"
                astral_rows.append(rb)
                print(f"  [ASTRAL-IV Track B] {rb['placement_category']} (mono={rb['euk_monophyletic']}, sis={rb['top_sister_clades']})")

    astral_df = pd.DataFrame(astral_rows)
    astral_df.to_csv(out_dir / "astral_summary.tsv", sep="\t", index=False)

    # Compute gCF & sCF on key grafted hypotheses: G1 (Stem-Alpha), G2 (Post-Magneto), G4 (AT-Rick5), G8 (Iodidimonas)
    cf_rows = []
    for gname in ["G1_Sister_All_Alpha_incl_Mag", "G2_Post_Magnetococcia", "G4_Sister_AT_Rickettsiales5", "G8_Sister_Iodidimonas"]:
        tp = graft_dir / "grafted_trees" / f"{gname}.nwk"
        if not tp.exists():
            continue
        cf_pre = out_dir / f"cf_{gname}"
        cf_stat = Path(f"{cf_pre}.cf.stat")
        if not cf_stat.exists():
            subprocess.run(
                [
                    "nice", "-n", "10", "iqtree3", "-t", str(tp),
                    "--gcf", str(all_gt_a),
                    "-s", str(super_faa), "--scfl", "100",
                    "-T", str(max_cpus), "--seed", "42",
                    "-pre", str(cf_pre), "-redo",
                ],
                env=low_prio_env(max_cpus), capture_output=True, text=True,
            )
        # Extract gCF and sCF specifically at the mitochondrial-sister parent node!
        cf_tree_p = Path(f"{cf_pre}.cf.tree")
        if cf_tree_p.exists():
            t = dendropy.Tree.get(path=str(cf_tree_p), schema="newick", preserve_underscores=True)
            out_t = [lf.taxon.label for lf in t.leaf_node_iter() if lf.taxon.label.startswith("OUT_") and "MNWR01" not in lf.taxon.label]
            t.reroot_at_edge(t.mrca(taxon_labels=out_t).edge, update_bipartitions=True)
            mito_t = [lf.taxon.label for lf in t.leaf_node_iter() if lf.taxon.label.startswith("MIT_")]
            m_nd = t.mrca(taxon_labels=mito_t)
            p_nd = m_nd.parent_node
            lbl = str(p_nd.label) if (p_nd and p_nd.label) else ""
            # Label format in IQ-TREE --gcf --scfl is "gCF/sCF"
            m = re.match(r"^\s*([0-9.]+)/([0-9.]+)\s*$", lbl)
            gcf = float(m.group(1)) if m else np.nan
            scf = float(m.group(2)) if m else np.nan
            print(f"  [gCF/sCF] {gname:30s}: gCF = {gcf:5.1f}% | sCF = {scf:5.1f}%")
            cf_rows.append({"graft_position": gname, "gCF_pct": gcf, "sCF_pct": scf, "raw_node_label": lbl})

    cf_df = pd.DataFrame(cf_rows)
    cf_df.to_csv(out_dir / "concordance_gcf_scf.tsv", sep="\t", index=False)
    return cf_df, astral_df


def run_phylobayes_catgtr_pps(out_dir: Path, max_cpus: int) -> pd.DataFrame:
    """
    Run genuine Bayesian infinite-mixture PhyloBayes-MPI (CAT-GTR+G4) on a
    balanced 34-taxon core alignment (2,500 most conserved soluble sites) with
    2 independent MCMC chains (2 x 5 MPI ranks = 10 CPUs total, nice -n 10),
    followed by Posterior Predictive Simulations (readpb_mpi -comp & -div)
    to directly test Bayesian compositional & site-diversity adequacy!
    """
    print("\n=== [PRESSURE TEST 3] Bayesian PhyloBayes-MPI (CAT-GTR+G4) + Posterior Predictive Simulations ===")
    pb_dir = out_dir / "phylobayes_catgtr"
    pb_dir.mkdir(parents=True, exist_ok=True)

    # Select balanced 34-taxon core spanning every key lineage
    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    mito = pd.read_csv("data/selected_mitochondria.tsv", sep="\t").set_index("taxon_id")
    sol_recs = {r.id: str(r.seq).upper() for r in SeqIO.parse("data/trimmed/supermatrix_soluble.faa", "fasta")}

    chosen_taxa: List[str] = []
    # 6 slow-evolving Jakobids
    for tid in mito[mito["group"] == "Jakobida"].index[:6]:
        if tid in sol_recs:
            chosen_taxa.append(tid)
    # 3 Magnetococcia
    for tid in prok[prok["selection_group"] == "Magnetococcia"].index[:3]:
        if tid in sol_recs:
            chosen_taxa.append(tid)
    # 4 Rickettsiales (3 AT-rich + 1 GC-neutral)
    rick = prok[prok["clade_tag"] == "Rickettsiales"].sort_values("gc_percentage")
    for tid in list(rick.index[:3]) + list(rick.index[-1:]):
        if tid in sol_recs and tid not in chosen_taxa:
            chosen_taxa.append(tid)
    # Key Alphaproteobacteria orders (1–2 each)
    for ord_tag, k in [
        ("Pelagibacterales", 2), ("HIMB59", 2), ("Rs-D84", 2), ("Holosporales", 2),
        ("Iodidimonas", 2), ("Rhodospirillales", 2), ("Rhizobiales", 2),
        ("Rhodobacterales", 1), ("Caulobacterales", 1), ("Sphingomonadales", 1),
        ("Minwuiales", 1), ("Geminicoccales", 1), ("Azospirillales", 1),
    ]:
        sub = prok[prok["clade_tag"] == ord_tag].index.tolist()
        for tid in sub[:k]:
            if tid in sol_recs and tid not in chosen_taxa:
                chosen_taxa.append(tid)
    # 5 diverse Outgroups (Burkholderiales, Chromatiales, Pseudomonadales, Zetaproteobacteria, MNWR01)
    for out_tag in ["Burkholderiales", "Chromatiales", "Pseudomonadales", "Zetaproteobacteria", "MNWR01"]:
        sub = prok[prok["clade_tag"] == out_tag].index.tolist()
        if sub and sub[0] in sol_recs:
            chosen_taxa.append(sub[0])

    # Select top 2,500 lowest-gap, informative columns from the 7,257 aa soluble alignment
    arr = np.array([list(sol_recs[t]) for t in chosen_taxa])
    gap_f = (arr == "-").mean(axis=0)
    # Keep columns with <20% gaps and >=2 distinct amino acids (informative)
    valid_cols = []
    for c in range(arr.shape[1]):
        if gap_f[c] <= 0.20:
            aas = set(arr[:, c]) - {"-", "X", "?"}
            if len(aas) >= 2:
                valid_cols.append((gap_f[c], c))
    valid_cols.sort()
    keep_c = sorted(c for _, c in valid_cols[:2500])

    # Write strict PHYLIP for PhyloBayes
    pb_phy = pb_dir / "core34_soluble_2500aa.phy"
    with open(pb_phy, "w") as fh:
        fh.write(f" {len(chosen_taxa)} {len(keep_c)}\n")
        for i, t in enumerate(chosen_taxa):
            s = "".join(arr[i, c] for c in keep_c)
            fh.write(f"{t}  {s}\n")
    print(f"  [PB-DATA] Built {len(chosen_taxa)}-taxon x {len(keep_c)}-aa soluble core matrix -> {pb_phy}")

    # Launch 2 independent CAT-GTR+G4 chains in parallel: 5 MPI ranks each = 10 CPUs total!
    ranks_per_chain = max(2, max_cpus // 2)
    n_cycles = 600  # 600 CAT-GTR cycles on 34 taxa x 2500 aa (~25-35 min on 5 MPI ranks/chain)
    burnin = 150
    procs = []
    for ch in [1, 2]:
        ch_name = f"catgtr_c{ch}"
        if (pb_dir / f"{ch_name}.treelist").exists():
            lines = (pb_dir / f"{ch_name}.treelist").read_text().splitlines()
            if len(lines) >= n_cycles - 10:
                print(f"  [CACHE] PhyloBayes chain {ch} already has {len(lines)} cycles")
                continue
        cmd = [
            "nice", "-n", "10", "mpirun", "--oversubscribe", "-np", str(ranks_per_chain),
            "pb_mpi", "-d", str(pb_phy.resolve()), "-cat", "-gtr", "-dgam", "4",
            "-x", "1", str(n_cycles), ch_name,
        ]
        print(f"  [RUN]   PhyloBayes-MPI CAT-GTR+G4 Chain {ch} ({ranks_per_chain} MPI ranks, {n_cycles} cycles) ...")
        procs.append(subprocess.Popen(cmd, cwd=str(pb_dir), env=low_prio_env(1), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True))

    for p in procs:
        p.wait()

    # Convergence check (bpcomp) & consensus tree
    bp_res = subprocess.run(
        ["bpcomp", "-x", str(burnin), "2", "-o", "catgtr_cons", "catgtr_c1", "catgtr_c2"],
        cwd=str(pb_dir), capture_output=True, text=True,
    )
    maxdiff = np.nan
    meandiff = np.nan
    m_max = re.search(r"maxdiff\s*:\s*([0-9.]+)", bp_res.stdout)
    m_mean = re.search(r"meandiff\s*:\s*([0-9.]+)", bp_res.stdout)
    if m_max:
        maxdiff = float(m_max.group(1))
    if m_mean:
        meandiff = float(m_mean.group(1))
    print(f"  [BPCOMP] CAT-GTR+G4 convergence: maxdiff={maxdiff}, meandiff={meandiff}")

    # Posterior Predictive Simulations (PPS) for Compositional Heterogeneity (-comp) & Site Diversity (-div)
    pps_comp_z, pps_comp_p = np.nan, np.nan
    pps_div_z, pps_div_p = np.nan, np.nan
    for flag, label in [("-comp", "comp"), ("-div", "div")]:
        r_pps = subprocess.run(
            ["nice", "-n", "10", "mpirun", "--oversubscribe", "-np", str(ranks_per_chain),
             "readpb_mpi", "-x", str(burnin), "10", flag, "catgtr_c1"],
            cwd=str(pb_dir), env=low_prio_env(1), capture_output=True, text=True,
        )
        # Parse Z-score and pp from stdout or .comp / .div file
        txt = r_pps.stdout
        stat_f = pb_dir / f"catgtr_c1.{label}"
        if stat_f.exists():
            txt += "\n" + stat_f.read_text(errors="ignore")
        mz = re.search(r"z-score\s*:\s*([-0-9.]+)", txt, re.IGNORECASE)
        mp = re.search(r"pp\s*:\s*([0-9.]+)", txt, re.IGNORECASE)
        if label == "comp":
            pps_comp_z = float(mz.group(1)) if mz else np.nan
            pps_comp_p = float(mp.group(1)) if mp else np.nan
        else:
            pps_div_z = float(mz.group(1)) if mz else np.nan
            pps_div_p = float(mp.group(1)) if mp else np.nan
        print(f"  [PPS {label}] Z={mz.group(1) if mz else 'NA'}, pp={mp.group(1) if mp else 'NA'}")

    # Classify consensus tree placement
    cons_tree = pb_dir / "catgtr_cons.con.tre"
    placement, mito_mono, top_sis, pp_sis = "FAILED", False, "", np.nan
    if cons_tree.exists():
        spec5 = importlib.util.spec_from_file_location("phy_inf", Path(__file__).parent / "05_phylogenomic_inference.py")
        phy_inf = importlib.util.module_from_spec(spec5)
        assert spec5.loader is not None
        spec5.loader.exec_module(phy_inf)
        cmap = phy_inf.load_clade_map()
        res_c = phy_inf.classify_mito_placement(cons_tree, cmap)
        placement = str(res_c["placement_category"])
        mito_mono = bool(res_c["mito_monophyletic"])
        top_sis = str(res_c["top_sister_clades"])
        pp_sis = res_c["mito_sister_alrt"]
        print(f"  [CAT-GTR CONSENSUS] {placement} | PP={pp_sis} | sister={top_sis}")

    pb_df = pd.DataFrame(
        [
            {
                "model": "PhyloBayes_CAT_GTR_G4",
                "n_taxa": len(chosen_taxa),
                "n_sites": len(keep_c),
                "cycles_per_chain": n_cycles,
                "burnin": burnin,
                "bpcomp_maxdiff": maxdiff,
                "bpcomp_meandiff": meandiff,
                "mito_monophyletic": mito_mono,
                "sister_pp": pp_sis,
                "top_sister_clades": top_sis,
                "placement_category": placement,
                "pps_comp_zscore": pps_comp_z,
                "pps_comp_pp": pps_comp_p,
                "pps_div_zscore": pps_div_z,
                "pps_div_pp": pps_div_p,
            }
        ]
    )
    pb_df.to_csv(out_dir / "phylobayes_catgtr_summary.tsv", sep="\t", index=False)
    return pb_df


def plot_phase2_synthesis(
    graft_df: pd.DataFrame,
    trackB_hyp: Path,
    trackC_hyp: Path,
    out_fig: Path,
) -> None:
    """Plot 3-panel Phase-2 pressure-test synthesis figure."""
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(1, 3, figsize=(19.5, 6.4))

    # Panel A: Apples-to-Apples Graft Test across 5 Model Families (Track A)
    ax1 = axes[0]
    dcols = [c for c in ["dL_LG_C60_F_G4", "dL_Qpfam_C60_F_R4", "dL_WAG_C60_F_R4", "dL_EX_EHO_F_R4", "dL_GFmix"] if c in graft_df.columns]
    if dcols:
        m1 = graft_df[["graft_position"] + dcols].melt(id_vars="graft_position", var_name="Model", value_name="deltaL")
        m1["neg_deltaL"] = -m1["deltaL"]
        m1["Model"] = m1["Model"].str.replace("dL_", "")
        sns.barplot(data=m1, y="graft_position", x="neg_deltaL", hue="Model", ax=ax1)
        ax1.set_xlabel("ΔlnL vs. Best Graft Position (0 = Best)", fontsize=10)
        ax1.set_ylabel("")
        ax1.set_title("A. Apples-to-Apples Graft Test (Track A)\n5 Distinct Evolutionary Model Families", fontsize=11, fontweight="bold")
        ax1.legend(fontsize=7.8, loc="lower left")

    # Panel B: Track B (Nuclear-Encoded EGT Proteome, GC-balanced!)
    ax2 = axes[1]
    if trackB_hyp.exists():
        tb = pd.read_csv(trackB_hyp, sep="\t").sort_values("gfmix_deltaL")
        m2 = tb[["hypothesis", "deltaL", "gfmix_deltaL"]].melt(id_vars="hypothesis", var_name="Model", value_name="dL")
        m2["neg_dL"] = -m2["dL"]
        m2["Model"] = m2["Model"].map({"deltaL": "Stationary LG+C60+F+G4", "gfmix_deltaL": "Non-Stationary GFmix"})
        sns.barplot(data=m2, y="hypothesis", x="neg_dL", hue="Model", palette=["#ff7f0e", "#1f77b4"], ax=ax2)
        ax2.set_xlabel("ΔlnL vs. Best Track B Tree (0 = Best)", fontsize=10)
        ax2.set_ylabel("")
        ax2.set_title("B. Track B: Nuclear-Encoded EGT Proteome\n(Zero mtDNA Genes; GC-Balanced Nuclear Genes)", fontsize=11, fontweight="bold")
        ax2.legend(fontsize=8, loc="lower left")

    # Panel C: Track C (16S + 23S rRNA DNA)
    ax3 = axes[2]
    if trackC_hyp.exists():
        tc = pd.read_csv(trackC_hyp, sep="\t").sort_values("deltaL")
        colors = ["#2ca02c" if p >= 0.05 else "#d62728" for p in tc["p_AU"]]
        ax3.barh(np.arange(len(tc)), -tc["deltaL"], color=colors, alpha=0.85, edgecolor="black", linewidth=0.5)
        ax3.set_yticks(np.arange(len(tc)))
        ax3.set_yticklabels(tc["hypothesis"], fontsize=9)
        ax3.set_xlabel("ΔlnL vs. Best rRNA DNA Tree (GTR+F+I+R4)", fontsize=10)
        ax3.set_title("C. Track C: 16S + 23S rRNA DNA\n(Non-Coding Alphabet; Green: p-AU ≥ 0.05)", fontsize=11, fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase 2 model & multi-gene pressure-test suite.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    max_cpus, max_ram_gb, iq_mem_gb = load_compute_limits(args.config)
    seed = int(cfg["phylogenetics"]["random_seed"])

    out_dir = Path("results/pressure_tests")
    out_dir.mkdir(parents=True, exist_ok=True)
    super_faa = Path("data/trimmed/supermatrix_bmge.faa")
    base_tree = Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile")

    graft_df = run_apples_to_apples_graft_tests(super_faa, base_tree, out_dir, max_cpus, max_ram_gb, iq_mem_gb, seed)
    run_concordance_and_astral(super_faa, out_dir, out_dir, max_cpus)
    run_phylobayes_catgtr_pps(out_dir, max_cpus)

    plot_phase2_synthesis(
        graft_df,
        Path("results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv"),
        Path("results/trackC_rrna_dna/trackC_hypothesis_tests.tsv"),
        Path("results/figures/fig8_phase2_pressure_tests.png"),
    )
    print("\n[OK] Phase 2 Pressure Tests complete! Saved results/pressure_tests/* and fig8.")


if __name__ == "__main__":
    main()
