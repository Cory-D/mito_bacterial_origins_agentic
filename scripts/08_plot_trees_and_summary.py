#!/usr/bin/env python3
"""
08_plot_trees_and_summary.py
============================
Generates publication-ready summary figures for the GitHub repository:
  - fig5_perturbation_stability_matrix.png : Visual summary of mitochondrial
    phylogenetic placement and UFBoot/SH-aLRT support across all models,
    biophysical partitions, trimming schemes, site-stripping curves, and
    clade jackknifing experiments.
  - fig6_best_phylogeny_cladogram.png      : Clean collapsed-order cladogram
    of our best site-heterogeneous phylogeny (M2b LG+C60+F+G4 PMSF, Iter 2)
    highlighting Mitochondria, Magnetococcia, Rickettsiales, Pelagibacterales,
    Iodidimonas, deep uncultured orders, and outgroups.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def categorize_short(placement: str) -> str:
    p = str(placement)
    if "stem-Alpha" in p or "ALL Alphaproteobacteria + Magnetococcia" in p:
        return "Sister to ALL Alpha + Magnetococcia (Stem)"
    if "post-Magnetococcia" in p or "crown Alphaproteobacteria" in p:
        return "Sister to Crown Alpha (Post-Magnetococcia)"
    if "Rickettsiales" in p:
        return "Nested: Sister to Rickettsiales"
    if "Pelagibacterales" in p or "HIMB59" in p:
        return "Nested: Sister to Pelagibacterales / HIMB59"
    if "Iodidimonas" in p:
        return "Nested: Near Iodidimonas"
    if "Magnetococcia" in p:
        return "Sister to Magnetococcia"
    if "Non-monophyletic" in p:
        return "Non-monophyletic Mitochondria"
    return "Nested / Other Alphaproteobacteria"


def plot_perturbation_matrix(summary_tsv: Path, out_fig: Path) -> None:
    df = pd.read_csv(summary_tsv, sep="\t")
    df["short_cat"] = df["placement_category"].apply(categorize_short)

    cat_colors = {
        "Sister to ALL Alpha + Magnetococcia (Stem)": "#2ca02c",
        "Sister to Crown Alpha (Post-Magnetococcia)": "#17becf",
        "Sister to Magnetococcia": "#98df8a",
        "Nested: Sister to Rickettsiales": "#d62728",
        "Nested: Sister to Pelagibacterales / HIMB59": "#e377c2",
        "Nested: Near Iodidimonas": "#9467bd",
        "Nested / Other Alphaproteobacteria": "#ff7f0e",
        "Non-monophyletic Mitochondria": "#7f7f7f",
    }

    sns.set_theme(style="whitegrid", context="notebook")
    fig, ax = plt.subplots(figsize=(13.5, max(6.5, 0.42 * len(df))))

    y = np.arange(len(df))
    ufb = df["mito_sister_ufboot"].fillna(0.0).values
    alrt = df["mito_sister_alrt"].fillna(0.0).values
    bar_vals = np.where(df["mito_sister_ufboot"].notna(), ufb, alrt)
    colors = [cat_colors.get(c, "#7f7f7f") for c in df["short_cat"]]

    ax.barh(y, bar_vals, color=colors, edgecolor="black", linewidth=0.5, alpha=0.88, height=0.68)
    ax.set_yticks(y)
    ax.set_yticklabels(df["label"], fontsize=9.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 152)
    ax.axvline(95, color="black", linestyle="--", linewidth=0.9, alpha=0.6)
    ax.set_xlabel("Branch Support (%) for Mitochondrial Sister Clade (UFBoot or SH-aLRT)", fontsize=11)
    ax.set_title("Mitochondrial Placement Stability Across 35 Evolutionary Models & Perturbations", fontsize=12.5, fontweight="bold")

    for i, (_, r) in enumerate(df.iterrows()):
        a_str = f"{r['mito_sister_alrt']:.0f}" if pd.notna(r["mito_sister_alrt"]) else "NA"
        u_str = f"{r['mito_sister_ufboot']:.0f}" if pd.notna(r["mito_sister_ufboot"]) else "NA"
        ax.text(
            min(102, bar_vals[i] + 1.5), i,
            f"aLRT/UFB={a_str}/{u_str} | {r['short_cat']}",
            va="center", ha="left", fontsize=8.0, color="#222222",
        )

    present_cats = [c for c in cat_colors if c in set(df["short_cat"])]
    handles = [mpatches.Patch(color=cat_colors[c], label=c, edgecolor="black") for c in present_cats]
    ax.legend(handles=handles, title="Recovered Placement", loc="lower right", fontsize=8.3, framealpha=0.95)

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_phylogram(tree_path: Path, out_fig: Path) -> None:
    """Plot a clean rectangular phylogram of the best C60-PMSF tree colored by clade."""
    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    mito = pd.read_csv("data/selected_mitochondria.tsv", sep="\t").set_index("taxon_id")

    def get_group_and_label(tid: str) -> Tuple[str, str]:
        if tid in mito.index:
            r = mito.loc[tid]
            grp = "Mitochondria (Jakobida)" if r["group"] == "Jakobida" else "Mitochondria (Other)"
            return grp, f"{r['species']} [{r['group']}]"
        if tid in prok.index:
            r = prok.loc[tid]
            sg = str(r["selection_group"])
            ct = str(r["clade_tag"])
            org = str(r["ncbi_organism_name"])[:30]
            if sg.startswith("Outgroup"):
                return "Outgroups", f"{ct}: {org}"
            if sg == "Magnetococcia":
                return "Magnetococcia", f"Magnetococcia: {org}"
            if ct == "Iodidimonas":
                return "Iodidimonas", f"Iodidimonas: {org}"
            if ct == "Rickettsiales":
                return "Rickettsiales", f"Rickettsiales: {org}"
            if ct in ("Pelagibacterales", "HIMB59"):
                return "Pelagibacterales / HIMB59", f"{ct}: {org}"
            if ct in ("Holosporales", "Paracaedibacterales", "Caedimonadales"):
                return "Holosporales s.l.", f"{ct}: {org}"
            if sg == "Alphaproteobacteria_uncultured":
                return "Uncultured Alpha", f"{ct}: {org}"
            return "Other Alphaproteobacteria", f"{ct}: {org}"
        return "Other", tid

    grp_colors = {
        "Mitochondria (Jakobida)": "#d62728",
        "Mitochondria (Other)": "#ff7f0e",
        "Magnetococcia": "#2ca02c",
        "Rickettsiales": "#9467bd",
        "Pelagibacterales / HIMB59": "#e377c2",
        "Holosporales s.l.": "#8c564b",
        "Iodidimonas": "#17becf",
        "Uncultured Alpha": "#bcbd22",
        "Other Alphaproteobacteria": "#1f77b4",
        "Outgroups": "#666666",
    }

    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    out_taxa = [lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("OUT_") and "MNWR01" not in lf.taxon.label]
    try:
        mrca_out = tree.mrca(taxon_labels=out_taxa)
        if mrca_out is not None and mrca_out.edge is not None and mrca_out != tree.seed_node:
            tree.reroot_at_edge(mrca_out.edge, update_bipartitions=True)
    except Exception:
        pass
    tree.ladderize(ascending=True)

    # Assign x (root-to-tip distance) and y (leaf index / mean child y) coordinates
    x_pos: Dict[object, float] = {tree.seed_node: 0.0}
    for nd in tree.preorder_node_iter():
        if nd == tree.seed_node:
            continue
        x_pos[nd] = x_pos[nd.parent_node] + float(nd.edge_length or 0.0)

    y_pos: Dict[object, float] = {}
    leaves = list(tree.leaf_node_iter())
    for i, lf in enumerate(leaves):
        y_pos[lf] = float(i)
    for nd in tree.postorder_node_iter():
        if not nd.is_leaf():
            y_pos[nd] = float(np.mean([y_pos[ch] for ch in nd.child_node_iter()]))

    fig, ax = plt.subplots(figsize=(14, max(16, 0.17 * len(leaves))))
    max_x = max(x_pos.values())

    for nd in tree.preorder_node_iter():
        if nd.parent_node is not None:
            px, py = x_pos[nd.parent_node], y_pos[nd.parent_node]
            cx, cy = x_pos[nd], y_pos[nd]
            color = "#333333"
            lw = 0.9
            if nd.is_leaf():
                grp, _ = get_group_and_label(nd.taxon.label)
                color = grp_colors.get(grp, "#333333")
                if grp.startswith("Mito") or grp in ("Magnetococcia", "Iodidimonas"):
                    lw = 1.4
            ax.plot([px, px], [py, cy], color="#555555", linewidth=0.8)
            ax.plot([px, cx], [cy, cy], color=color, linewidth=lw)

        if not nd.is_leaf() and nd.label:
            # Show support on well-supported deep nodes
            if len(list(nd.leaf_iter())) >= 4:
                ax.text(x_pos[nd] - 0.008 * max_x, y_pos[nd] + 0.15, nd.label, fontsize=5.8, ha="right", va="bottom", color="#444444")

    for lf in leaves:
        grp, lbl = get_group_and_label(lf.taxon.label)
        color = grp_colors.get(grp, "#222222")
        fw = "bold" if (grp.startswith("Mito") or grp in ("Magnetococcia", "Iodidimonas")) else "normal"
        ax.text(x_pos[lf] + 0.01 * max_x, y_pos[lf], lbl, fontsize=6.4, va="center", ha="left", color=color, fontweight=fw)

    ax.set_xlim(-0.02 * max_x, max_x * 1.42)
    ax.set_ylim(-1, len(leaves) + 1)
    ax.invert_yaxis()
    ax.set_xlabel("Substitutions per Site (LG+C60+F+G4 PMSF, Iter 2)", fontsize=11)
    ax.set_yticks([])
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.set_title(
        "Stationary-Model Compositional Trap (LG+C60+F+G4 PMSF): Splits Rickettsiales by GC% & Pulls Mitochondria to AT-Rich Clades",
        fontsize=11.5, fontweight="bold",
    )

    handles = [mpatches.Patch(color=c, label=g) for g, c in grp_colors.items()]
    ax.legend(handles=handles, loc="lower left", fontsize=8.5, frameon=True, framealpha=0.95)

    plt.tight_layout()
    fig.savefig(out_fig, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate final perturbation stability and phylogeny figures.")
    parser.add_argument("--summary", type=Path, default=Path("results/trees/model_comparison_summary.tsv"))
    parser.add_argument("--tree", type=Path, default=Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile"))
    args = parser.parse_args()

    fig_dir = Path("results/figures")
    fig_dir.mkdir(parents=True, exist_ok=True)
    if args.summary.exists():
        plot_perturbation_matrix(args.summary, fig_dir / "fig5_perturbation_stability_matrix.png")
        print("[OK] Saved fig5_perturbation_stability_matrix.png")
    if args.tree.exists():
        plot_phylogram(args.tree, fig_dir / "fig6_best_phylogeny_cladogram.png")
        print("[OK] Saved fig6_best_phylogeny_cladogram.png")


if __name__ == "__main__":
    main()
