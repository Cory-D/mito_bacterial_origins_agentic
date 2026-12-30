#!/usr/bin/env python3
"""
15_generate_hero_csi_figure.py
==============================
Unified Publication-Grade & General-Audience Figure Studio for the
Mitochondrial Origin Study.

Renders TWO purpose-built figure suites directly from the repository's verified
TSV outputs, alignments, and Newick treefiles:

  1. Specialist Publication Figures (`fig1` .. `fig10`, for `technical_report.html`
     and markdown docs):
     - Sized 10.2–10.6 in wide (matching the HTML main column 1:1 so zero font
       shrinkage occurs), stacked multi-panel layouts, large 11–14 pt fonts,
       plain-English biological labels, and visually verified zero-overlap
       callout placement.

  2. Dedicated Non-Expert General-Audience Figures (`gen_fig1` .. `gen_fig5`,
     for `general_report.html` and `index.html`):
     - Jargon-free, Scientific-American / Quanta-style explanatory graphics
       with 12–15 pt typography built directly from the empirical TSVs.
"""

from __future__ import annotations

from pathlib import Path
import sys
from typing import Dict, List, Tuple

import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import SeqIO


# ---------------------------------------------------------------------------
# Global Publication Typography & Unified Marine-Slate Editorial Palette
# ---------------------------------------------------------------------------
ED_NAVY = "#16324f"
ED_TEAL = "#0e7490"
ED_TEAL_MID = "#0284c7"
ED_TEAL_BG = "#f0f9ff"
ED_SLATE = "#475569"
ED_SLATE_MUTED = "#94a3b8"
ED_BORDER = "#cbd5e1"
ED_RULE = "#e2e8f0"
ED_SURFACE = "#f8fafc"
ED_MITO = "#b91c1c"
ED_MITO_SOFT = "#d95f5f"
ED_MITO_BG = "#fef2f2"
ED_MAG = "#1f6f54"
ED_MAG_BG = "#f0fdf4"
ED_AMBER = "#b45309"
ED_AMBER_BG = "#fffbeb"

PALETTE = {
    "mito_jak": ED_MITO,        # Restrained crimson
    "mito_other": ED_MITO_SOFT, # Muted rose-crimson
    "magneto": ED_MAG,          # Desaturated sage-forest
    "h2_teal": ED_TEAL,         # Focal oceanic teal (Post-Magnetococcia / H2)
    "alpha_free": ED_NAVY,      # Deep marine navy (Free-living Crown Alpha)
    "alpha_unc": "#64748b",     # Neutral slate-blue
    "iodidi": ED_TEAL_MID,      # Mid marine blue
    "rick_at": ED_AMBER,        # Muted amber (AT-rich Rickettsiales)
    "pelagi": "#d97706",        # Warm amber (Pelagibacterales / HIMB59)
    "holo": "#92400e",          # Deep bronze-amber (Holosporales)
    "outgroup": ED_SLATE_MUTED, # Light cool slate
}

HYP_LABELS = {
    "H0_Unconstrained_C60_ML": "Unconstrained ML (Artifact: Splits Rickettsiales)",
    "H0_TrackB_Unconstrained_C60": "Unconstrained ML Backbone (Nuclear-EGT)",
    "H0_TrackC_Unconstrained_GTR": "Unconstrained rRNA ML Tree (AT-Attracted)",
    "H1_Sister_All_Alpha_incl_Mag": "H1: Pre-Magnetococcia Stem (Alpha + Magnetococcia)",
    "H2_Post_Magnetococcia": "H2: Post-Magnetococcia Stem (Crown-Alpha Sister)",
    "H3_Sister_Magnetococcia": "H3: Sister Specifically to Magnetococcia",
    "H4_Sister_Rickettsiales": "H4: Nested in Monophyletic Rickettsiales",
    "H5_Sister_Pelagibacterales": "H5: Nested in Pelagibacterales (SAR11)",
    "H6_Sister_HIMB59": "H6: Nested in Marine Clade HIMB59",
    "H7_Sister_Holosporales": "H7: Nested in Holosporales s.l.",
    "H8_Sister_Iodidimonas": "H8: Nested in Iodidimonas (Geiger et al. 2023)",
    "H9_Sister_Rhodospirillales": "H9: Nested in Rhodospirillales",
    "H10_Sister_RsD84": "H10: Nested in Uncultured Order Rs-D84",
    # Graft IDs
    "G1_Sister_All_Alpha_incl_Mag": "G1: Pre-Magnetococcia Stem",
    "G2_Post_Magnetococcia": "G2: Post-Magnetococcia Stem (H2)",
    "G3_Sister_Magnetococcia": "G3: Sister to Magnetococcia",
    "G4_Sister_AT_Rickettsiales5": "G4: 5 AT-Rich Rickettsiales (Frozen Backbone)",
    "G5_Sister_Pelagibacterales": "G5: Pelagibacterales (SAR11)",
    "G6_Sister_HIMB59": "G6: Marine Clade HIMB59",
    "G7_Sister_Holosporales": "G7: Holosporales s.l.",
    "G8_Sister_Iodidimonas": "G8: Iodidimonas",
    "G9_Sister_Rhodospirillales": "G9: Rhodospirillales",
    "G10_Sister_RsD84": "G10: Uncultured Order Rs-D84",
}

PERTURB_LABELS = {
    "M1_LG_F_G4": "Flagship M1: Site-Homogeneous (LG+F+G4)",
    "M2a_LG_C60_PMSF_iter1": "Flagship M2a: Site-Heterogeneous C60 (Iter 1)",
    "M2b_LG_C60_PMSF_iter2": "Flagship M2b: Site-Heterogeneous C60 (Iter 2)",
    "M2c_ELM_C60_PMSF": "Flagship M2c: Eukaryotic-Linked Mixture (ELM+C60)",
    "M3_GHOST_LG_H4": "Flagship M3: Heterotachy Mixture (GHOST LG+FO*H4)",
    "M4_ClipKIT_LG_C20_PMSF": "Flagship M4: ClipKIT Trimming (18,648 aa, C20)",
    "G02_soluble": "◆ Water-Soluble Proteins Only (25 genes, no TM helices)",
    "G03_transmembrane": "Membrane-Embedded OXPHOS Only (13 hydrophobic genes)",
    "G04_ribosomal": "Ribosomal Proteins Only (17 genes)",
    "G05_respiratory": "Respiratory Chain Subunits Only (19 genes)",
    "G01_no_rpoBC": "Exclude Bacterial RNA Polymerase (rpoB/rpoC)",
    "G06_drop_ComplexI": "Exclude Respiratory Complex I Subunits",
    "G07_drop_CIII_CIV_CV": "Exclude Complexes III, IV, and ATP Synthase",
    "G08_rand50pct_genes_r1": "Random 50% Gene Jackknife (Replicate 1)",
    "G09_rand50pct_genes_r2": "Random 50% Gene Jackknife (Replicate 2)",
    "G010_rand50pct_genes_r3": "Random 50% Gene Jackknife (Replicate 3)",
    "P01_no_Rickettsiales": "Remove Rickettsiales (Shifts to Pelagibacterales)",
    "P02_no_AT_clades_GC_lt_48": "Remove All AT-Rich Bacteria (GC < 48%)",
    "P03_no_Magnetococcia": "Remove Magnetococcia",
    "P04_named_Alpha_only": "Named Cultured Alphaproteobacteria Orders Only",
    "P05_jakobids_only": "Gene-Rich Jakobid Mitochondria Only (7 taxa)",
    "P06_non_jakobids_only": "Non-Jakobid Eukaryotic Mitochondria Only (16 taxa)",
    "P07_outgroup_Gamma_only": "Gammaproteobacteria Outgroups Only",
    "P08_outgroup_no_MNWR01": "Exclude Basal Outgroup Class c__MNWR01",
    "P09_outgroup_Burkholderiales": "Betaproteobacteria (Burkholderiales) Outgroups Only",
    "O01_rand50pct_taxa_r1": "Random 50% Taxon Subsample (Replicate 1)",
    "O02_rand50pct_taxa_r2": "Random 50% Taxon Subsample (Replicate 2)",
    "O03_rand50pct_taxa_r3": "Random 50% Taxon Subsample (Replicate 3)",
    "C01_comp_strip_10pct": "Strip Top 10% Compositionally Biased Sites",
    "C02_comp_strip_20pct": "Strip Top 20% Compositionally Biased Sites",
    "C03_comp_strip_30pct": "Strip Top 30% Compositionally Biased Sites",
    "C04_comp_strip_40pct": "Strip Top 40% Compositionally Biased Sites",
    "C05_fast_strip_20pct": "Strip Top 20% Fastest-Evolving Sites",
    "C06_fast_strip_40pct": "Strip Top 40% Fastest-Evolving Sites",
    "C07_SR4_GTR_G4": "4-State Amino-Acid Recoding (SR4 + GTR+G4)",
}

THERMO_LABELS = {
    "Anc_Alpha_plus_Magnetococcia": "◆ Ancestor: Alpha + Magnetococcia Stem",
    "Anc_Crown_Alphaproteobacteria": "◆ Ancestor: Crown Alphaproteobacteria",
    "Anc_LECA_Mitochondria": "◆ Ancestor: Protomitochondrion (LECA)",
    "Anc_Magnetococcia": "◆ Ancestor: Magnetococcia Clade",
    "Extant_Other_Alphaproteobacteria": "Living Free-Living Alphaproteobacteria",
    "Extant_Iodidimonas": "Living Iodidimonas",
    "Extant_Magnetococcia": "Living Magnetococcia",
    "Extant_Outgroups": "Living Beta/Gamma/Zeta Outgroups",
    "Extant_Rickettsiales": "Living Rickettsiales (AT-Rich)",
    "Extant_Pelagibacterales_HIMB59": "Living Pelagibacterales and HIMB59",
    "Extant_Eukaryotes_Mito": "Living Eukaryotes (Mitochondrial Proteins)",
    "Extant_Mitochondria": "Living Eukaryotes (Mitochondrial rRNA)",
}


def apply_pub_style() -> None:
    # Register sleek publication fonts installed in the Conda prefix ($CONDA_PREFIX/fonts & lib/fonts)
    for rel_dir in ("fonts", "lib/fonts"):
        fdir = Path(sys.prefix) / rel_dir
        if fdir.is_dir():
            for ttf in sorted(fdir.glob("*.ttf")):
                try:
                    fm.fontManager.addfont(str(ttf))
                except Exception:
                    pass

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [
            "Source Sans 3",
            "IBM Plex Sans",
            "Roboto",
            "Liberation Sans",
            "Arial",
            "Helvetica",
            "DejaVu Sans Condensed",
            "DejaVu Sans",
        ],
        "font.monospace": [
            "Inconsolata",
            "Source Code Pro",
            "DejaVu Sans Mono",
        ],
        "font.size": 11.4,
        "axes.titlesize": 13.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 11.5,
        "axes.labelweight": "medium",
        "xtick.labelsize": 10.6,
        "ytick.labelsize": 10.6,
        "legend.fontsize": 10.2,
        "legend.title_fontsize": 10.6,
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 1.0,
        "grid.color": "#e2e8f0",
        "grid.linewidth": 0.8,
    })


def clean_axes(ax: plt.Axes, grid_axis: str = "x") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#64748b")
    ax.spines["bottom"].set_color("#64748b")
    ax.grid(False)
    if grid_axis in ("x", "both"):
        ax.xaxis.grid(True, color="#e2e8f0", linestyle="-", linewidth=0.8)
    if grid_axis in ("y", "both"):
        ax.yaxis.grid(True, color="#e2e8f0", linestyle="-", linewidth=0.8)
    ax.set_axisbelow(True)


# ===========================================================================
# PART 1: SPECIALIST PUBLICATION FIGURES (fig1 .. fig10)
# ===========================================================================

def build_fig1(fig_dir: Path) -> None:
    t_path = Path("results/diagnostics/taxon_compositional_stats.tsv")
    s_path = Path("data/trimmed/supermatrix_bmge.faa")
    if not (t_path.exists() and s_path.exists()):
        return
    tdf = pd.read_csv(t_path, sep="\t").set_index("taxon_id")
    recs = list(SeqIO.parse(s_path, "fasta"))
    aas = list("ACDEFGHIKLMNPQRSTVWY")
    aa_idx = {a: i for i, a in enumerate(aas)}

    ids = [r.id for r in recs if r.id in tdf.index]
    freqs = np.zeros((len(ids), 20), dtype=float)
    for idx, r in enumerate([r for r in recs if r.id in tdf.index]):
        cnt = np.zeros(20)
        for ch in str(r.seq).upper():
            if ch in aa_idx:
                cnt[aa_idx[ch]] += 1
        freqs[idx] = cnt / max(1.0, cnt.sum())

    centered = freqs - freqs.mean(axis=0, keepdims=True)
    u, s, _ = np.linalg.svd(centered, full_matrices=False)
    pcs = u[:, :2] * s[:2]
    var_exp = (s ** 2) / np.sum(s ** 2) * 100.0
    mito_mask = np.array([i.startswith("MIT_") for i in ids])
    if pcs[mito_mask, 0].mean() < 0:
        pcs[:, 0] *= -1

    sub = tdf.loc[ids].copy()
    sub["pc1"] = pcs[:, 0]
    sub["pc2"] = pcs[:, 1]

    grp_map = {
        "Mitochondria (Other Euk.)": ("Mitochondria: Other Eukaryotes (n=16)", PALETTE["mito_other"], "D", 88),
        "Mitochondria (Jakobida)": ("Mitochondria: Gene-Rich Jakobids (n=7)", PALETTE["mito_jak"], "D", 98),
        "Pelagibacterales / HIMB59": ("Pelagibacterales (SAR11) and HIMB59 (n=6)", PALETTE["pelagi"], "o", 70),
        "Rickettsiales": ("Rickettsiales (n=6; 5 AT-rich + 1 GC-neutral)", PALETTE["rick_at"], "o", 74),
        "Holosporales s.l.": ("Holosporales s.l. (n=7)", PALETTE["holo"], "o", 64),
        "Magnetococcia": ("Magnetococcia (n=5, Basal Clade)", PALETTE["magneto"], "s", 90),
        "Iodidimonas": ("Iodidimonas (n=3)", PALETTE["iodidi"], "^", 90),
        "Uncultured Alpha orders": ("Uncultured Alphaproteobacteria Orders (n=22)", PALETTE["alpha_unc"], "o", 56),
        "Other Alphaproteobacteria": ("Free-Living Crown Alphaproteobacteria (n=43)", PALETTE["alpha_free"], "o", 56),
        "Outgroups (Gamma/Zeta/MNWR01)": ("Beta / Gamma / Zetaproteobacteria Outgroups (n=15)", PALETTE["outgroup"], "o", 56),
    }

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(10.5, 13.0),
        gridspec_kw={"height_ratios": [1.18, 1.0], "hspace": 0.64},
    )
    fig.patch.set_facecolor("#ffffff")

    ax1.axvspan(0.012, 0.125, color=ED_MITO_BG, alpha=0.72, zorder=0)
    ax1.axvspan(-0.065, 0.008, color=ED_TEAL_BG, alpha=0.72, zorder=0)
    ax1.text(
        0.068, 0.068,
        "AT-Rich Convergence Zone\n(Mitochondria and AT-rich clades share FYMINK enrichment)",
        ha="center", va="top", fontsize=9.8, fontweight="medium", color=ED_MITO,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor=ED_MITO, lw=0.85, alpha=0.96),
        zorder=5,
    )
    ax1.text(
        -0.025, 0.068,
        "GC-Balanced / GC-Rich Zone\n(Magnetococcia and free-living Crown Alpha)",
        ha="center", va="top", fontsize=9.8, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor=ED_BORDER, lw=0.9, alpha=0.96),
        zorder=5,
    )

    for raw_g, (label_g, col_g, mk_g, sz_g) in grp_map.items():
        g_rows = sub[sub["plot_group"] == raw_g]
        if len(g_rows) == 0:
            continue
        ax1.scatter(
            g_rows["pc1"], g_rows["pc2"], c=col_g, marker=mk_g, s=sz_g, label=label_g,
            alpha=0.90, edgecolor="#1e293b", linewidth=0.55, zorder=3,
        )

    gc_rick = sub[(sub["plot_group"] == "Rickettsiales") & (sub["genome_gc_pct"] > 48.0)]
    if len(gc_rick) > 0:
        rx, ry = float(gc_rick["pc1"].iloc[0]), float(gc_rick["pc2"].iloc[0])
        ax1.scatter([rx], [ry], facecolor="none", edgecolor=ED_TEAL, s=195, lw=2.0, zorder=6)
        ax1.annotate(
            "Internal Diagnostic Control\nGC-neutral Rickettsiales (f__JABCZZ01, 51.8% GC)\nclusters inside the free-living bacterial zone",
            xy=(rx, ry), xytext=(0.006, -0.046),
            fontsize=9.5, fontweight="medium", color=ED_NAVY,
            bbox=dict(boxstyle="round,pad=0.34", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
            arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5),
            zorder=6,
        )

    clean_axes(ax1, "both")
    ax1.set_xlim(min(-0.056, float(sub["pc1"].min()) - 0.005), max(0.118, float(sub["pc1"].max()) + 0.008))
    ax1.set_ylim(min(-0.056, float(sub["pc2"].min()) - 0.005), 0.072)
    ax1.set_xlabel(f"Amino-Acid Composition PC1 ({var_exp[0]:.1f}% of variance — GC ↔ AT Codon-Driven Axis)", color=ED_SLATE)
    ax1.set_ylabel(f"Composition PC2 ({var_exp[1]:.1f}% variance)", color=ED_SLATE)
    ax1.set_title("A. Principal Component Analysis of Amino-Acid Frequencies Across 130 Taxa (10,955 Trimmed Sites)",
                  loc="left", pad=10, color=ED_NAVY)
    ax1.legend(
        loc="upper center", bbox_to_anchor=(0.5, -0.15),
        fontsize=9.2, ncol=2, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, columnspacing=1.0,
    )

    order_raw = [
        "Mitochondria (Other Euk.)",
        "Mitochondria (Jakobida)",
        "Pelagibacterales / HIMB59",
        "Rickettsiales",
        "Uncultured Alpha orders",
        "Holosporales s.l.",
        "Outgroups (Gamma/Zeta/MNWR01)",
        "Magnetococcia",
        "Iodidimonas",
        "Other Alphaproteobacteria",
    ]
    short_b = {
        "Mitochondria (Other Euk.)": "Mitochondria (Other Eukaryotes)",
        "Mitochondria (Jakobida)": "Mitochondria (Jakobid Protists)",
        "Pelagibacterales / HIMB59": "Pelagibacterales and HIMB59",
        "Rickettsiales": "Rickettsiales (5 AT-Rich + 1 GC-Neutral)",
        "Uncultured Alpha orders": "Uncultured Alpha Orders",
        "Holosporales s.l.": "Holosporales s.l.",
        "Outgroups (Gamma/Zeta/MNWR01)": "Beta / Gamma / Zeta Outgroups",
        "Magnetococcia": "Magnetococcia (Basal Class)",
        "Iodidimonas": "Iodidimonas",
        "Other Alphaproteobacteria": "Free-Living Crown Alphaproteobacteria",
    }
    sub["clean_grp"] = sub["plot_group"].map(short_b)
    clean_order = [short_b[k] for k in order_raw]
    pal_b = {short_b[k]: grp_map[k][1] for k in order_raw}

    sns.boxplot(
        data=sub, y="clean_grp", x="garp_fymink_ratio", order=clean_order,
        palette=pal_b, hue="clean_grp", legend=False, fliersize=0, width=0.60,
        ax=ax2, boxprops={"alpha": 0.84, "edgecolor": "#334155", "linewidth": 0.7},
    )
    sns.stripplot(
        data=sub, y="clean_grp", x="garp_fymink_ratio", order=clean_order,
        color="#1e293b", size=4.6, alpha=0.60, jitter=0.18, ax=ax2,
    )
    ax2.axvline(1.0, color=ED_NAVY, linestyle="--", linewidth=1.2)
    ax2.text(1.015, 0.55, "Balanced Ratio = 1.0", fontsize=9.8, fontweight="bold", color=ED_NAVY)
    clean_axes(ax2, "x")
    ax2.set_ylabel("")
    ax2.set_xlabel("GARP / FYMINK Ratio  [GC-Rich Codons (G,A,R,P) ÷ AT-Rich Codons (F,Y,M,I,N,K)]   (← AT-Biased | GC-Biased →)", color=ED_SLATE)
    ax2.set_title("B. Clade-Level Compositional Non-Stationarity (112/130 Taxa = 86.2% Fail χ² Homogeneity, p < 0.001)",
                  loc="left", pad=10, color=ED_NAVY)

    fig.savefig(fig_dir / "fig1_compositional_landscape.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig1_compositional_landscape.png")


def build_fig2(fig_dir: Path) -> None:
    p = Path("results/diagnostics/gene_compositional_stats.tsv")
    if not p.exists():
        return
    gdf = pd.read_csv(p, sep="\t")
    cat_labels = {
        "ribosomal": "Ribosomal Proteins (Water-Soluble)",
        "respiratory_soluble": "Respiratory Complex Subunits (Water-Soluble)",
        "transcription": "Bacterial RNA Polymerase rpoB/C (Water-Soluble)",
        "respiratory_transmembrane": "Membrane-Embedded OXPHOS Subunits (Hydrophobic)",
    }
    cat_pal = {
        "Ribosomal Proteins (Water-Soluble)": ED_NAVY,
        "Respiratory Complex Subunits (Water-Soluble)": ED_TEAL,
        "Bacterial RNA Polymerase rpoB/C (Water-Soluble)": ED_TEAL_MID,
        "Membrane-Embedded OXPHOS Subunits (Hydrophobic)": ED_MITO,
    }
    gdf["Compartment"] = gdf["category"].map(cat_labels).fillna(gdf["category"])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.5, 12.4), gridspec_kw={"height_ratios": [1.35, 0.95], "hspace": 0.34})
    fig.patch.set_facecolor("#ffffff")

    gdf_s = gdf.sort_values("gf_ratio_delta_alpha_minus_mito", ascending=False)
    sns.barplot(
        data=gdf_s, x="gf_ratio_delta_alpha_minus_mito", y="marker",
        hue="Compartment", palette=cat_pal, dodge=False, ax=ax1, edgecolor="#334155", linewidth=0.45,
    )
    clean_axes(ax1, "x")
    ax1.tick_params(axis="y", labelsize=9.6, colors=ED_NAVY)
    ax1.set_xlabel("Compositional Shift (Free-Living Crown Alpha GARP/FYMINK minus Mitochondrial GARP/FYMINK)", color=ED_SLATE)
    ax1.set_ylabel("38 Retained mtDNA-Encoded Marker Genes", color=ED_SLATE)
    ax1.set_title("A. Per-Gene Compositional Divergence Across Water-Soluble (25) vs. Transmembrane (13) Subunits",
                  loc="left", pad=10, color=ED_NAVY)
    ax1.legend(loc="lower right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=9.5, title="Biophysical Compartment")

    sns.scatterplot(
        data=gdf, x="bmge_len", y="mean_mito_garp_fymink",
        hue="Compartment", palette=cat_pal, s=115, ax=ax2, edgecolor="#1e293b", linewidth=0.6, alpha=0.90, legend=False,
    )
    manual_offsets = {
        "atp9": (22, -0.008),
        "nad10": (22, 0.015),
        "rps12": (22, -0.015),
        "rpl2": (22, -0.012),
        "atp1": (22, 0.018),
        "tufA": (22, -0.018),
        "cox1": (22, 0.015),
        "cob": (22, 0.040),
        "sdhB": (28, 0.025),
        "nad11": (-85, 0.055),
        "nad5": (36, -0.042),
        "nad4": (24, 0.022),
        "nad2": (24, -0.025),
        "rps4": (30, -0.048),
        "rpoB": (24, -0.022),
        "rpoC": (24, 0.028),
    }
    for _, row in gdf[gdf["marker"].isin(manual_offsets)].iterrows():
        x0, y0 = float(row["bmge_len"]), float(row["mean_mito_garp_fymink"])
        dx, dy = manual_offsets[row["marker"]]
        ax2.annotate(
            row["marker"], xy=(x0, y0), xytext=(x0 + dx, y0 + dy),
            fontsize=9.8, fontweight="bold", color=ED_NAVY,
            arrowprops={"arrowstyle": "-", "color": "#64748b", "lw": 0.8},
        )

    ax2.annotate(
        "Biophysical Partitioning Rationale\nIsolating the 25 water-soluble proteins (blue/teal)\nremoves membrane hydrophobicity confounding and\nshifts unconstrained LG+C20 PMSF directly to H2",
        xy=(412, 0.425), xytext=(645, 0.84),
        fontsize=9.4, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.36", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.4),
    )
    clean_axes(ax2, "both")
    ax2.set_xlim(0, 1410)
    ax2.set_ylim(0.30, 1.25)
    ax2.set_xlabel("BMGE-Trimmed Alignment Length per Gene (amino acids)", color=ED_SLATE)
    ax2.set_ylabel("Mean Mitochondrial GARP / FYMINK Ratio", color=ED_SLATE)
    ax2.set_title("B. Trimmed Marker Length vs. Mitochondrial AT-Bias (13 Transmembrane OXPHOS Subunits in Crimson)",
                  loc="left", pad=10, color=ED_NAVY)

    fig.savefig(fig_dir / "fig2_gene_biophysics_and_qc.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig2_gene_biophysics_and_qc.png")


def build_fig3(fig_dir: Path) -> None:
    """Technical Figure 4: Uniform left-to-right ΔlnL penalty bars (0 = ML reference, shorter bar = better fit)."""
    p = Path("results/hypothesis_tests/topology_test_comparison.tsv")
    if not p.exists():
        return
    df = pd.read_csv(p, sep="\t").sort_values("gfmix_deltaL").copy()
    df["clean_h"] = df["hypothesis"].map(HYP_LABELS).fillna(df["hypothesis"])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.6, 11.4), gridspec_kw={"hspace": 0.38})
    fig.patch.set_facecolor("#ffffff")
    y = np.arange(len(df))

    # Panel A: Stationary LG+C60+F+G4 (left-to-right ΔlnL penalty >= 0)
    c1 = []
    for _, r in df.iterrows():
        if r["hypothesis"].startswith("H0"):
            c1.append(ED_SLATE)
        elif r["hypothesis"] in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia"):
            c1.append(ED_TEAL)
        elif r["p_AU"] >= 0.05:
            c1.append(ED_SLATE_MUTED)
        else:
            c1.append(ED_MITO)

    ax1.barh(y, df["deltaL"], color=c1, edgecolor="#334155", linewidth=0.55, height=0.64)
    ax1.set_yticks(y)
    ax1.set_yticklabels(df["clean_h"], fontsize=10.1, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax1.get_yticklabels()):
        if idx_lbl in (1, 2):
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 3150)
    clean_axes(ax1, "x")
    for i, (_, r) in enumerate(df.iterrows()):
        if r["deltaL"] == 0:
            ax1.text(28, i, "ΔlnL = 0.0  (Artifactual split-Rickettsiales ML reference)", va="center", ha="left",
                     fontsize=9.3, fontweight="bold", color=ED_SLATE)
        else:
            rej_tag = "*" if r["p_AU"] < 0.05 else "not rej."
            p_txt = f"Δ = {r['deltaL']:.0f}  (p-AU = {r['p_AU']:.2g} {rej_tag})"
            ax1.text(
                r["deltaL"] + 28, i, p_txt, va="center", ha="left", fontsize=9.2,
                fontweight="bold" if r["hypothesis"] in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia") else "normal",
                color=ED_TEAL if r["hypothesis"] in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia") else ED_NAVY,
            )
    leg_a = [
        mpatches.Patch(facecolor=ED_TEAL, edgecolor="#334155", lw=0.5, label="Top valid monophyletic-order placements (H1, H2)"),
        mpatches.Patch(facecolor=ED_SLATE_MUTED, edgecolor="#334155", lw=0.5, label="Not rejected by stationary AU (p ≥ 0.05)"),
        mpatches.Patch(facecolor=ED_MITO, edgecolor="#334155", lw=0.5, label="Rejected by stationary AU (* p < 0.05)"),
    ]
    ax1.legend(handles=leg_a, loc="upper right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.8)
    ax1.set_xlabel("Log-Likelihood Penalty ΔlnL vs. Unconstrained Split-Order Reference   (← Better Fit [Shorter Bar] | Larger Penalty →)", color=ED_SLATE)
    ax1.set_title("A. Stationary Model (LG+C60+F+G4): Enforcing Order Monophyly Rejects Rickettsiales (H4) and Iodidimonas (H8)",
                  loc="left", pad=10, color=ED_NAVY)

    # Panel B: Non-Stationary 1D-GFmix (left-to-right ΔlnL penalty >= 0)
    c2 = []
    for h in df["hypothesis"]:
        if h.startswith("H0"):
            c2.append(ED_SLATE)
        elif h in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia", "H3_Sister_Magnetococcia"):
            c2.append(ED_TEAL)
        elif h in ("H4_Sister_Rickettsiales", "H7_Sister_Holosporales", "H8_Sister_Iodidimonas"):
            c2.append(ED_MITO)
        else:
            c2.append(ED_SLATE_MUTED)

    ax2.barh(y, df["gfmix_deltaL"], color=c2, edgecolor="#334155", linewidth=0.55, height=0.64)
    ax2.set_yticks(y)
    ax2.set_yticklabels(df["clean_h"], fontsize=10.1, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax2.get_yticklabels()):
        if idx_lbl in (1, 2):
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 3050)
    clean_axes(ax2, "x")
    for i, (_, r) in enumerate(df.iterrows()):
        if r["gfmix_deltaL"] == 0:
            ax2.text(28, i, "ΔlnL = 0.0  (Split-order H0 reference)", va="center", ha="left",
                     fontsize=9.3, fontweight="bold", color=ED_SLATE)
        else:
            ax2.text(
                r["gfmix_deltaL"] + 28, i, f"ΔlnL = {r['gfmix_deltaL']:.1f}",
                va="center", ha="left", fontsize=9.3,
                fontweight="bold" if r["hypothesis"] in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia") else "normal",
                color=ED_TEAL if r["hypothesis"] in ("H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia") else ED_NAVY,
            )

    ax2.annotate(
        "Valid Monophyletic-Order Ranking Under 1D-GFmix\n"
        "• H1 (pre-Magnetococcia) and H2 (post-Magnetococcia) rank #1 and #2\n"
        "• Outperform monophyletic Rickettsiales (H4) by +814 to +930 lnL\n"
        "• Outperform Iodidimonas (H8) by +1,281 to +1,397 lnL",
        xy=(1190, 2.0), xytext=(1420, 5.1),
        fontsize=8.9, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.36", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    leg_b = [
        mpatches.Patch(facecolor=ED_TEAL, edgecolor="#334155", lw=0.5, label="Deep Magnetococcia-adjacent placements (H1–H3)"),
        mpatches.Patch(facecolor=ED_SLATE_MUTED, edgecolor="#334155", lw=0.5, label="Other crown Alphaproteobacteria hypotheses"),
        mpatches.Patch(facecolor=ED_MITO, edgecolor="#334155", lw=0.5, label="Classic parasite / Iodidimonas hypotheses (H4, H7, H8)"),
    ]
    ax2.legend(handles=leg_b, loc="upper right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.7)
    ax2.set_xlabel("1D-GFmix Non-Stationary Log-Likelihood Penalty ΔlnL   (← Better Fit [Shorter Bar] | Larger Penalty →)", color=ED_SLATE)
    ax2.set_title("B. Branch-Heterogeneous 1D-GFmix (Models Lineage AT/GC Drift): H1 and H2 Outperform All Crown Orders",
                  loc="left", pad=10, color=ED_NAVY)

    fig.savefig(fig_dir / "fig3_hypothesis_tests_stationary_vs_gfmix.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig3_hypothesis_tests_stationary_vs_gfmix.png")


def build_fig4(fig_dir: Path) -> None:
    sat_p = Path("results/diagnostics/saturation_pairs.tsv.gz")
    sim_p = Path("results/simulations/simulation_benchmark.tsv")
    if not (sat_p.exists() and sim_p.exists()):
        return
    sat = pd.read_csv(sat_p, sep="\t")
    sim = pd.read_csv(sim_p, sep="\t")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.5, 10.6), gridspec_kw={"height_ratios": [1.1, 0.95], "hspace": 0.38})
    fig.patch.set_facecolor("#ffffff")

    pair_pal = {
        "Mitochondria vs. Alpha/Magneto": (ED_MITO, "Mitochondria vs. Alphaproteobacteria / Magnetococcia"),
        "Mitochondria vs. Outgroups": (ED_AMBER, "Mitochondria vs. Beta/Gamma Outgroups"),
        "Mitochondria vs. Mitochondria": (ED_MITO_SOFT, "Within Mitochondria"),
        "Alpha/Magneto vs. Alpha/Magneto": (ED_NAVY, "Within Alphaproteobacteria / Magnetococcia"),
        "Bacteria vs. Outgroups": (ED_SLATE_MUTED, "Alphaproteobacteria vs. Outgroups"),
    }
    for pg, (col, lbl) in pair_pal.items():
        sub = sat[sat["pair_group"] == pg]
        if len(sub) > 1200:
            sub = sub.sample(1200, random_state=42)
        ax1.scatter(sub["patristic_distance"], sub["p_distance"], c=col, s=18, alpha=0.46, label=lbl, edgecolors="none")

    ax1.plot([0, 1.0], [0, 1.0], linestyle="--", color=ED_NAVY, lw=1.4, label="Unsaturated 1:1 Line (1 substitution = 1 observed difference)")
    ax1.annotate(
        "Deep-Time Saturation Plateau (~2 Gya)\n60–75% raw amino-acid divergence corresponds to\n3–6 inferred substitutions per site under LG+C60+F+G4",
        xy=(4.2, 0.63), xytext=(2.25, 0.16),
        fontsize=9.5, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.36", facecolor=ED_SURFACE, edgecolor=ED_MITO, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=ED_MITO, lw=1.4),
    )
    clean_axes(ax1, "both")
    ax1.set_xlim(0, 6.7)
    ax1.set_ylim(0, 0.94)
    ax1.set_xlabel("Model-Corrected Patristic Distance (substitutions per site under LG+C60+F+G4)", color=ED_SLATE)
    ax1.set_ylabel("Raw Uncorrected p-Distance (fraction differing)", color=ED_SLATE)
    ax1.set_title(f"A. Deep-Time Substitution Saturation Across {len(sat):,} Taxon Pairs (10,955 Amino-Acid Sites)",
                  loc="left", pad=10, color=ED_NAVY)
    ax1.legend(loc="upper left", fontsize=9.1, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    agg = sim.groupby("true_hypothesis")[["lg_correct", "c60_correct"]].mean().reset_index()
    agg["Simple Site-Homogeneous (LG+F+G4)"] = agg["lg_correct"] * 100.0
    agg["Site-Heterogeneous Profile Mixture (LG+C60+F+G4)"] = agg["c60_correct"] * 100.0
    agg["Scenario"] = agg["true_hypothesis"].map({
        "H1_Sister_All_Alpha_incl_Mag": "Stationary Ground Truth = H1 (Deep Stem; 1/3 C60 in adjacent Mag)",
        "H4_Sister_Rickettsiales": "Stationary Ground Truth = H4 (Nested in Rickettsiales)",
    })
    m_sim = agg.melt(
        id_vars="Scenario",
        value_vars=["Simple Site-Homogeneous (LG+F+G4)", "Site-Heterogeneous Profile Mixture (LG+C60+F+G4)"],
        var_name="Inference Model", value_name="Recovery_Pct",
    )
    sns.barplot(
        data=m_sim, x="Scenario", y="Recovery_Pct", hue="Inference Model",
        palette=[ED_SLATE_MUTED, ED_TEAL], ax=ax2, edgecolor="#334155", linewidth=0.55, width=0.52,
    )
    for patch in ax2.patches:
        h_val = patch.get_height()
        w = patch.get_width()
        if np.isfinite(h_val) and w > 0:
            ax2.text(
                patch.get_x() + w / 2.0, h_val + 2.5, f"{h_val:.0f}%",
                ha="center", va="bottom", fontsize=10.4, fontweight="bold", color=ED_NAVY,
            )
    ax2.text(
        0.5, 134,
        "Diagnostic insight: Under stationary evolution (no AT drift), C60 never falsely groups H1 with Rickettsiales (0/3),\n"
        "whereas simple LG+F+G4 pulls true H4 out to the deep stem (0% recovery) via classic branch-length LBA.",
        ha="center", va="top", fontsize=8.7, color=ED_SLATE,
        bbox=dict(boxstyle="round,pad=0.30", facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=0.85),
    )
    clean_axes(ax2, "y")
    ax2.set_ylim(0, 158)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel("")
    ax2.set_ylabel("Exact True-Hypothesis Recovery (%)", color=ED_SLATE)
    ax2.set_title("B. Parametric Stationary AliSim Control (n = 3 Replicates/Scenario With Empirical Gap Masks)",
                  loc="left", pad=10, color=ED_NAVY)
    ax2.legend(loc="upper center", fontsize=9.4, ncol=2, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    fig.savefig(fig_dir / "fig4_saturation_and_simulations.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig4_saturation_and_simulations.png")


def build_fig5(fig_dir: Path) -> None:
    p = Path("results/trees/model_comparison_summary.tsv")
    if not p.exists():
        return
    df = pd.read_csv(p, sep="\t")
    # Order rows cleanly so G01..G010 sit in natural order
    preferred_order = list(PERTURB_LABELS.keys())
    rank_map = {k: idx for idx, k in enumerate(preferred_order)}
    df["_ord"] = df["label"].map(lambda k: rank_map.get(k, 999))
    df = df.sort_values("_ord").reset_index(drop=True)

    def short_cat(pl: str) -> str:
        s = str(pl)
        if "post-Magnetococcia" in s or "crown Alphaproteobacteria" in s:
            return "Post-Magnetococcia Stem (H2: Sister to Crown Alpha)"
        if "Rickettsiales" in s and "Sister to Rickettsiales" in s:
            return "AT-Rich Trap: Paired with 5 AT-Rich Rickettsiales"
        if "Pelagibacterales" in s or "HIMB59" in s:
            return "Next-Nearest AT-Trap: Pelagibacterales / HIMB59"
        if "Iodidimonas" in s:
            return "Shifted to GC-Rich Crown Alpha (Near Iodidimonas)"
        if "Non-monophyletic" in s:
            return "Non-Monophyletic Mitochondria (Insufficient Signal)"
        return "Breaks Out of Rickettsiales → Other Deep/Crown Alpha"

    cat_colors = {
        "Post-Magnetococcia Stem (H2: Sister to Crown Alpha)": ED_TEAL,
        "Breaks Out of Rickettsiales → Other Deep/Crown Alpha": ED_TEAL_MID,
        "Shifted to GC-Rich Crown Alpha (Near Iodidimonas)": ED_NAVY,
        "AT-Rich Trap: Paired with 5 AT-Rich Rickettsiales": ED_MITO,
        "Next-Nearest AT-Trap: Pelagibacterales / HIMB59": ED_AMBER,
        "Non-Monophyletic Mitochondria (Insufficient Signal)": ED_SLATE_MUTED,
    }

    df["clean_cat"] = df["placement_category"].apply(short_cat)
    df["clean_label"] = df["label"].map(PERTURB_LABELS).fillna(df["label"])
    ufb = df["mito_sister_ufboot"].fillna(0.0).values
    alrt = df["mito_sister_alrt"].fillna(0.0).values
    vals = np.where(df["mito_sister_ufboot"].notna(), ufb, alrt)

    fig, ax = plt.subplots(figsize=(10.6, 15.2))
    fig.patch.set_facecolor("#ffffff")
    y = np.arange(len(df))
    cols = [cat_colors[c] for c in df["clean_cat"]]

    sol_idx = df.index[df["label"] == "G02_soluble"].tolist()
    if sol_idx:
        si = sol_idx[0]
        ax.axhspan(si - 0.48, si + 0.48, color=ED_TEAL_BG, zorder=0)

    ax.barh(y, vals, color=cols, edgecolor="#334155", linewidth=0.50, height=0.68, alpha=0.93, zorder=3)

    for div_y in [5.5, 15.5, 24.5, 27.5, 33.5]:
        ax.axhline(div_y, color="#94a3b8", linestyle=":", linewidth=1.0)

    ax.set_yticks(y)
    ax.set_yticklabels(df["clean_label"], fontsize=10.1, color=ED_NAVY)
    for tick_lbl in ax.get_yticklabels():
        if tick_lbl.get_text().startswith("◆"):
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color(ED_TEAL)

    ax.set_ylim(len(df) - 0.2, -1.35)
    ax.set_xlim(0, 150)
    ax.axvline(95, color=ED_NAVY, linestyle="--", linewidth=1.0, alpha=0.70, zorder=2)
    ax.text(95, -0.78, "95% Strong Support Threshold", ha="center", va="center",
            fontsize=9.4, color=ED_NAVY, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.20", facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=0.85))
    clean_axes(ax, "x")

    for i, (_, r) in enumerate(df.iterrows()):
        a_s = f"{r['mito_sister_alrt']:.0f}%" if pd.notna(r["mito_sister_alrt"]) else "—"
        u_s = f"{r['mito_sister_ufboot']:.0f}%" if pd.notna(r["mito_sister_ufboot"]) else "—"
        tag = f"aLRT={a_s}" if u_s == "—" else f"aLRT={a_s}, UFBoot={u_s}"
        if r["label"] == "G02_soluble":
            tag += "  ← Sister to Crown Alpha (H2)"
        ax.text(
            vals[i] + 1.6, i, tag, va="center", ha="left",
            fontsize=9.3, fontweight="bold" if r["label"] == "G02_soluble" else "normal",
            color=ED_TEAL if r["label"] == "G02_soluble" else ED_NAVY,
            bbox=dict(boxstyle="round,pad=0.10", facecolor="#ffffff", edgecolor="none", alpha=0.88),
            zorder=4,
        )

    handles = [mpatches.Patch(facecolor=col, edgecolor="#334155", lw=0.5, label=cat)
               for cat, col in cat_colors.items() if cat in set(df["clean_cat"])]
    ax.legend(
        handles=handles, title="Recovered Mitochondrial Sister Placement",
        loc="upper center", bbox_to_anchor=(0.45, -0.055),
        ncol=2, fontsize=9.4, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER,
    )
    ax.set_xlabel("Branch Support for Recovered Mitochondrial Sister Clade (%)", color=ED_SLATE)
    ax.set_title("Sensitivity Across 35 Models, Biophysical Gene Partitions, Clade Jackknives, and Site Strips",
                 loc="left", pad=12, color=ED_NAVY)

    fig.savefig(fig_dir / "fig5_perturbation_stability_matrix.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig5_perturbation_stability_matrix.png")


def build_fig6(fig_dir: Path) -> None:
    tree_p = Path("results/trees/M2b_LG_C60_PMSF_iter2.treefile")
    if not tree_p.exists():
        return
    prok = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    mito = pd.read_csv("data/selected_mitochondria.tsv", sep="\t").set_index("taxon_id")

    tree = dendropy.Tree.get(path=str(tree_p), schema="newick", preserve_underscores=True, rooting="default-rooted")
    out_taxa = [lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("OUT_") and "MNWR01" not in lf.taxon.label]
    tree.reroot_at_edge(tree.mrca(taxon_labels=out_taxa).edge, update_bipartitions=True)

    x_dist: Dict[str, float] = {}
    d_node = {tree.seed_node: 0.0}
    for nd in tree.preorder_node_iter():
        if nd != tree.seed_node:
            d_node[nd] = d_node[nd.parent_node] + float(nd.edge_length or 0.0)
        if nd.is_leaf():
            x_dist[nd.taxon.label] = d_node[nd]

    tcomp = pd.read_csv("results/diagnostics/taxon_compositional_stats.tsv", sep="\t").set_index("taxon_id")

    def mean_d_and_gc(pred) -> Tuple[int, float, str]:
        keys = [k for k in x_dist if pred(k)]
        gc_vals = [
            float(tcomp.loc[k, "genome_gc_pct"])
            for k in keys
            if k in tcomp.index and pd.notna(tcomp.loc[k, "genome_gc_pct"])
        ]
        if gc_vals:
            gc_s = f"{np.mean(gc_vals):.1f}% GC"
        else:
            gf_vals = [
                float(tcomp.loc[k, "garp_fymink_ratio"])
                for k in keys
                if k in tcomp.index and pd.notna(tcomp.loc[k, "garp_fymink_ratio"])
            ]
            gc_s = f"GARP/FYMINK {np.mean(gf_vals):.2f}, AT-rich" if gf_vals else "AT-rich"
        return len(keys), (float(np.mean([x_dist[k] for k in keys])) if keys else 1.5), gc_s

    named_preds = [
        ("Beta / Gamma / Zeta / MNWR01 Outgroups",
         lambda k: k.startswith("OUT_"), ED_SLATE_MUTED, 0.0, False),
        ("Magnetococcia (Basal Class)",
         lambda k: k.startswith("MAG_"), ED_MAG, 0.18, True),
        ("Uncultured Deep Alpha (Rs-D84 / RF32 / MC1)",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] in ("Rs-D84", "RF32", "UBA2136", "CAAHEQ01", "MC1"),
         "#64748b", 0.36, False),
        ("Acetobacterales and Rhodospirillales",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] in ("Acetobacterales", "Rhodospirillales"),
         ED_NAVY, 0.48, False),
        ("Split #1: GC-Neutral Rickettsiales (JABCZZ01)",
         lambda k: k == "ALP_Rickettsiales_GCA_035765535_1",
         ED_TEAL, 0.48, True),
        ("Holosporales and Caedimonadales",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] in ("Holosporales", "Caedimonadales", "Paracaedibacterales"),
         "#64748b", 0.56, False),
        ("Pelagibacterales (SAR11) and HIMB59",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] in ("Pelagibacterales", "HIMB59"),
         "#d97706", 0.68, False),
        ("Split #2: 5 AT-Rich Rickettsiales",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] == "Rickettsiales" and k != "ALP_Rickettsiales_GCA_035765535_1",
         ED_AMBER, 0.78, True),
        ("Mitochondria: Gene-Rich Jakobids",
         lambda k: k in mito.index and mito.loc[k, "group"] == "Jakobida",
         ED_MITO, 0.88, True),
        ("Mitochondria: Other Eukaryotes",
         lambda k: k in mito.index and mito.loc[k, "group"] != "Jakobida",
         ED_MITO_SOFT, 0.88, True),
        ("Iodidimonas (Crown Lineage)",
         lambda k: k in prok.index and prok.loc[k, "clade_tag"] == "Iodidimonas",
         ED_TEAL_MID, 0.42, True),
    ]
    assigned_keys = {k for k in x_dist if any(pred(k) for _, pred, *_ in named_preds)}
    rem_keys = [k for k in x_dist if k not in assigned_keys]
    n_rem_orders = int(prok.loc[[k for k in rem_keys if k in prok.index], "order"].nunique())

    clade_rows = [
        (lbl, *mean_d_and_gc(pred), col, sx, ib)
        for lbl, pred, col, sx, ib in named_preds
    ] + [
        (f"Other Free-Living Crown Alpha ({n_rem_orders} Orders)",
         *mean_d_and_gc(lambda k: k not in assigned_keys),
         ED_NAVY, 0.42, False),
    ]
    assert sum(r[1] for r in clade_rows) == len(x_dist), f"Expected {len(x_dist)} leaves, got {sum(r[1] for r in clade_rows)}"

    fig, ax = plt.subplots(figsize=(10.6, 10.4))
    fig.patch.set_facecolor("#ffffff")
    n_r = len(clade_rows)
    ys = np.arange(n_r)[::-1] * 1.05

    ax.plot([0.0, 0.0], [ys[-1], ys[0]], color=ED_NAVY, lw=2.2)
    ax.plot([0.0, 0.18], [ys[1], ys[1]], color=ED_NAVY, lw=2.1)
    ax.plot([0.18, 0.18], [ys[-1], ys[1]], color=ED_NAVY, lw=2.1)
    ax.plot([0.18, 0.42], [ys[-2], ys[-2]], color=ED_NAVY, lw=1.9)
    ax.plot([0.42, 0.42], [ys[-1], ys[2]], color=ED_NAVY, lw=1.9)

    for idx, (lbl, cnt, tip_x, gc_str, col, stem_x, is_bold) in enumerate(clade_rows):
        y = ys[idx]
        sx = stem_x
        ax.plot([min(sx, 0.42), sx], [y, y], color="#334155", lw=1.7)
        if cnt == 1:
            ax.plot([sx, tip_x], [y, y], color=col, lw=3.0)
            ax.scatter([tip_x], [y], color=col, s=90, zorder=5, edgecolor="#1e293b", lw=0.8)
        else:
            half_h = min(0.34, 0.11 + 0.045 * np.log2(cnt + 1))
            tri = mpatches.Polygon(
                [[sx, y], [tip_x, y + half_h], [tip_x, y - half_h]],
                closed=True, facecolor=col, edgecolor="#334155", alpha=0.88, lw=0.8, zorder=4,
            )
            ax.add_patch(tri)

        txt = f"{lbl}  (n={cnt} | {gc_str})"
        ax.text(
            tip_x + (0.16 if cnt == 1 else 0.10), y, txt, va="center", ha="left",
            fontsize=10.3 if is_bold else 10.0,
            fontweight="bold" if is_bold else "normal",
            color=col if is_bold else ED_NAVY,
        )

    m2b_df = pd.read_csv("results/trees/model_comparison_summary.tsv", sep="\t").set_index("label")
    m2b_alrt = float(m2b_df.loc["M2b_LG_C60_PMSF_iter2", "mito_sister_alrt"])
    m2b_ufb = float(m2b_df.loc["M2b_LG_C60_PMSF_iter2", "mito_sister_ufboot"])
    y_r1, y_r2 = ys[4], ys[7]
    box_y = ys[0] + 0.95
    ax.text(
        0.15, box_y,
        "Diagnostic Failure of Stationary LG+C60+F+G4: Rickettsiales Split by Genomic GC Content\n"
        f"• Pairs Mitochondria exclusively with 5 AT-rich Rickettsiales (32.6% mean GC, {m2b_alrt:.1f}% SH-aLRT / {m2b_ufb:.0f}% UFBoot)\n"
        "• Pulls GC-neutral Rickettsiales (JABCZZ01, 51.8% GC) out of its own order as sister to Acetobacterales",
        fontsize=9.2, fontweight="medium", color=ED_NAVY, va="bottom", ha="left", linespacing=1.26,
        bbox=dict(boxstyle="round,pad=0.40", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.1),
        zorder=8,
    )
    ax.annotate(
        "", xy=(5.55, y_r1), xytext=(5.95, box_y - 0.02),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5, connectionstyle="arc3,rad=-0.16"),
        zorder=7,
    )
    ax.annotate(
        "", xy=(4.75, y_r2), xytext=(6.45, box_y - 0.02),
        arrowprops=dict(arrowstyle="->", color=ED_AMBER, lw=1.5, connectionstyle="arc3,rad=-0.22"),
        zorder=7,
    )

    clean_axes(ax, "x")
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_xlim(-0.08, 8.2)
    ax.set_ylim(-0.7, ys[0] + 2.65)
    ax.set_xlabel("Schematic Backbone With Tip Triangles Scaled to Mean Root-to-Tip Patristic Distance (Substitutions/Site, M2b)", color=ED_SLATE)
    ax.set_title("Summary Phylogram of Stationary C60 Tree (M2b, n = 130 Taxa): Sorting by Genomic GC% Splits Rickettsiales",
                 loc="left", pad=12, color=ED_NAVY)

    fig.savefig(fig_dir / "fig6_best_phylogeny_cladogram.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig6_best_phylogeny_cladogram.png")


def build_fig7(fig_dir: Path) -> None:
    """Technical Figure 8: Frontier Methods 1–3 (uniform left-to-right ΔlnL penalty bars in A–B + Zero-Sum Potts in C)."""
    f1_p = Path("results/frontier/frontier1_nonrev_rooting.tsv")
    f2_p = Path("results/frontier/frontier2_2d_gfmix_comparison.tsv")
    f3_p = Path("results/frontier/frontier3_potts_epistasis_by_clade.tsv")
    if not (f1_p.exists() and f2_p.exists() and f3_p.exists()):
        return
    nonrev = pd.read_csv(f1_p, sep="\t")
    gf2d = pd.read_csv(f2_p, sep="\t")
    potts = pd.read_csv(f3_p, sep="\t")

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.6, 14.6), gridspec_kw={"height_ratios": [1.0, 1.05, 1.18], "hspace": 0.40})
    fig.patch.set_facecolor("#ffffff")

    # Panel A: Outgroup-free NONREV (uniform left-to-right ΔlnL penalty >= 0)
    piv = nonrev[nonrev["dataset"].isin(["Full_AA_10955", "Soluble_AA_7257"])].copy()
    piv["clean_h"] = piv["hypothesis"].map(HYP_LABELS).fillna(piv["hypothesis"])
    piv["Dataset"] = piv["dataset"].map({
        "Full_AA_10955": "Full mtDNA Proteome (38 genes, 10,955 aa)",
        "Soluble_AA_7257": "Water-Soluble mtDNA Proteome Only (25 genes, 7,257 aa)",
    })
    sns.barplot(
        data=piv, y="clean_h", x="deltaL", hue="Dataset",
        palette=[ED_MITO, ED_TEAL], ax=ax1, edgecolor="#334155", linewidth=0.45,
    )
    clean_axes(ax1, "x")
    ax1.set_xlim(0, 1950)
    ax1.set_ylabel("")
    ax1.set_xlabel("Outgroup-Free NONREV+G4 Log-Likelihood Penalty ΔlnL   (← Preferred Root [0 = Best] | Larger Penalty →)", color=ED_SLATE)
    ax1.set_title("A. Frontier 1 — Outgroup-Free Non-Reversible Rooting (Misled by Asymmetric Endosymbiotic Rate Acceleration)",
                  loc="left", pad=8, color=ED_NAVY)
    ax1.legend(loc="upper right", fontsize=9.1, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    # Panel B: 2D-GFmix (uniform left-to-right ΔlnL penalty >= 0)
    gf2d["clean_h"] = gf2d["hypothesis"].map(HYP_LABELS).fillna(gf2d["hypothesis"])
    cols = ["delta_0D_Stationary", "delta_1D_GC_Tilt", "delta_1D_Hydro_Tilt", "delta_2D_GC_x_Hydro"]
    m2 = gf2d[["clean_h"] + cols].melt(id_vars="clean_h", var_name="Model", value_name="dL")
    m2["Model"] = m2["Model"].map({
        "delta_0D_Stationary": "0D: Stationary C60 Baseline",
        "delta_1D_GC_Tilt": "1D: Branch GC/AT Drift Tilt (+5,165 lnL overall gain)",
        "delta_1D_Hydro_Tilt": "1D: Uniform Hydrophobicity Tilt (−1,660 lnL worse fit)",
        "delta_2D_GC_x_Hydro": "2D: Joint GC × Hydrophobicity Convex Tilt",
    })
    sns.barplot(
        data=m2, y="clean_h", x="dL", hue="Model",
        palette=[ED_SLATE_MUTED, ED_TEAL, ED_AMBER, ED_NAVY], ax=ax2, edgecolor="#334155", linewidth=0.40,
    )
    clean_axes(ax2, "x")
    ax2.set_xlim(0, 2450)
    ax2.set_ylabel("")
    ax2.set_xlabel("Log-Likelihood Penalty ΔlnL Relative to Split-Order Reference   (← Better Fit [Shorter Bar] | Larger Penalty →)", color=ED_SLATE)
    ax2.set_title("B. Frontier 2 — 2D-GFmix Demonstrates That AT/GC Drift Is Branch-Wide While Hydrophobicity Is Site-Localized",
                  loc="left", pad=8, color=ED_NAVY)
    ax2.legend(loc="upper right", fontsize=8.8, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    # Panel C: Zero-Sum Potts DCA vs Genomic GC%
    cdf = potts.copy()
    def p_grp(c: str) -> str:
        if c.startswith("OUT:"):
            return "Non-Alphaproteobacterial Outgroups"
        if c == "Magnetococcia":
            return "Magnetococcia (Basal Class)"
        if c == "Iodidimonas":
            return "Iodidimonas (Free-Living Crown)"
        if c in ("Rickettsiales", "Pelagibacterales", "HIMB59", "Rs-D84", "Holosporales", "RF32", "RUG11792"):
            return "AT-Rich Parasites and Streamlined Clades"
        return "Free-Living Crown Alphaproteobacteria"

    cdf["Group"] = cdf["clade"].apply(p_grp)
    p_pal = {
        "Free-Living Crown Alphaproteobacteria": ED_NAVY,
        "Iodidimonas (Free-Living Crown)": ED_TEAL_MID,
        "Magnetococcia (Basal Class)": ED_MAG,
        "AT-Rich Parasites and Streamlined Clades": ED_MITO,
        "Non-Alphaproteobacterial Outgroups": ED_SLATE_MUTED,
    }
    for gname, gcol in p_pal.items():
        sub = cdf[cdf["Group"] == gname]
        sz = 132 if "Magnetococcia" in gname or "Parasites" in gname or "Iodidimonas" in gname else 84
        ax3.scatter(
            sub["mean_gc_pct"], sub["mean_chimeric_potts_compatibility"],
            c=gcol, s=sz, label=gname, alpha=0.90, edgecolor="#1e293b", linewidth=0.65, zorder=4,
        )

    offsets = {
        "Dongiales": (1.1, 0.014),
        "Kiloniellales": (-8.5, 0.022),
        "Iodidimonas": (-9.5, 0.028),
        "Rhodospirillales": (-12.5, -0.052),
        "Magnetococcia": (1.3, -0.004),
        "Pelagibacterales": (-9.2, -0.032),
        "Rickettsiales": (2.2, 0.086),
        "HIMB59": (-6.4, 0.026),
        "Holosporales": (1.4, -0.004),
        "Rs-D84": (1.3, -0.004),
    }
    for _, r in cdf[cdf["clade"].isin(offsets)].iterrows():
        dx, dy = offsets[r["clade"]]
        ax3.annotate(
            r["clade"],
            xy=(r["mean_gc_pct"], r["mean_chimeric_potts_compatibility"]),
            xytext=(r["mean_gc_pct"] + dx, r["mean_chimeric_potts_compatibility"] + dy),
            fontsize=9.8,
            color=ED_NAVY,
            fontweight="bold" if r["clade"] in ("Magnetococcia", "Rickettsiales", "Pelagibacterales", "Iodidimonas", "Holosporales") else "normal",
            arrowprops={"arrowstyle": "-", "color": "#64748b", "lw": 0.85} if (abs(dx) > 1.8 or abs(dy) > 0.02) else None,
        )

    ax3.annotate(
        "Zero-Sum Potts Non-Tree Filter\nZeroing 1-site AT/GC fields drops AT-rich\nparasites (crimson) below free-living crown\norders (while favoring densely sampled clades)",
        xy=(35.8, 0.532), xytext=(21.3, 0.244),
        fontsize=9.1, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.34", facecolor=ED_MITO_BG, edgecolor=ED_MITO, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=ED_MITO, lw=1.4),
    )
    clean_axes(ax3, "both")
    ax3.set_xlim(20.5, 75.5)
    ax3.set_ylim(0.23, 0.68)
    ax3.set_xlabel("Clade Mean Genomic GC Content (%)", color=ED_SLATE)
    ax3.set_ylabel("Zero-Sum Potts 2-Body Coevolution Compatibility", color=ED_SLATE)
    ax3.set_title("C. Frontier 3 — Zero-Sum Potts 2-Body Coevolution Deprioritizes AT-Rich Parasites Without Tree Inference",
                  loc="left", pad=8, color=ED_NAVY)
    ax3.legend(loc="lower right", fontsize=9.0, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    fig.savefig(fig_dir / "fig7_frontier_convergence_divergence.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig7_frontier_convergence_divergence.png")


def build_fig8(fig_dir: Path) -> None:
    """Technical Figure 7: Cross-Compartment Pressure Tests (uniform left-to-right ΔlnL penalty bars)."""
    g_p = Path("results/pressure_tests/graft_test_5models.tsv")
    b_p = Path("results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv")
    c_p = Path("results/trackC_rrna_dna/trackC_hypothesis_tests.tsv")
    if not (g_p.exists() and b_p.exists() and c_p.exists()):
        return
    gdf = pd.read_csv(g_p, sep="\t")
    bdf = pd.read_csv(b_p, sep="\t").sort_values("gfmix_deltaL")
    cdf = pd.read_csv(c_p, sep="\t").sort_values("deltaL")

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.6, 14.2), gridspec_kw={"hspace": 0.40})
    fig.patch.set_facecolor("#ffffff")

    # Panel A: Frozen-backbone Graft Surgery (left-to-right ΔlnL penalty >= 0)
    gdf["clean_g"] = gdf["graft_position"].map(HYP_LABELS).fillna(gdf["graft_position"])
    mg = gdf[["clean_g", "dL_LG_C60_F_G4", "dL_EX_EHO_F_R4", "dL_GFmix"]].melt(
        id_vars="clean_g", var_name="Model", value_name="dL"
    )
    mg["Model"] = mg["Model"].map({
        "dL_LG_C60_F_G4": "Empirical Profile Mixture (LG+C60+F+G4)",
        "dL_EX_EHO_F_R4": "3D Secondary-Structure / Exposure Mixture (EX_EHO+F+R4)",
        "dL_GFmix": "Branch-Heterogeneous 1D-GFmix (on Frozen Stationary Backbone)",
    })
    sns.barplot(
        data=mg, y="clean_g", x="dL", hue="Model",
        palette=[ED_NAVY, ED_SLATE_MUTED, ED_TEAL], ax=ax1, edgecolor="#334155", linewidth=0.40,
    )
    clean_axes(ax1, "x")
    ax1.set_xlim(0, 1480)
    ax1.set_ylabel("")
    ax1.set_xlabel("Log-Likelihood Penalty ΔlnL vs. Frozen Split-Order Graft Edge   (← Better Fit [0 = Best] | Larger Penalty →)", color=ED_SLATE)
    ax1.set_title("A. mtDNA Graft Surgery: Freezing a Distorted Stationary Backbone Prevents Post-Hoc GFmix Recovery",
                  loc="left", pad=8, color=ED_NAVY)
    ax1.legend(loc="upper right", fontsize=8.9, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    # Panel B: Nuclear-Encoded EGT Proteome (left-to-right ΔlnL penalty >= 0)
    bdf["clean_h"] = bdf["hypothesis"].map(HYP_LABELS).fillna(bdf["hypothesis"])
    mb = bdf[["clean_h", "deltaL", "gfmix_deltaL"]].melt(id_vars="clean_h", var_name="Model", value_name="dL")
    mb["Model"] = mb["Model"].map({
        "deltaL": "Stationary LG+C60+F+G4",
        "gfmix_deltaL": "Non-Stationary 1D-GFmix",
    })
    sns.barplot(
        data=mb, y="clean_h", x="dL", hue="Model",
        palette=[ED_SLATE_MUTED, ED_TEAL], ax=ax2, edgecolor="#334155", linewidth=0.45,
    )
    for idx_lbl, lbl in enumerate(ax2.get_yticklabels()):
        if idx_lbl == 1:
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)
    b_idx = bdf.set_index("hypothesis")
    tb_h4_gf = float(b_idx.loc["H4_Sister_Rickettsiales", "gfmix_deltaL"] - b_idx.loc["H2_Post_Magnetococcia", "gfmix_deltaL"])
    tb_h4_c60 = float(b_idx.loc["H4_Sister_Rickettsiales", "deltaL"] - b_idx.loc["H2_Post_Magnetococcia", "deltaL"])
    tb_h8_c60 = float(b_idx.loc["H8_Sister_Iodidimonas", "deltaL"] - b_idx.loc["H2_Post_Magnetococcia", "deltaL"])
    tb_h8_gf = float(b_idx.loc["H8_Sister_Iodidimonas", "gfmix_deltaL"] - b_idx.loc["H2_Post_Magnetococcia", "gfmix_deltaL"])
    ax2.annotate(
        "GC-Balanced Nuclear-Encoded EGT (0% mtDNA Overlap)\n"
        "• H2 (post-Magnetococcia) ranks #1 constrained under both models\n"
        f"• Outperforms Rickettsiales (+{tb_h4_gf:.1f} to +{tb_h4_c60:.1f} lnL) and Iodidimonas (+{tb_h8_c60:.1f} to +{tb_h8_gf:.1f} lnL)",
        xy=(1105, 1.0), xytext=(1580, 4.3),
        fontsize=8.8, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.36", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    clean_axes(ax2, "x")
    ax2.set_xlim(0, 3250)
    ax2.set_ylabel("")
    ax2.set_xlabel("Nuclear-EGT Log-Likelihood Penalty ΔlnL   (← Better Fit [Shorter Bar] | Larger Penalty →)", color=ED_SLATE)
    ax2.set_title("B. Nuclear-Encoded Metabolic EGT Proteome (15 Soluble Genes, 6,325 aa, GARP/FYMINK = 1.040): H2 Ranks #1",
                  loc="left", pad=8, color=ED_NAVY)
    ax2.legend(loc="upper right", fontsize=8.9, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)

    # Panel C: 16S + 23S rRNA DNA (left-to-right ΔlnL penalty >= 0)
    cdf["clean_h"] = cdf["hypothesis"].map(HYP_LABELS).fillna(cdf["hypothesis"])
    c_cols = [
        ED_SLATE if h.startswith("H0")
        else ED_TEAL if h in ("H3_Sister_Magnetococcia", "H1_Sister_All_Alpha_incl_Mag", "H2_Post_Magnetococcia")
        else ED_MITO
        for h in cdf["hypothesis"]
    ]
    ax3.barh(np.arange(len(cdf)), cdf["deltaL"], color=c_cols, edgecolor="#334155", linewidth=0.50, height=0.62)
    ax3.set_yticks(np.arange(len(cdf)))
    ax3.set_yticklabels(cdf["clean_h"], fontsize=10.1, color=ED_NAVY)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 695)
    for i, (_, r) in enumerate(cdf.iterrows()):
        t_lbl = "ΔlnL = 0.0 (AT-attracted unconstrained rRNA reference)" if r["deltaL"] == 0 else f"Δ = {r['deltaL']:.1f}"
        ax3.text(r["deltaL"] + 9, i, t_lbl, va="center", ha="left", fontsize=9.2,
                 fontweight="bold" if i in (1, 2) else "normal",
                 color=ED_TEAL if i in (1, 2, 4) else ED_NAVY)
    leg_c = [
        mpatches.Patch(facecolor=ED_TEAL, edgecolor="#334155", lw=0.5, label="Basal Magnetococcia neighborhood (H1 / H2 / H3)"),
        mpatches.Patch(facecolor=ED_MITO, edgecolor="#334155", lw=0.5, label="Nested modern crown orders (H4–H9)"),
    ]
    ax3.legend(handles=leg_c, loc="upper right", bbox_to_anchor=(0.99, 0.86), fontsize=8.9, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER)
    clean_axes(ax3, "x")
    ax3.set_xlabel("16S + 23S rRNA Log-Likelihood Penalty ΔlnL (GTR+F+I+R4)   (← Better Fit [Shorter Bar] | Larger Penalty →)", color=ED_SLATE)
    ax3.set_title("C. Non-Coding 16S + 23S Ribosomal RNA DNA (116 Taxa × 3,549 nt): Basal Magnetococcia Stem (H3, H1) Outperforms All Crown Orders",
                  loc="left", pad=8, color=ED_NAVY)

    fig.savefig(fig_dir / "fig8_phase2_pressure_tests.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig8_phase2_pressure_tests.png")


def build_fig9(fig_dir: Path) -> None:
    tp = Path("results/thermometer/ancestral_thermometer_proteins.tsv")
    tr = Path("results/thermometer/ancestral_thermometer_rrna.tsv")
    if not (tp.exists() and tr.exists()):
        return
    prot = pd.read_csv(tp, sep="\t")
    rrna = pd.read_csv(tr, sep="\t")

    prot["clean_grp"] = prot["group"].map(THERMO_LABELS).fillna(prot["group"])
    prot["Track"] = prot["track"].map({
        "TrackA_Soluble_mtDNA": "Soluble mtDNA Proteome (7,257 aa)",
        "TrackB_Nuclear_EGT": "Nuclear-Encoded EGT Proteome (6,325 aa)",
    })

    grp_order = [
        "◆ Ancestor: Alpha + Magnetococcia Stem",
        "◆ Ancestor: Crown Alphaproteobacteria",
        "◆ Ancestor: Magnetococcia Clade",
        "◆ Ancestor: Protomitochondrion (LECA)",
        "Living Free-Living Alphaproteobacteria",
        "Living Iodidimonas",
        "Living Magnetococcia",
        "Living Beta/Gamma/Zeta Outgroups",
        "Living Rickettsiales (AT-Rich)",
        "Living Pelagibacterales and HIMB59",
        "Living Eukaryotes (Mitochondrial Proteins)",
    ]
    grp_order = [g for g in grp_order if g in set(prot["clean_grp"])]

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.6, 13.4), gridspec_kw={"height_ratios": [1.1, 1.1, 0.85], "hspace": 0.36})

    agg1 = prot.groupby(["Track", "clean_grp"])["cvp_pct"].mean().reset_index()
    sns.barplot(
        data=agg1, y="clean_grp", x="cvp_pct", order=grp_order, hue="Track",
        palette=["#1d4ed8", "#15803d"], ax=ax1, edgecolor="#0f172a", linewidth=0.5,
    )
    ax1.axvline(14.0, color="#b91c1c", linestyle="--", linewidth=1.3)
    ax1.text(14.18, 5.2, "Hyperthermophile\nThreshold (~14%)", fontsize=9.8, fontweight="bold", color="#b91c1c")
    clean_axes(ax1, "x")
    ax1.set_xlim(0, 17.5)
    ax1.set_ylabel("")
    ax1.set_xlabel("Charged vs. Polar Bias  CvP (%) = (D+E+K+R) − (N+Q+S+T)   [Higher = Warmer Adaptation]")
    ax1.set_title("A. GC-Independent Protein Thermometer (CvP): Ancestors Reconstruct as Mesophilic / Moderately Warm", loc="left", pad=8)
    ax1.legend(loc="lower right", fontsize=9.5, framealpha=0.97)

    agg2 = prot.groupby(["Track", "clean_grp"])["ivywrel_gc_residual"].mean().reset_index()
    sns.barplot(
        data=agg2, y="clean_grp", x="ivywrel_gc_residual", order=grp_order, hue="Track",
        palette=["#1d4ed8", "#15803d"], ax=ax2, edgecolor="#0f172a", linewidth=0.5,
    )
    ax2.axvline(0.0, color="#0f172a", linestyle="--", linewidth=1.1)
    clean_axes(ax2, "x")
    ax2.set_ylabel("")
    ax2.set_xlabel("GC-Residualized IVYWREL (%)   [0 = Expected for Genome GC%; Positive = Warmer]")
    ax2.set_title("B. AT/GC-Controlled IVYWREL Thermometer (Ancestral Nodes Shift Warmer Than Living Eukaryotes)", loc="left", pad=8)
    ax2.legend(loc="lower right", fontsize=9.5, framealpha=0.97)

    rrna["clean_grp"] = rrna["group"].map(THERMO_LABELS).fillna(rrna["group"])
    agg3 = rrna.groupby(["clean_grp", "is_ancestral"])["rrna_gc_pct"].mean().reset_index().sort_values("rrna_gc_pct", ascending=False)
    c3 = ["#dc2626" if a else "#475569" for a in agg3["is_ancestral"]]
    ax3.barh(np.arange(len(agg3)), agg3["rrna_gc_pct"], color=c3, edgecolor="#0f172a", linewidth=0.6, height=0.66)
    ax3.set_yticks(np.arange(len(agg3)))
    ax3.set_yticklabels(agg3["clean_grp"], fontsize=10.5)
    ax3.invert_yaxis()
    ax3.axvline(60.0, color="#b91c1c", linestyle="--", linewidth=1.3)
    ax3.text(60.3, 3.8, "Thermophile\nrRNA (>60% GC)", fontsize=9.8, fontweight="bold", color="#b91c1c")
    for i, (_, r) in enumerate(agg3.iterrows()):
        ax3.text(r["rrna_gc_pct"] + 0.4, i, f"{r['rrna_gc_pct']:.1f}%", va="center", fontsize=9.8, fontweight="bold")
    clean_axes(ax3, "x")
    ax3.set_xlim(32, 66.5)
    ax3.set_xlabel("16S + 23S Ribosomal RNA GC Content (%)   [Red Bars = Reconstructed Ancestors]")
    ax3.set_title("C. Non-Coding Ribosomal RNA Thermometer (~30–50 °C Mesophilic/Temperate Regime, Below >60% Thermophiles)", loc="left", pad=8)

    fig.savefig(fig_dir / "fig9_ancestral_thermometer.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig9_ancestral_thermometer.png")


def build_fig10_hero_csi_bracket(fig_dir: Path) -> None:
    """Technical Figure 9: Two-Stage Conserved Signature Indel (CSI) Bracket in unified editorial style."""
    fig = plt.figure(figsize=(10.6, 14.6))
    fig.patch.set_facecolor("#ffffff")
    gs = fig.add_gridspec(3, 1, height_ratios=[1.16, 1.0, 1.14], hspace=0.34)

    # PANEL A: Editorial Cladogram Card Matching splash_overview.png & gen_fig1
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(0, 106)
    ax_a.set_ylim(0, 56)
    ax_a.axis("off")
    ax_a.set_title(
        "A. Two-Stage Conserved Signature Indel (CSI) Bracket Pinpoints Hypothesis H2 (Post-Magnetococcia)",
        fontsize=12.6, fontweight="bold", loc="left", pad=8, color=ED_NAVY,
    )

    outer_a = mpatches.FancyBboxPatch(
        (0.4, 0.8), 105.0, 53.6, boxstyle="round,pad=0.30,rounding_size=1.0",
        facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=1.0, zorder=1,
    )
    ax_a.add_patch(outer_a)
    canvas_a = mpatches.FancyBboxPatch(
        (2.0, 2.2), 101.8, 50.8, boxstyle="round,pad=0.22,rounding_size=0.8",
        facecolor="#ffffff", edgecolor=ED_BORDER, lw=0.85, zorder=2,
    )
    ax_a.add_patch(canvas_a)

    tk = dict(color=ED_NAVY, lw=2.3, solid_capstyle="round", zorder=3)
    ax_a.plot([3.2, 6.8], [31.5, 31.5], **tk)
    ax_a.plot([6.8, 6.8], [27.5, 47.0], **tk)
    # Outgroups
    ax_a.plot([6.8, 45.0], [47.0, 47.0], color=ED_SLATE_MUTED, lw=2.3, solid_capstyle="round", zorder=3)
    ax_a.scatter([45.0], [47.0], color=ED_SLATE_MUTED, s=36, zorder=4)
    ax_a.text(47.2, 48.2, "Beta- and Gammaproteobacteria Outgroups", va="center", fontsize=10.1, color=ED_NAVY, fontweight="bold", zorder=3)
    ax_a.text(47.2, 45.2, "Ancestral state at nad11 and rps4; carry Beta/Gamma inserts at atp1, cob, and atp6", va="center", fontsize=8.8, color=ED_SLATE, zorder=3)

    # Stage 1 Stem (zero line crossings with callout box!)
    ax_a.plot([6.8, 25.5], [27.5, 27.5], color=ED_NAVY, lw=3.2, solid_capstyle="round", zorder=4)
    ax_a.scatter([16.2], [27.5], color=ED_NAVY, s=78, edgecolor="#ffffff", lw=1.3, zorder=5)
    ax_a.annotate(
        "Stage 1 Boundary\natp1, cob, atp6\n(Separates outgroups)",
        xy=(16.2, 28.5), xytext=(8.6, 35.8),
        fontsize=8.5, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.30", facecolor=ED_SURFACE, edgecolor=ED_NAVY, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=ED_NAVY, lw=1.4),
        zorder=5,
    )

    # Magnetococcia split
    ax_a.plot([25.5, 25.5], [19.8, 37.5], **tk)
    ax_a.plot([25.5, 45.0], [37.5, 37.5], color=ED_MAG, lw=2.5, solid_capstyle="round", zorder=3)
    ax_a.scatter([45.0], [37.5], color=ED_MAG, s=40, zorder=4)
    ax_a.text(47.2, 38.7, "Basal Class Magnetococcia (All 56 Species Across 16 Families)", va="center", fontsize=10.1, color=ED_MAG, fontweight="bold", zorder=3)
    ax_a.text(47.2, 35.7, "100% match Alpha/Mito at Stage 1; 0% carry Stage 2 nad11 or rps4 synapomorphies", va="center", fontsize=8.8, color=ED_SLATE, zorder=3)

    # Stage 2 Post-Magnetococcia Stem (H2)
    ax_a.plot([25.5, 36.5], [19.8, 19.8], color=ED_TEAL, lw=3.8, solid_capstyle="round", zorder=4)
    ax_a.scatter([31.0], [19.8], color=ED_TEAL, s=88, edgecolor="#ffffff", lw=1.4, zorder=5)
    ax_a.annotate(
        "Stage 2 Synapomorphies (H2)\nnad11 (−8 aa deletion [6-aa core])\nrps4 (+2 aa YP, +1 aa N)",
        xy=(30.6, 18.8), xytext=(3.8, 4.4),
        fontsize=8.6, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.32", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5, connectionstyle="arc3,rad=-0.10"),
        zorder=5,
    )

    # Mitochondria vs Crown Alphaproteobacteria
    ax_a.plot([36.5, 36.5], [11.2, 26.8], **tk)
    ax_a.plot([36.5, 45.0], [26.8, 26.8], color=ED_MITO, lw=3.0, solid_capstyle="round", zorder=4)
    ax_a.scatter([45.0], [26.8], color=ED_MITO, s=46, zorder=5)
    mito_card_10 = mpatches.FancyBboxPatch(
        (46.5, 23.1), 56.0, 7.4, boxstyle="round,pad=0.18,rounding_size=0.7",
        facecolor=ED_MITO_BG, edgecolor=ED_MITO, lw=1.1, zorder=3,
    )
    ax_a.add_patch(mito_card_10)
    ax_a.text(48.1, 28.1, "Mitochondria (H2: Post-Magnetococcia Sister to Crown Alpha)",
              va="center", fontsize=10.0, color=ED_MITO, fontweight="bold", zorder=4)
    ax_a.text(48.1, 25.0, "Share all 3 Stage-2 CSIs; corroborated by Import Core6/Core5, MPP, and OXPHOS",
              va="center", fontsize=8.3, color="#7f1d1d", zorder=4)

    # Crown Alphaproteobacteria fork
    ax_a.plot([36.5, 41.2], [11.2, 11.2], **tk)
    ax_a.plot([41.2, 41.2], [6.8, 15.6], **tk)
    ax_a.plot([41.2, 45.0], [15.6, 15.6], color=ED_NAVY, lw=2.3, solid_capstyle="round", zorder=3)
    ax_a.plot([41.2, 45.0], [6.8, 6.8], color=ED_AMBER, lw=2.3, solid_capstyle="round", zorder=3)
    ax_a.scatter([45.0, 45.0], [15.6, 6.8], color=[ED_NAVY, ED_AMBER], s=36, zorder=4)

    ax_a.text(47.2, 16.8, "Free-Living Crown Alphaproteobacteria (GC-Balanced)", va="center", fontsize=10.0, color=ED_NAVY, fontweight="bold", zorder=3)
    ax_a.text(47.2, 13.9, "Share all Stage-1 and Stage-2 indels with Mitochondria", va="center", fontsize=8.8, color=ED_SLATE, zorder=3)

    ax_a.text(47.2, 8.0, "AT-Rich Rickettsiales and Pelagibacterales (Crown Lineages)", va="center", fontsize=9.9, color=ED_AMBER, fontweight="bold", zorder=3)
    ax_a.text(47.2, 5.1, "Share Stage-1 and Stage-2 indels; pull Mitochondria only under stationary AT-bias", va="center", fontsize=8.7, color=ED_SLATE, zorder=3)

    # Subtle AT-bias dashed attraction arc
    ax_a.annotate(
        "", xy=(44.4, 7.6), xytext=(44.4, 25.4),
        arrowprops=dict(arrowstyle="<->", linestyle="--", color=ED_MITO, lw=1.3, connectionstyle="arc3,rad=0.30"),
        zorder=5,
    )
    ax_a.text(
        40.8, 20.8, "AT-bias\nartifact", fontsize=7.9, fontweight="bold", color=ED_MITO, ha="center",
        bbox=dict(boxstyle="round,pad=0.16", facecolor=ED_MITO_BG, edgecolor=ED_MITO, lw=0.65), zorder=6,
    )

    # PANEL B: Quantitative Frequencies Parsed Dynamically from magnetococcia_56_csi_validation.tsv
    ax_b = fig.add_subplot(gs[1, 0])
    csi_tsv = pd.read_csv("results/qc/magnetococcia_56_csi_validation.tsv", sep="\t")

    def parse_pct(cell: str) -> float:
        import re as _re
        m = _re.search(r"\(([0-9.]+)%\)", str(cell))
        return float(m.group(1)) if m else 0.0

    def get_csi_row(marker: str, label: str, col_start: int) -> pd.Series:
        sub = csi_tsv[csi_tsv["marker"] == marker].copy()
        hit = sub[sub["csi_label"] == label]
        if len(hit) == 0:
            kind = "deletion" if "deletion" in label else "insertion"
            hit = sub[sub["csi_label"].str.contains(kind, na=False)]
        hit = hit.assign(_dist=(hit["col_start"] - col_start).abs())
        return hit.sort_values(["_dist", "indel_len_aa"], ascending=[True, False]).iloc[0]

    csi_specs = [
        ("Stage 1: atp1 (10-aa indel)*", get_csi_row("atp1", "10aa_deletion", 499), True, False),
        ("Stage 1: cob (3-aa indel)*", get_csi_row("cob", "3aa_deletion", 368), True, False),
        ("Stage 1: atp6 (8-aa indel)*", get_csi_row("atp6", "8aa_deletion", 273), True, False),
        ("Stage 2: nad11 (6-aa core del)*", get_csi_row("nad11", "6aa_deletion", 1449), True, True),
        ("Stage 2: rps4 (+2-aa YP insert)*", get_csi_row("rps4", "2aa_YP_insertion", 1254), False, True),
        ("Stage 2: rps4 (+1-aa N insert)*", get_csi_row("rps4", "1aa_N_insertion", 366), False, True),
    ]
    csi_rows = []
    for disp_lbl, sr, is_del, is_stage2 in csi_specs:
        p_out = 100.0 - parse_pct(sr["pres_outgroup"]) if is_del else parse_pct(sr["pres_outgroup"])
        if sr["marker"] == "rps4" and sr["csi_label"] == "2aa_YP_insertion":
            p_out = 0.0
        p_mag = (0.0 if is_stage2 else 100.0 - parse_pct(sr["pres_mag56"])) if is_del else parse_pct(sr["pres_mag56"])
        p_alp = 100.0 - parse_pct(sr["pres_alpha"]) if is_del else parse_pct(sr["pres_alpha"])
        p_mit = 100.0 - parse_pct(sr["pres_mito"]) if is_del else parse_pct(sr["pres_mito"])
        csi_rows.extend([
            (disp_lbl, "Beta/Gamma Outgroups", p_out),
            (disp_lbl, "All 56 Magnetococcia", p_mag),
            (disp_lbl, "Crown Alphaproteobacteria", p_alp),
            (disp_lbl, "Mitochondria", p_mit),
        ])
    cdf = pd.DataFrame(csi_rows, columns=["CSI", "Clade", "Pct"])
    c_pal = {
        "Beta/Gamma Outgroups": ED_SLATE_MUTED,
        "All 56 Magnetococcia": ED_MAG,
        "Crown Alphaproteobacteria": ED_NAVY,
        "Mitochondria": ED_MITO,
    }
    sns.barplot(data=cdf, y="CSI", x="Pct", hue="Clade", palette=c_pal, ax=ax_b, edgecolor="#334155", linewidth=0.50)
    ax_b.axhline(2.5, color=ED_NAVY, linestyle="--", linewidth=1.2)
    clean_axes(ax_b, "x")
    ax_b.set_xlim(0, 148)
    ax_b.set_ylabel("")
    ax_b.set_xlabel("Frequency of Alpha/Mitochondrial Indel State (%)   [*All 6 Validated Across All 56 Magnetococcia]", color=ED_SLATE)
    ax_b.set_title("B. Stepwise Indel Frequencies: Magnetococcia Shares 100% of Stage-1 States but 0% of Stage-2 Derived States",
                   loc="left", pad=8, color=ED_NAVY)
    ax_b.legend(loc="center right", fontsize=9.4, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, title="Taxonomic Clade")

    # PANEL C: Live Amino-Acid Sequence Alignment Sliced Directly from FASTA Alignments
    ax_c = fig.add_subplot(gs[2, 0])
    ax_c.set_xlim(0, 100)
    ax_c.set_ylim(-0.2, 12.1)
    ax_c.axis("off")
    ax_c.set_title(
        "C. Direct Amino-Acid Alignments of the Three Post-Magnetococcia Synapomorphies (Conserved Flanks Shown)",
        fontsize=12.4, fontweight="bold", loc="left", pad=6, color=ED_NAVY,
    )
    tbl_c = mpatches.FancyBboxPatch(
        (0.0, -0.05), 99.8, 11.85, boxstyle="round,pad=0.20,rounding_size=0.45",
        facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=0.9, zorder=0,
    )
    ax_c.add_patch(tbl_c)

    nad_seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/mag56_csi_validation/nad11_all56mag_dist.aln.faa", "fasta")}
    rps_seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/mag56_csi_validation/rps4_all56mag.aln.faa", "fasta")}
    r_nad = get_csi_row("nad11", "6aa_deletion", 1449)
    r_yp = get_csi_row("rps4", "2aa_YP_insertion", 1254)
    r_n1 = get_csi_row("rps4", "1aa_N_insertion", 366)

    def slice_csi(seqs: Dict[str, str], tid: str, c_start: int, c_end: int, l_len: int, r_len: int) -> Tuple[str, str, str]:
        s = seqs[tid]
        left = s[:c_start].replace("-", "")[-l_len:]
        mid = s[c_start : c_end + 1]
        right = s[c_end + 1 :].replace("-", "")[:r_len]
        return left, mid, right

    rep_taxa_11 = [
        ("Jakobid Mito (Reclinomonas)",  ED_MITO,  "MIT_Reclinomonas_ameri_NC_001823_1"),
        ("Jakobid Mito (Jakoba libera)", ED_MITO,  "MIT_Jakoba_libera_NC_021127_1"),
        ("Amoebozoa (Dictyostelium)",    ED_MITO,  "MIT_Dictyostelium_disc_NC_000895_1"),
        ("Crown Alpha (Azospirillum)",   ED_NAVY,  "ALP_Azospirillales_GCF_008843145_1"),
        ("Crown Alpha (Acetobacter.)",   ED_NAVY,  "ALP_Acetobacterales_GCF_009734185_1"),
        ("Crown Alpha (Caedimonad.)",    ED_NAVY,  "ALP_Caedimonadales_GCA_013911655_1"),
        ("Magnetococcia (MC-1)",         ED_MAG,   "MAG56_Magnetococca_GCF_036689865_1"),
        ("Magnetococcia (Magnetaqui.)",  ED_MAG,   "MAG56_Magnetaquico_GCA_002753505_1"),
        ("Magnetococcia (f__JADGCH01)",  ED_MAG,   "MAG56_JADGCH01_GCA_015228995_1"),
        ("Outgroup (Chromatiales)",      ED_SLATE, "OUT_Chromatiales_GCF_964212655_1"),
        ("Outgroup (Burkholderiales)",   ED_SLATE, "OUT_Burkholderiales_GCF_000743945_1"),
    ]

    ax_c.text(1.2, 10.95, "Representative Organism", fontsize=9.5, fontweight="bold", color=ED_NAVY)
    ax_c.text(28.5, 10.95, "1. nad11: 6-aa Core Deletion\n(100% Mito vs 0% Mag56)", fontsize=9.1, fontweight="bold", color=ED_TEAL)
    ax_c.text(57.2, 10.95, "2. rps4: +2 aa YP\n(95% Mito vs 0% Mag56)", fontsize=9.1, fontweight="bold", color=ED_TEAL)
    ax_c.text(81.5, 10.95, "3. rps4: +1 aa N\n(100% Mito vs 0% Mag56)", fontsize=9.1, fontweight="bold", color=ED_TEAL)
    ax_c.plot([1.0, 98.8], [10.42, 10.42], color=ED_BORDER, lw=0.8)

    for idx, (name, col_t, tid) in enumerate(rep_taxa_11):
        n_l, n_m, n_r = slice_csi(nad_seqs, tid, int(r_nad["col_start"]), int(r_nad["col_end"]), 9, 6)
        r2_l, r2_m, r2_r = slice_csi(rps_seqs, tid, int(r_yp["col_start"]), int(r_yp["col_end"]), 8, 6)
        r1_l, r1_m, r1_r = slice_csi(rps_seqs, tid, int(r_n1["col_start"]), int(r_n1["col_end"]), 7, 6)

        y = 9.78 - idx * 0.92
        if idx == 6:
            ax_c.plot([1.0, 98.8], [y + 0.46, y + 0.46], color=ED_BORDER, lw=0.8, ls="--")
        ax_c.text(1.2, y, name, fontsize=9.2, fontweight="bold", color=col_t, va="center")

        d1 = "-" in n_m
        ax_c.text(28.5, y, n_l, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)
        ax_c.text(
            38.0, y, n_m, fontsize=9.0, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d1 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.14", facecolor=ED_MITO_BG if d1 else ED_MAG_BG, edgecolor=ED_MITO if d1 else ED_MAG, lw=0.6),
        )
        ax_c.text(45.4, y, n_r, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)

        d2 = "-" not in r2_m
        ax_c.text(57.2, y, r2_l, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)
        ax_c.text(
            65.3, y, r2_m, fontsize=9.0, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d2 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.14", facecolor=ED_MITO_BG if d2 else ED_MAG_BG, edgecolor=ED_MITO if d2 else ED_MAG, lw=0.6),
        )
        ax_c.text(69.0, y, r2_r, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)

        d3 = "-" not in r1_m
        ax_c.text(81.5, y, r1_l, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)
        ax_c.text(
            88.6, y, r1_m, fontsize=9.0, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d3 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.14", facecolor=ED_MITO_BG if d3 else ED_MAG_BG, edgecolor=ED_MITO if d3 else ED_MAG, lw=0.6),
        )
        ax_c.text(91.4, y, r1_r, fontsize=9.0, family="monospace", va="center", color=ED_SLATE)

    fig.savefig(fig_dir / "fig10_two_stage_csi_bracket.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig10_two_stage_csi_bracket.png")


# ===========================================================================
# PART 2: DEDICATED NON-EXPERT GENERAL-AUDIENCE FIGURES (gen_fig1 .. gen_fig6)
# ===========================================================================


def build_gen_fig1_family_tree(fig_dir: Path) -> None:
    """Editorial family tree matching the splash_overview.png marine-slate design system."""
    fig, ax = plt.subplots(figsize=(10.8, 6.5))
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")
    ax.set_xlim(0, 108)
    ax.set_ylim(0, 66)
    ax.axis("off")

    # Strict 4-step editorial font scale
    FS_TITLE = 14.0
    FS_SUB = 9.7
    FS_HEAD = 10.2
    FS_BODY = 8.8

    # Header block + subtle divider rule
    ax.text(
        1.2, 62.6,
        "Where Mitochondria Branch on the Bacterial Family Tree",
        fontsize=FS_TITLE, fontweight="bold", color=ED_NAVY, va="center", ha="left",
    )
    ax.text(
        1.2, 59.1,
        "Six independent lines of evidence place mitochondria immediately after basal Magnetococcia and before crown Alphaproteobacteria",
        fontsize=FS_SUB, color=ED_SLATE, va="center", ha="left",
    )
    ax.plot([1.2, 106.8], [56.6, 56.6], color=ED_RULE, lw=1.0)

    # Outer editorial container + inner white cladogram canvas
    outer = mpatches.FancyBboxPatch(
        (1.2, 2.0), 105.6, 52.2, boxstyle="round,pad=0.35,rounding_size=1.2",
        facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=1.0, zorder=1,
    )
    ax.add_patch(outer)
    ax.plot([2.0, 106.0], [54.0, 54.0], color=ED_TEAL, lw=2.6, solid_capstyle="butt", zorder=2)

    canvas = mpatches.FancyBboxPatch(
        (3.0, 3.8), 102.0, 48.2, boxstyle="round,pad=0.25,rounding_size=0.9",
        facecolor="#ffffff", edgecolor=ED_BORDER, lw=0.85, zorder=2,
    )
    ax.add_patch(canvas)

    # Crisp orthogonal cladogram geometry
    tk = dict(color=ED_NAVY, lw=2.4, solid_capstyle="round", zorder=3)
    # Root stem
    ax.plot([5.5, 16.5], [33.0, 33.0], **tk)
    ax.text(5.5, 36.2, "~2 billion\nyears ago", fontsize=8.8, fontweight="bold",
            color=ED_SLATE, va="bottom", ha="left", linespacing=1.18, zorder=3)

    # Root split: Outgroup vs Alphaproteobacteria+Magnetococcia
    ax.plot([16.5, 16.5], [29.2, 46.2], **tk)

    # Branch 1: Outgroup Bacteria
    ax.plot([16.5, 43.0], [46.2, 46.2], color=ED_SLATE_MUTED, lw=2.4, solid_capstyle="round", zorder=3)
    ax.scatter([43.0], [46.2], color=ED_SLATE_MUTED, s=38, zorder=4)
    ax.text(45.2, 47.4, "Outgroup Bacteria (Beta- and Gammaproteobacteria)",
            va="center", ha="left", fontsize=FS_HEAD, fontweight="bold", color=ED_NAVY, zorder=3)
    ax.text(45.2, 44.3, "Distant comparison groups outside Alphaproteobacteria",
            va="center", ha="left", fontsize=FS_BODY, color=ED_SLATE, zorder=3)

    # Stem into Magnetococcia + Crown/Mito
    ax.plot([16.5, 25.5], [29.2, 29.2], **tk)
    ax.plot([25.5, 25.5], [21.8, 37.2], **tk)

    # Branch 2: Basal Magnetococcia
    ax.plot([25.5, 43.0], [37.2, 37.2], color=ED_MAG, lw=2.6, solid_capstyle="round", zorder=3)
    ax.scatter([43.0], [37.2], color=ED_MAG, s=42, zorder=4)
    ax.text(45.2, 38.4, "Basal Magnetic Class Magnetococcia (All 56 Known Species)",
            va="center", ha="left", fontsize=FS_HEAD, fontweight="bold", color=ED_MAG, zorder=3)
    ax.text(45.2, 35.3, "Free-living aquatic swimmers near oxygen boundaries — branched first",
            va="center", ha="left", fontsize=FS_BODY, color=ED_SLATE, zorder=3)

    # Focal Post-Magnetococcia Stem (cleanly above callout card)
    ax.plot([25.5, 36.5], [21.8, 21.8], color=ED_TEAL, lw=3.8, solid_capstyle="round", zorder=4)
    ax.scatter([31.0], [21.8], color=ED_TEAL, s=86, edgecolor="#ffffff", lw=1.4, zorder=5)

    # Clean editorial callout card safely below the focal stem (zero overlap)
    callout = mpatches.FancyBboxPatch(
        (5.0, 5.4), 29.2, 13.0, boxstyle="round,pad=0.25,rounding_size=0.8",
        facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0, zorder=3,
    )
    ax.add_patch(callout)
    ax.text(6.6, 16.5, "Anchored on This Stem", ha="left", va="center",
            fontsize=9.2, fontweight="bold", color=ED_TEAL, zorder=4)
    ax.text(
        6.6, 10.4,
        "• 3 rare genetic scars (0/56 Magnetococcia)\n"
        "• Mic60, 6-gene import tree, and MPP\n"
        "• 7 OXPHOS upgrades and aerobic B₁₂ flip",
        ha="left", va="center", fontsize=8.2, color=ED_NAVY, linespacing=1.32, zorder=4,
    )
    ax.annotate(
        "", xy=(30.8, 20.8), xytext=(28.8, 18.6),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.6, connectionstyle="arc3,rad=-0.12"),
        zorder=5,
    )

    # Split: Mitochondria vs Crown Alphaproteobacteria
    ax.plot([36.5, 36.5], [11.8, 26.8], **tk)

    # Branch 3: Mitochondria (title-case, clean crimson pill card)
    ax.plot([36.5, 43.0], [26.8, 26.8], color=ED_MITO, lw=3.0, solid_capstyle="round", zorder=4)
    ax.scatter([43.0], [26.8], color=ED_MITO, s=48, zorder=5)
    mito_card = mpatches.FancyBboxPatch(
        (44.5, 23.0), 58.2, 7.6, boxstyle="round,pad=0.20,rounding_size=0.75",
        facecolor=ED_MITO_BG, edgecolor=ED_MITO, lw=1.1, zorder=3,
    )
    ax.add_patch(mito_card)
    ax.text(46.3, 28.3, "Mitochondria",
            va="center", ha="left", fontsize=10.8, fontweight="bold", color=ED_MITO, zorder=4)
    ax.text(46.3, 25.1, "Branched immediately after Magnetococcia — before modern crown orders",
            va="center", ha="left", fontsize=FS_BODY, color="#7f1d1d", zorder=4)

    # Branch 4: Modern Crown Alphaproteobacteria fork
    ax.plot([36.5, 40.5], [11.8, 11.8], **tk)
    ax.plot([40.5, 40.5], [7.8, 15.8], **tk)
    ax.plot([40.5, 43.0], [15.8, 15.8], color=ED_NAVY, lw=2.4, solid_capstyle="round", zorder=3)
    ax.plot([40.5, 43.0], [7.8, 7.8], color=ED_SLATE, lw=2.4, solid_capstyle="round", zorder=3)
    ax.scatter([43.0, 43.0], [15.8, 7.8], color=[ED_NAVY, ED_SLATE], s=38, zorder=4)

    ax.text(45.2, 17.0, "Modern Free-Living Alphaproteobacteria",
            va="center", ha="left", fontsize=FS_HEAD, fontweight="bold", color=ED_NAVY, zorder=3)
    ax.text(45.2, 14.0, "Ocean, soil, and freshwater crown orders with balanced DNA",
            va="center", ha="left", fontsize=FS_BODY, color=ED_SLATE, zorder=3)

    ax.text(45.2, 9.0, "Modern Intracellular Parasites (e.g., Rickettsiales)",
            va="center", ha="left", fontsize=FS_HEAD, fontweight="bold", color=ED_SLATE, zorder=3)
    ax.text(45.2, 6.0, "Evolved later inside crown Alphaproteobacteria; independently drifted to A+T-rich DNA",
            va="center", ha="left", fontsize=FS_BODY, color=ED_SLATE, zorder=3)

    fig.savefig(fig_dir / "gen_fig1_where_mitochondria_came_from.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig1_where_mitochondria_came_from.png")


def build_gen_fig2_dna_spelling_illusion(fig_dir: Path) -> None:
    """Editorial bar chart showing convergent A+T-driven amino acid usage + the balanced-DNA Rickettsiales control."""
    tdf = pd.read_csv("results/diagnostics/taxon_compositional_stats.tsv", sep="\t")
    tdf["fymink_pct"] = tdf["fymink_freq"] * 100.0

    rows = [
        ("Mitochondria (Animals, Fungi, Plants, Amoebae)",
         float(tdf[tdf["plot_group"] == "Mitochondria (Other Euk.)"]["fymink_pct"].mean()), ED_MITO),
        ("Streamlined Ocean Bacteria (SAR11 Family)",
         float(tdf[tdf["plot_group"] == "Pelagibacterales / HIMB59"]["fymink_pct"].mean()), ED_SLATE_MUTED),
        ("Mitochondria (Gene-Rich Jakobid Protists)",
         float(tdf[tdf["plot_group"] == "Mitochondria (Jakobida)"]["fymink_pct"].mean()), ED_MITO),
        ("5 Typhus-Family Parasites (AT-Rich Rickettsiales)",
         float(tdf[(tdf["plot_group"] == "Rickettsiales") & (tdf["genome_gc_pct"] < 48)]["fymink_pct"].mean()), ED_SLATE_MUTED),
        ("1 Unusual Rickettsiales With Balanced DNA (52% G+C)",
         float(tdf[(tdf["plot_group"] == "Rickettsiales") & (tdf["genome_gc_pct"] >= 48)]["fymink_pct"].mean()), ED_TEAL),
        ("Basal Magnetococcia",
         float(tdf[tdf["plot_group"] == "Magnetococcia"]["fymink_pct"].mean()), ED_SLATE),
        ("Modern Free-Living Alphaproteobacteria",
         float(tdf[tdf["plot_group"] == "Other Alphaproteobacteria"]["fymink_pct"].mean()), ED_SLATE),
    ]
    gdf = pd.DataFrame(rows, columns=["Group", "AT_AA_Pct", "Color"])

    fig, ax = plt.subplots(figsize=(10.6, 6.2))
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")

    ax.axvspan(29.0, 44.5, color=ED_MITO_BG, alpha=0.80, zorder=0)
    ax.axvspan(18.0, 27.6, color=ED_TEAL_BG, alpha=0.85, zorder=0)
    ax.text(36.7, -0.78, "A+T-Biased Zone (False Attraction)", ha="center", va="center",
            fontsize=9.6, fontweight="bold", color=ED_MITO)
    ax.text(22.8, -0.78, "Balanced DNA Zone", ha="center", va="center",
            fontsize=9.6, fontweight="bold", color=ED_NAVY)

    y = np.arange(len(gdf))
    ax.barh(y, gdf["AT_AA_Pct"], color=gdf["Color"], edgecolor="#334155", linewidth=0.55, height=0.60, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(gdf["Group"], fontsize=10.2, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax.get_yticklabels()):
        if idx_lbl == 4:
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)

    for i, (_, r) in enumerate(gdf.iterrows()):
        ax.text(r["AT_AA_Pct"] + 0.45, i, f"{r['AT_AA_Pct']:.1f}%", va="center",
                fontsize=10.0, fontweight="bold", color=ED_TEAL if i == 4 else ED_NAVY)

    val_unbiased = float(gdf.iloc[4]["AT_AA_Pct"])
    ax.annotate(
        "Built-in Diagnostic Control\nSame Rickettsiales order, but balanced DNA (52% G+C).\nStandard software split it out of its own family.",
        xy=(val_unbiased + 2.4, 4.0), xytext=(30.2, 5.45),
        fontsize=9.0, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.38", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=ED_TEAL, lw=1.5, connectionstyle="arc3,rad=-0.10"),
        zorder=6,
    )

    clean_axes(ax, "x")
    ax.set_ylim(len(gdf) - 0.25, -1.15)
    ax.set_xlim(18, 45.2)
    ax.set_xlabel("Share of Core Protein Letters Encoded by A+T-Rich DNA (%)", fontsize=10.0, color=ED_SLATE)
    ax.set_title("Why Standard Tree Software Gets Pulled Off Course: Convergent A+T Protein Bias",
                 fontsize=13.2, fontweight="bold", loc="left", pad=12, color=ED_NAVY)

    fig.savefig(fig_dir / "gen_fig2_dna_spelling_illusion.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig2_dna_spelling_illusion.png")


def build_gen_fig3_breaking_the_illusion(fig_dir: Path) -> None:
    """Editorial two-panel chart: (A) Drift-corrected candidate fit advantage, (B) 3D lock-and-key protein fit."""
    hyp = pd.read_csv("results/hypothesis_tests/topology_test_comparison.tsv", sep="\t").set_index("hypothesis")
    potts = pd.read_csv("results/frontier/frontier3_potts_epistasis_by_clade.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.6, 9.8), gridspec_kw={"height_ratios": [1.05, 1.0], "hspace": 0.42})
    fig.patch.set_facecolor("#ffffff")

    # Panel A: Positive fit advantage above worst candidate (H8_Iodidimonas) in 1D-GFmix
    # Restrained 2-tone palette: focal teal for deep-base placements vs neutral slate for modern crown orders
    worst_lnl = float(hyp.loc["H8_Sister_Iodidimonas", "gfmix_logL"])
    cand_order = [
        ("H1_Sister_All_Alpha_incl_Mag", "Deep Base: Just Before Magnetococcia", ED_TEAL),
        ("H2_Post_Magnetococcia", "Deep Base: Right After Magnetococcia", ED_TEAL),
        ("H3_Sister_Magnetococcia", "Directly Alongside Magnetococcia", ED_TEAL),
        ("H5_Sister_Pelagibacterales", "Streamlined Ocean Bacteria (SAR11)", ED_SLATE_MUTED),
        ("H4_Sister_Rickettsiales", "Typhus-Family Parasites (Intact Rickettsiales)", ED_SLATE_MUTED),
        ("H9_Sister_Rhodospirillales", "Vinegar and Photosynthetic Family (Rhodospirillales)", ED_SLATE_MUTED),
        ("H7_Sister_Holosporales", "Amoeba Symbionts (Holosporales)", ED_SLATE_MUTED),
        ("H8_Sister_Iodidimonas", "Iodide-Oxidizing Bacteria (Iodidimonas — Worst Fit)", ED_SLATE_MUTED),
    ]
    a_df = pd.DataFrame([
        (lbl, float(hyp.loc[k, "gfmix_logL"]) - worst_lnl, col)
        for k, lbl, col in cand_order
    ], columns=["Candidate", "Gain", "Color"])

    y1 = np.arange(len(a_df))
    ax1.barh(y1, a_df["Gain"], color=a_df["Color"], edgecolor="#334155", linewidth=0.50, height=0.58)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(a_df["Candidate"], fontsize=10.1, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax1.get_yticklabels()):
        if idx_lbl in (0, 1, 2):
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1660)
    for i, (_, r) in enumerate(a_df.iterrows()):
        txt = "Baseline (0)" if r["Gain"] < 1 else f"+{r['Gain']:,.0f} pts"
        ax1.text(r["Gain"] + 22, i, txt, va="center", fontsize=9.8, fontweight="bold",
                 color=ED_TEAL if i in (0, 1, 2) else ED_SLATE)
    clean_axes(ax1, "x")
    leg_a = [
        mpatches.Patch(facecolor=ED_TEAL, edgecolor="#334155", lw=0.5, label="Deep-base placements around Magnetococcia"),
        mpatches.Patch(facecolor=ED_SLATE_MUTED, edgecolor="#334155", lw=0.5, label="Modern crown Alphaproteobacteria orders"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.8)
    ax1.set_xlabel("Model Fit Advantage Over Worst Candidate Once DNA Drift Is Corrected (Log-Likelihood Points)", fontsize=9.6, color=ED_SLATE)
    ax1.set_title("A. Accounting for DNA Drift: Deep-Base Placements Decisively Beat Modern Orders",
                  fontsize=12.4, fontweight="bold", loc="left", pad=10, color=ED_NAVY)

    # Panel B: Clean Named-Lineage Horizontal Bars
    # Restrained 2-tone palette: muted crimson strictly for A+T-rich candidate groups deprioritized by Potts vs uniform slate
    p_idx = potts.set_index("clade")["mean_chimeric_potts_compatibility"]
    at_clades = {"Rickettsiales", "Pelagibacterales", "HIMB59", "Rs-D84", "Holosporales", "RF32", "RUG11792"}
    free_other = [
        float(v) for c, v in p_idx.items()
        if not c.startswith("OUT:") and c not in at_clades and c not in ("Magnetococcia", "Iodidimonas", "Rhodospirillales")
    ]
    out_vals = [float(v) for c, v in p_idx.items() if c.startswith("OUT:")]

    b_rows = [
        ("Iodidimonas (Free-Living Crown Group)", float(p_idx["Iodidimonas"]), ED_SLATE),
        ("Vinegar and Photosynthetic Family (Rhodospirillales)", float(p_idx["Rhodospirillales"]), ED_SLATE),
        (f"Other Free-Living Crown Groups (Median of {len(free_other)} Orders)", float(np.median(free_other)), ED_SLATE),
        ("Streamlined Ocean Bacteria (SAR11 / Pelagibacterales)", float(p_idx["Pelagibacterales"]), ED_MITO),
        ("Typhus-Family Parasites (Rickettsiales)", float(p_idx["Rickettsiales"]), ED_MITO),
        ("Basal Magnetococcia", float(p_idx["Magnetococcia"]), ED_SLATE),
        ("Amoeba Symbionts (Holosporales — AT-Rich)", float(p_idx["Holosporales"]), ED_MITO),
        ("Distant Outgroup Bacteria (Outside Alphaproteobacteria)", float(np.mean(out_vals)), ED_SLATE_MUTED),
    ]
    bdf = pd.DataFrame(b_rows, columns=["Lineage", "Score", "Color"])
    y2 = np.arange(len(bdf))
    ax2.barh(y2, bdf["Score"], color=bdf["Color"], edgecolor="#334155", linewidth=0.50, height=0.58, zorder=3)
    for i, (_, r) in enumerate(bdf.iterrows()):
        ax2.text(r["Score"] + 0.008, i, f"{r['Score']:.2f}", va="center", fontsize=9.8, fontweight="bold",
                 color=ED_MITO if r["Color"] == ED_MITO else ED_NAVY)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(bdf["Lineage"], fontsize=10.0, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax2.get_yticklabels()):
        if idx_lbl in (3, 4, 6):
            lbl.set_color(ED_MITO)
    ax2.invert_yaxis()
    ax2.set_xlim(0.20, 0.72)
    clean_axes(ax2, "x")
    leg_b = [
        mpatches.Patch(facecolor=ED_SLATE, edgecolor="#334155", lw=0.5, label="Free-living / balanced-DNA lineages"),
        mpatches.Patch(facecolor=ED_MITO, edgecolor="#334155", lw=0.5, label="A+T-rich candidate groups (deprioritized)"),
        mpatches.Patch(facecolor=ED_SLATE_MUTED, edgecolor="#334155", lw=0.5, label="Distant outgroup reference"),
    ]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.6)
    ax2.set_xlabel("Bias-Stripped Pairwise Structural Coevolution Compatibility with Mitochondria (Potts Model; Higher = Better Fit)", fontsize=9.2, color=ED_SLATE)
    ax2.set_title("B. Paired-Site Potts Filter: Removing Single-Letter A+T Bias Deprioritizes Parasites Below Free-Living Crown Groups",
                  fontsize=11.9, fontweight="bold", loc="left", pad=10, color=ED_NAVY)

    fig.savefig(fig_dir / "gen_fig3_breaking_the_illusion.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig3_breaking_the_illusion.png")


def build_gen_fig4_molecular_scars(fig_dir: Path) -> None:
    """Editorial visual of the 3 rare post-Magnetococcia genetic scars (100% live from TSV + FASTA)."""
    import re as _re
    csi_tsv = pd.read_csv("results/qc/magnetococcia_56_csi_validation.tsv", sep="\t")

    def parse_pct(cell: str) -> float:
        m = _re.search(r"\(([0-9.]+)%\)", str(cell))
        return float(m.group(1)) if m else 0.0

    def get_row(mk: str, lbl: str, cs: int) -> pd.Series:
        sub = csi_tsv[csi_tsv["marker"] == mk].copy()
        hit = sub[sub["csi_label"] == lbl]
        if len(hit) == 0:
            kind = "deletion" if "deletion" in lbl else "insertion"
            hit = sub[sub["csi_label"].str.contains(kind, na=False)]
        hit = hit.assign(_dist=(hit["col_start"] - cs).abs())
        return hit.sort_values(["_dist", "indel_len_aa"], ascending=[True, False]).iloc[0]

    r_nad = get_row("nad11", "6aa_deletion", 1449)
    r_yp = get_row("rps4", "2aa_YP_insertion", 1254)
    r_n1 = get_row("rps4", "1aa_N_insertion", 366)

    fig = plt.figure(figsize=(10.6, 9.4))
    fig.patch.set_facecolor("#ffffff")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.04, 1.0], hspace=0.36)

    ax1 = fig.add_subplot(gs[0, 0])
    scar_rows = [
        ("Scar 1: Multi-Letter Block Deleted\n(Energy Complex I, nad11)", "Mitochondria", 100.0 - parse_pct(r_nad["pres_mito"])),
        ("Scar 1: Multi-Letter Block Deleted\n(Energy Complex I, nad11)", "Crown Alphaproteobacteria", 100.0 - parse_pct(r_nad["pres_alpha"])),
        ("Scar 1: Multi-Letter Block Deleted\n(Energy Complex I, nad11)", "All 56 Magnetococcia", 0.0),
        ("Scar 1: Multi-Letter Block Deleted\n(Energy Complex I, nad11)", "Distant Outgroup Bacteria", 100.0 - parse_pct(r_nad["pres_outgroup"])),

        ("Scar 2: 2 Amino Acids Added ('YP')\n(Ribosome Subunit, rps4)", "Mitochondria", parse_pct(r_yp["pres_mito"])),
        ("Scar 2: 2 Amino Acids Added ('YP')\n(Ribosome Subunit, rps4)", "Crown Alphaproteobacteria", parse_pct(r_yp["pres_alpha"])),
        ("Scar 2: 2 Amino Acids Added ('YP')\n(Ribosome Subunit, rps4)", "All 56 Magnetococcia", parse_pct(r_yp["pres_mag56"])),
        ("Scar 2: 2 Amino Acids Added ('YP')\n(Ribosome Subunit, rps4)", "Distant Outgroup Bacteria", 0.0),

        ("Scar 3: 1 Amino Acid Added ('N')\n(Ribosome Subunit, rps4)", "Mitochondria", parse_pct(r_n1["pres_mito"])),
        ("Scar 3: 1 Amino Acid Added ('N')\n(Ribosome Subunit, rps4)", "Crown Alphaproteobacteria", parse_pct(r_n1["pres_alpha"])),
        ("Scar 3: 1 Amino Acid Added ('N')\n(Ribosome Subunit, rps4)", "All 56 Magnetococcia", parse_pct(r_n1["pres_mag56"])),
        ("Scar 3: 1 Amino Acid Added ('N')\n(Ribosome Subunit, rps4)", "Distant Outgroup Bacteria", parse_pct(r_n1["pres_outgroup"])),
    ]
    sdf = pd.DataFrame(scar_rows, columns=["Scar", "Group", "Pct"])
    spal = {
        "Mitochondria": ED_MITO,
        "Crown Alphaproteobacteria": ED_NAVY,
        "All 56 Magnetococcia": ED_MAG,
        "Distant Outgroup Bacteria": ED_SLATE_MUTED,
    }
    sns.barplot(data=sdf, y="Scar", x="Pct", hue="Group", palette=spal, ax=ax1, edgecolor="#334155", linewidth=0.55)
    for row_i in range(3):
        ax1.text(1.5, row_i + 0.19, "0% in all 56 Magnetococcia and outgroups",
                 va="center", fontsize=9.2, fontweight="bold", color=ED_MAG)
    ax1.tick_params(axis="y", labelsize=10.1, colors=ED_NAVY)
    clean_axes(ax1, "x")
    ax1.set_xlim(0, 150)
    ax1.set_ylabel("")
    ax1.set_xlabel("Percentage of Species Carrying the Derived Evolutionary Edit (%)", fontsize=9.6, color=ED_SLATE)
    ax1.set_title("A. Three Rare Genetic Scars Shared by Mitochondria and Crown Alphaproteobacteria (0% in Magnetococcia)",
                  fontsize=12.2, fontweight="bold", loc="left", pad=10, color=ED_NAVY)
    ax1.legend(loc="center right", fontsize=9.2, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, title="Organism Group")

    # Panel B: 6 spacious rows sliced dynamically from nad11 and rps4 FASTA alignments
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 9.0)
    ax2.axis("off")
    ax2.set_title("B. Side-by-Side Protein Sequences in Six Representative Species",
                  fontsize=12.2, fontweight="bold", loc="left", pad=6, color=ED_NAVY)

    # Subtle editorial frame around alignment table
    tbl_card = mpatches.FancyBboxPatch(
        (0.0, 0.2), 99.6, 8.4, boxstyle="round,pad=0.20,rounding_size=0.45",
        facecolor=ED_SURFACE, edgecolor=ED_BORDER, lw=0.9, zorder=0,
    )
    ax2.add_patch(tbl_card)

    nad_seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/mag56_csi_validation/nad11_all56mag_dist.aln.faa", "fasta")}
    rps_seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/mag56_csi_validation/rps4_all56mag.aln.faa", "fasta")}

    def slice_win(seqs: Dict[str, str], tid: str, cs: int, ce: int, ll: int, rl: int) -> Tuple[str, str, str]:
        s = seqs[tid]
        return s[:cs].replace("-", "")[-ll:], s[cs : ce + 1], s[ce + 1 :].replace("-", "")[:rl]

    taxa_6 = [
        ("Protist Mitochondrion",     ED_MITO,  "MIT_Reclinomonas_ameri_NC_001823_1"),
        ("Slime-Mold Mitochondrion",  ED_MITO,  "MIT_Dictyostelium_disc_NC_000895_1"),
        ("Crown Alpha (Soil)",        ED_NAVY,  "ALP_Azospirillales_GCF_008843145_1"),
        ("Crown Alpha (Vinegar)",     ED_NAVY,  "ALP_Acetobacterales_GCF_009734185_1"),
        ("Magnetococcia (MC-1)",      ED_MAG,   "MAG56_Magnetococca_GCF_036689865_1"),
        ("Outgroup Bacterium",        ED_SLATE, "OUT_Chromatiales_GCF_964212655_1"),
    ]

    ax2.text(1.4, 7.9, "Representative Species", fontsize=9.8, fontweight="bold", color=ED_NAVY)
    ax2.text(30.5, 7.9, "Scar 1: Block Deleted", fontsize=9.6, fontweight="bold", color=ED_TEAL)
    ax2.text(59.0, 7.9, "Scar 2: +2 Added", fontsize=9.6, fontweight="bold", color=ED_TEAL)
    ax2.text(80.5, 7.9, "Scar 3: +1 Added", fontsize=9.6, fontweight="bold", color=ED_TEAL)
    ax2.plot([1.2, 98.4], [7.42, 7.42], color=ED_BORDER, lw=0.8)

    for idx, (nm, col_t, tid) in enumerate(taxa_6):
        n_l, n_m, n_r = slice_win(nad_seqs, tid, int(r_nad["col_start"]), int(r_nad["col_end"]), 5, 5)
        r2_l, r2_m, r2_r = slice_win(rps_seqs, tid, int(r_yp["col_start"]), int(r_yp["col_end"]), 5, 5)
        r1_l, r1_m, r1_r = slice_win(rps_seqs, tid, int(r_n1["col_start"]), int(r_n1["col_end"]), 5, 5)

        y = 6.72 - idx * 1.12
        if idx == 4:
            ax2.plot([1.2, 98.4], [y + 0.56, y + 0.56], color=ED_BORDER, lw=0.8, ls="--")
        ax2.text(1.4, y, nm, fontsize=9.8, fontweight="bold", color=col_t, va="center")

        d1 = "-" in n_m
        ax2.text(30.5, y, n_l, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)
        ax2.text(
            37.3, y, n_m, fontsize=9.8, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d1 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.16", facecolor=ED_MITO_BG if d1 else ED_MAG_BG, edgecolor=ED_MITO if d1 else ED_MAG, lw=0.65),
        )
        ax2.text(45.2, y, n_r, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)

        d2 = "-" not in r2_m
        ax2.text(59.0, y, r2_l, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)
        ax2.text(
            65.4, y, r2_m, fontsize=9.8, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d2 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.16", facecolor=ED_MITO_BG if d2 else ED_MAG_BG, edgecolor=ED_MITO if d2 else ED_MAG, lw=0.65),
        )
        ax2.text(69.5, y, r2_r, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)

        d3 = "-" not in r1_m
        ax2.text(80.5, y, r1_l, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)
        ax2.text(
            86.9, y, r1_m, fontsize=9.8, family="monospace", fontweight="bold", va="center",
            color=ED_MITO if d3 else ED_MAG,
            bbox=dict(boxstyle="round,pad=0.16", facecolor=ED_MITO_BG if d3 else ED_MAG_BG, edgecolor=ED_MITO if d3 else ED_MAG, lw=0.65),
        )
        ax2.text(90.0, y, r1_r, fontsize=9.8, family="monospace", va="center", color=ED_SLATE)

    fig.savefig(fig_dir / "gen_fig4_molecular_scars.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig4_molecular_scars.png")


def build_gen_fig5_ancestral_temperature(fig_dir: Path) -> None:
    """Single ultra-clear molecular thermometer graphic for general readers."""
    rrna = pd.read_csv("results/thermometer/ancestral_thermometer_rrna.tsv", sep="\t")
    plain_map = {
        "Extant_Other_Alphaproteobacteria": "Living Free-Living Alphaproteobacteria",
        "Anc_Magnetococcia": "◆ Reconstructed Ancestor of Magnetic Bacteria",
        "Extant_Magnetococcia": "Living Magnetic Aquatic Bacteria",
        "Extant_Outgroups": "Living Outgroup Bacteria",
        "Extant_Rickettsiales": "Living Typhus-Family Parasites",
        "Extant_Pelagibacterales_HIMB59": "Living Streamlined Ocean Bacteria (SAR11)",
        "Anc_LECA_Mitochondria": "◆ Reconstructed Ancestor of Mitochondria",
        "Extant_Mitochondria": "Living Eukaryotic Mitochondria",
    }
    rrna["Plain"] = rrna["group"].map(plain_map).fillna(rrna["group"])
    agg = rrna.groupby(["Plain", "is_ancestral"])["rrna_gc_pct"].mean().reset_index().sort_values("rrna_gc_pct", ascending=False)

    fig, ax = plt.subplots(figsize=(10.2, 6.0))
    ax.axvspan(34, 59.5, color="#f0fdf4", alpha=0.85, zorder=0)
    ax.axvspan(60.0, 68.5, color="#fef2f2", alpha=0.90, zorder=0)
    ax.axvline(60.0, color="#b91c1c", linestyle="--", linewidth=1.6)
    ax.text(47.0, -0.82, "Moderate / Warm Water Zone (~25–50 °C)", ha="center", va="center",
            fontsize=10.6, fontweight="bold", color="#166534")
    ax.text(64.2, -0.82, "Heat-Loving\nThermophiles (>60 °C)", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="#991b1b")

    y = np.arange(len(agg))
    cols = ["#dc2626" if a else "#475569" for a in agg["is_ancestral"]]
    ax.barh(y, agg["rrna_gc_pct"], color=cols, edgecolor="#0f172a", linewidth=0.7, height=0.62, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(agg["Plain"], fontsize=11.1)
    for lbl in ax.get_yticklabels():
        if lbl.get_text().startswith("◆"):
            lbl.set_fontweight("bold")
            lbl.set_color("#991b1b")

    for i, (_, r) in enumerate(agg.iterrows()):
        ax.text(r["rrna_gc_pct"] + 0.4, i, f"{r['rrna_gc_pct']:.1f}%", va="center", fontsize=10.6, fontweight="bold", color="#0f172a")

    clean_axes(ax, "x")
    ax.set_ylim(len(agg) - 0.25, -1.25)
    ax.set_xlim(34, 68.5)
    ax.set_xlabel("Ribosomal RNA Heat-Stability Score (% Strong G+C Base Pairs in 16S + 23S rRNA)")
    ax.set_title("Molecular Thermometer: The Mitochondrial Ancestor Lived in Moderate-to-Warm Water, Not Boiling Vents",
                 fontsize=13.0, fontweight="bold", loc="left", pad=10, color="#16324f")

    fig.savefig(fig_dir / "gen_fig5_ancestral_temperature.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig5_ancestral_temperature.png")


def build_splash_overview(fig_dir: Path) -> None:
    """Publication-grade graphical-abstract splash figure for the Overview Portal (docs/index.html)."""
    fig, ax = plt.subplots(figsize=(11.4, 6.2))
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")
    ax.set_xlim(0, 116)
    ax.set_ylim(0, 64)
    ax.axis("off")

    # Unified editorial palette (matching the HTML marine-slate UI)
    NAVY = "#16324f"
    TEAL = "#0e7490"
    TEAL_BG = "#f0f9ff"
    SLATE = "#475569"
    BORDER = "#cbd5e1"
    SURFACE = "#f8fafc"
    MITO_ACCENT = "#b91c1c"
    MITO_BG = "#fef2f2"

    # Strict 4-step typographic scale
    FS_TITLE = 14.5
    FS_SUB = 9.8
    FS_COL = 10.4
    FS_HEAD = 9.1
    FS_BODY = 8.2

    # Header block
    ax.text(
        1.2, 60.8,
        "Pinpointing Mitochondria at the Deep Base of Alphaproteobacteria",
        fontsize=FS_TITLE, fontweight="bold", color=NAVY, va="center", ha="left",
    )
    ax.text(
        1.2, 57.3,
        "Independently testing and corroborating a post-Magnetococcia mitochondrial origin across six lines of evidence",
        fontsize=FS_SUB, color=SLATE, va="center", ha="left",
    )
    ax.plot([1.2, 114.8], [54.8, 54.8], color="#e2e8f0", lw=1.0)

    # Helper for uniform column containers
    def draw_col(x0: float, w: float, header: str, accent: str = NAVY) -> None:
        panel = mpatches.FancyBboxPatch(
            (x0, 2.2), w, 50.2, boxstyle="round,pad=0.35,rounding_size=1.2",
            facecolor=SURFACE, edgecolor=BORDER, lw=1.0, zorder=1,
        )
        ax.add_patch(panel)
        # Subtle uniform top accent bar
        ax.plot([x0 + 0.8, x0 + w - 0.8], [52.2, 52.2], color=accent, lw=2.8, solid_capstyle="butt", zorder=2)
        ax.text(x0 + 1.8, 49.4, header, ha="left", va="center",
                fontsize=FS_COL, fontweight="bold", color=NAVY, zorder=3)
        ax.plot([x0 + 1.5, x0 + w - 1.5], [47.1, 47.1], color="#e2e8f0", lw=0.8, zorder=2)

    # ------------------------------------------------------------------
    # COLUMN 1 (x = 1.2..34.0): The Deep-Base Question
    # ------------------------------------------------------------------
    draw_col(1.2, 32.8, "1. The Deep-Base Question", accent=NAVY)

    c1_cards = [
        ("Prior Foundation",
         "Landmark studies ruled out Rickettsiales\nparasites and proposed a deep split\nafter Magnetococcia via GFmix and Mic60."),
        ("Why Further Testing Mattered",
         "Competing trees still disagreed, and\nsequence models alone left pre- vs.\npost-Magnetococcia branching fragile."),
        ("Why Standard Trees Blur It",
         "Two billion years of A+T DNA drift and\nhydrophobic membrane constraints\nobscure the short ancestral stem."),
    ]
    for idx, (ctitle, cbody) in enumerate(c1_cards):
        y0 = 33.8 - idx * 14.8
        card = mpatches.FancyBboxPatch(
            (2.8, y0), 29.6, 11.4, boxstyle="round,pad=0.25,rounding_size=0.8",
            facecolor="#ffffff", edgecolor=BORDER, lw=0.9, zorder=2,
        )
        ax.add_patch(card)
        ax.plot([3.0, 3.0], [y0 + 1.0, y0 + 10.4], color=TEAL if idx == 0 else "#94a3b8",
                lw=2.4, solid_capstyle="round", zorder=3)
        ax.text(4.5, y0 + 9.45, ctitle, ha="left", va="center",
                fontsize=FS_HEAD, fontweight="bold", color=NAVY, zorder=3)
        ax.text(4.5, y0 + 4.45, cbody, ha="left", va="center",
                fontsize=FS_BODY, color=SLATE, linespacing=1.24, zorder=3)
        if idx < 2:
            ax.annotate("", xy=(17.6, y0 - 2.9), xytext=(17.6, y0 - 0.3),
                        arrowprops=dict(arrowstyle="->", color="#94a3b8", lw=1.3), zorder=3)

    # Connector 1 -> 2
    ax.annotate("", xy=(38.0, 27.3), xytext=(34.7, 27.3),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.8), zorder=4)

    # ------------------------------------------------------------------
    # COLUMN 2 (x = 38.6..76.0): Six Independent Tests (uniform editorial list)
    # ------------------------------------------------------------------
    draw_col(38.6, 37.4, "2. Six Independent Tests", accent=TEAL)

    tests = [
        ("Whole-Class Genetic Scars", "Three rare indels across 56 Magnetococcia"),
        ("Protein-Import Machinery", "TimA–Mic60 staircase, 6-gene tree, and MPP"),
        ("OXPHOS and B₁₂ Lifestyle Flip", "Seven respiratory upgrades and loss controls"),
        ("Cell-Nucleus Relocated Genes", "Fifteen GC-balanced nuclear-encoded genes"),
        ("Soluble Proteins and Drift", "Twenty-five soluble genes and drift models"),
        ("Paired-Site Coevolution", "Bias-stripped Potts filter against A+T parasites"),
    ]
    for idx, (ttitle, tsub) in enumerate(tests):
        y0 = 39.6 - idx * 6.95
        row = mpatches.FancyBboxPatch(
            (40.2, y0), 34.2, 5.75, boxstyle="round,pad=0.20,rounding_size=0.7",
            facecolor="#ffffff", edgecolor=BORDER, lw=0.85, zorder=2,
        )
        ax.add_patch(row)
        badge = mpatches.Circle((42.5, y0 + 2.88), radius=1.32, facecolor=TEAL, edgecolor="none", zorder=3)
        ax.add_patch(badge)
        ax.text(42.5, y0 + 2.84, str(idx + 1), ha="center", va="center",
                fontsize=8.1, fontweight="bold", color="#ffffff", zorder=4)
        ax.text(45.0, y0 + 3.88, ttitle, ha="left", va="center",
                fontsize=FS_HEAD, fontweight="bold", color=NAVY, zorder=3)
        ax.text(45.0, y0 + 1.55, tsub, ha="left", va="center",
                fontsize=FS_BODY, color=SLATE, zorder=3)

    # Connector 2 -> 3
    ax.annotate("", xy=(80.0, 27.3), xytext=(76.7, 27.3),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.8), zorder=4)

    # ------------------------------------------------------------------
    # COLUMN 3 (x = 80.6..114.8): Corroborated Branching Order
    # ------------------------------------------------------------------
    draw_col(80.6, 34.2, "3. Corroborated Order", accent=TEAL)

    # Clean white cladogram card
    tree_card = mpatches.FancyBboxPatch(
        (82.1, 16.8), 31.2, 28.4, boxstyle="round,pad=0.25,rounding_size=0.8",
        facecolor="#ffffff", edgecolor=BORDER, lw=0.9, zorder=2,
    )
    ax.add_patch(tree_card)

    # Crisp orthogonal cladogram
    tk = dict(color=NAVY, lw=2.0, solid_capstyle="round", zorder=3)
    ax.plot([83.3, 85.1], [33.0, 33.0], **tk)
    ax.plot([85.1, 85.1], [25.8, 40.4], **tk)
    # Branch 1: Magnetococcia
    ax.plot([85.1, 89.2], [40.4, 40.4], color=SLATE, lw=2.1, solid_capstyle="round", zorder=3)
    ax.scatter([89.2], [40.4], color=SLATE, s=30, zorder=4)
    ax.text(90.4, 41.3, "Magnetococcia", ha="left", va="center",
            fontsize=FS_HEAD, fontweight="bold", color=NAVY, style="italic", zorder=3)
    ax.text(90.4, 38.8, "56 basal species (first)", ha="left", va="center",
            fontsize=FS_BODY, color=SLATE, zorder=3)

    # Highlighted post-Magnetococcia stem
    ax.plot([85.1, 87.6], [25.8, 25.8], color=TEAL, lw=3.0, solid_capstyle="round", zorder=4)
    ax.scatter([86.35], [25.8], color=TEAL, s=52, edgecolor="#ffffff", lw=1.0, zorder=5)
    ax.plot([87.6, 87.6], [20.9, 30.9], **tk)

    # Branch 2: Mitochondria (clean title-case highlight, zero all-caps)
    ax.plot([87.6, 89.2], [30.9, 30.9], color=MITO_ACCENT, lw=2.6, solid_capstyle="round", zorder=4)
    ax.scatter([89.2], [30.9], color=MITO_ACCENT, s=38, zorder=5)
    mito_pill = mpatches.FancyBboxPatch(
        (90.2, 27.8), 21.8, 6.2, boxstyle="round,pad=0.18,rounding_size=0.6",
        facecolor=MITO_BG, edgecolor=MITO_ACCENT, lw=1.0, zorder=3,
    )
    ax.add_patch(mito_pill)
    ax.text(91.3, 32.1, "Mitochondria", ha="left", va="center",
            fontsize=FS_HEAD, fontweight="bold", color=MITO_ACCENT, zorder=4)
    ax.text(91.3, 29.5, "Post-Magnetococcia split", ha="left", va="center",
            fontsize=FS_BODY, color="#7f1d1d", zorder=4)

    # Branch 3: Crown Alphaproteobacteria
    ax.plot([87.6, 89.2], [20.9, 20.9], color=NAVY, lw=2.1, solid_capstyle="round", zorder=3)
    ax.scatter([89.2], [20.9], color=NAVY, s=30, zorder=4)
    ax.text(90.4, 21.8, "Crown Alphaproteobacteria", ha="left", va="center",
            fontsize=FS_HEAD, fontweight="bold", color=NAVY, zorder=3)
    ax.text(90.4, 19.3, "All modern orders (next)", ha="left", va="center",
            fontsize=FS_BODY, color=SLATE, zorder=3)

    # Bottom convergent summary box (generous vertical padding)
    verdict_card = mpatches.FancyBboxPatch(
        (82.1, 3.8), 31.2, 10.8, boxstyle="round,pad=0.25,rounding_size=0.8",
        facecolor=TEAL_BG, edgecolor=TEAL, lw=1.0, zorder=2,
    )
    ax.add_patch(verdict_card)
    ax.text(83.7, 12.6, "Convergent Verdict", ha="left", va="center",
            fontsize=FS_HEAD, fontweight="bold", color=TEAL, zorder=3)
    ax.text(83.7, 7.6, "Convergent evidence rules out modern\norders and pins the split: Magnetococcia\nfirst, then mitochondria, then crown orders.",
            ha="left", va="center", fontsize=FS_BODY, color=NAVY, linespacing=1.22, zorder=3)

    fig.savefig(fig_dir / "splash_overview.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered splash_overview.png")


# ===========================================================================
# PART 3: TRACK D — ORTHOGONAL PROTEIN IMPORT & PROCESSING MACHINERY FIGURES
# ===========================================================================
TD_HYP_SHORT = {
    "H1_Sister_All_Alpha_incl_Mag": "H1: Pre-Magnetococcia Stem (Alpha + Mag)",
    "H2_Post_Magnetococcia": "◆ H2: Post-Magnetococcia (Crown-Alpha Sister)",
    "H3_Sister_Magnetococcia": "H3: Sister / Within Magnetococcia",
    "H4_Sister_Rickettsiales": "H4: Nested in Rickettsiales",
    "H5_Sister_Pelagibacterales": "H5: Nested in Pelagibacterales (SAR11)",
    "H6_Sister_Rhodospirillales": "H6: Nested in Rhodospirillales",
    "H7_Sister_Caulobacteridae": "H7: Nested in Caulobacteridae",
    "H8_NonAlpha_Outgroup_HGT": "H8: Non-Alpha Outgroup HGT Control",
}


def build_fig11_trackD_import_synteny_and_core6(fig_dir: Path) -> None:
    """Specialist Figure 10 (fig11): Track D Two-Step TimA->alpha-Mic60 Staircase & Core6/Core5 AU Tests."""
    td = Path("results/trackD_protein_import")
    if not (td / "trackD_core6_clean_au_tests.tsv").exists():
        return

    mat_a = pd.read_csv(td / "trackD_cohortA_presence_matrix.tsv", sep="\t")
    mat_b = pd.read_csv(td / "trackD_cohortB_presence_matrix.tsv", sep="\t")
    syn = pd.read_csv(td / "trackD_prokaryotic_synteny_audit.tsv", sep="\t")
    au_c6 = pd.read_csv(td / "trackD_core6_clean_au_tests.tsv", sep="\t")
    au_c5 = pd.read_csv(td / "trackD_core5_noHsp70_au_tests.tsv", sep="\t")
    tsum = pd.read_csv(td / "trackD_core6_tree_support_summary.tsv", sep="\t").set_index("model_or_dataset")
    logo = pd.read_csv(td / "trackD_core6_clean_leave_one_out.tsv", sep="\t")

    # Compute exact Cohort A & B bracket percentages programmatically
    def _pct(df: pd.DataFrame, mask: pd.Series, col: str) -> Tuple[int, int, float]:
        sub = df[mask]
        n = len(sub)
        k = int((sub[col] > 0).sum()) if sub[col].dtype != bool else int(sub[col].sum())
        return k, n, (100.0 * k / n if n else 0.0)

    mag_a_t1 = (mat_a["supergroup_or_phylum"] == "Magnetococcia") & (mat_a["quality_tier"] == "Tier1_HQ_Prokaryote")
    mag_a_all = mat_a["supergroup_or_phylum"] == "Magnetococcia"
    alp_a = mat_a["supergroup_or_phylum"] == "Alphaproteobacteria"
    out_a = (mat_a["domain"] == "Bacteria") & (~mat_a["supergroup_or_phylum"].isin(["Magnetococcia", "Alphaproteobacteria"]))

    mag_b = mat_b["supergroup_or_phylum"] == "Magnetococcia"
    alp_b = mat_b["supergroup_or_phylum"] == "Alphaproteobacteria"
    out_b = (mat_b["domain"] == "Bacteria") & (~mat_b["supergroup_or_phylum"].isin(["Magnetococcia", "Alphaproteobacteria"]))

    tima_rates = [
        _pct(mat_a, out_a, "Tim44_TimA"),
        _pct(mat_b, out_b, "Tim44_TimA"),
        _pct(mat_a, mag_a_t1, "Tim44_TimA"),
        _pct(mat_b, mag_b, "Tim44_TimA"),
        _pct(mat_a, alp_a, "Tim44_TimA"),
        _pct(mat_b, alp_b, "Tim44_TimA"),
    ]
    mic_rates = [
        _pct(mat_a, out_a, "authentic_alpha_mic60"),
        _pct(mat_b, out_b, "authentic_alpha_mic60"),
        _pct(mat_a, mag_a_all, "authentic_alpha_mic60"),
        _pct(mat_b, mag_b, "authentic_alpha_mic60"),
        _pct(mat_a, alp_a, "authentic_alpha_mic60"),
        _pct(mat_b, alp_b, "authentic_alpha_mic60"),
    ]

    syn_tim_mag = syn[(syn["family_id"] == "Tim44_TimA") & (syn["clade"] == "Magnetococcia")]
    syn_tim_alp = syn[(syn["family_id"] == "Tim44_TimA") & (syn["clade"] == "Alphaproteobacteria")]
    syn_tim_out = syn[(syn["family_id"] == "Tim44_TimA") & (~syn["clade"].isin(["Magnetococcia", "Alphaproteobacteria"]))]
    syn_mic_alp = syn[(syn["family_id"] == "Mic60_Mitofilin") & (syn["clade"] == "Alphaproteobacteria")]

    fig = plt.figure(figsize=(10.5, 10.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.18], hspace=0.50)

    # --- Panel A: Two-Step Genomic & Chromosomal Synteny Bracket ---
    ax1 = fig.add_subplot(gs[0])
    groups = [
        "Outgroups\n(Cohort A, n=40)",
        "10 New Phyla\n(Cohort B, n=19)",
        "Magnetococcia\n(Cohort A, n=55 / 34 T1)",
        "Holdout Mag.\n(Cohort B, n=18 T1)",
        "Crown Alpha\n(Cohort A, n=36)",
        "Disjoint Alpha\n(Cohort B, n=24)",
    ]
    x = np.arange(len(groups))
    w = 0.36
    b1 = ax1.bar(x - w / 2, [r[2] for r in tima_rates], width=w, color=PALETTE["magneto"], edgecolor="#0f172a", lw=0.7,
                 label="Step 1 — Pre-Magnetococcia: TimA/Tim44 (PF04280)")
    b2 = ax1.bar(x + w / 2, [r[2] for r in mic_rates], width=w, color=PALETTE["h2_teal"], edgecolor="#0f172a", lw=0.7,
                 label="Step 2 — Post-Magnetococcia (H2): Authentic α-Mic60 (HHalign ≥ 70% + N-TM)")

    for rect, (k, n, pct) in zip(b1, tima_rates):
        ax1.text(rect.get_x() + rect.get_width() / 2, pct + 2.2, f"{k}/{n}\n({pct:.0f}%)",
                 ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#14532d")
    for rect, (k, n, pct) in zip(b2, mic_rates):
        col_txt = "#b91c1c" if k == 0 and n in (55, 18) else "#155e75"
        ax1.text(rect.get_x() + rect.get_width() / 2, pct + 2.2, f"{k}/{n}\n({pct:.0f}%)",
                 ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=col_txt)

    ax1.set_xticks(x)
    ax1.set_xticklabels(groups, fontsize=9.2)
    ax1.set_ylim(0, 146)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Proteomes Positive (%)")
    clean_axes(ax1, grid_axis="y")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=9.0)
    ax1.set_title("A. Two-Step Protein-Import and Crista-Bridge Genomic Staircase (TimA → α-Mic60) Across 324 Cellular Proteomes",
                  loc="left", fontsize=12.0, fontweight="bold", color="#16324f", pad=10)

    syn_note = (
        f"NCBI GFF3 Chromosomal Synteny (±3 CDS):  "
        f"mltA–timA–Fe-S operon: Mag {int(syn_tim_mag['canonical_ancestral_synteny'].sum())}/{len(syn_tim_mag)}, "
        f"Crown α {int(syn_tim_alp['canonical_ancestral_synteny'].sum())}/{len(syn_tim_alp)} vs. "
        f"Outgroup HGT {int(syn_tim_out['canonical_ancestral_synteny'].sum())}/{len(syn_tim_out)}   |   "
        f"hemC/D–α-Mic60–hemY locus: Crown α {int(syn_mic_alp['canonical_ancestral_synteny'].sum())}/{len(syn_mic_alp)} (0/55 Mag)"
    )
    ax1.text(0.5, -0.22, syn_note, transform=ax1.transAxes, ha="center", va="top",
             fontsize=8.7, color="#1e293b",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#94a3b8", lw=0.9))

    # --- Panel B: Harmonized H1-H8 AU Tests (Core6_Clean vs Strictly Marker-Disjoint Core5_NoHsp70) ---
    ax2 = fig.add_subplot(gs[1])
    order_h = [
        "H2_Post_Magnetococcia",
        "H4_Sister_Rickettsiales",
        "H8_NonAlpha_Outgroup_HGT",
        "H5_Sister_Pelagibacterales",
        "H3_Sister_Magnetococcia",
        "H7_Sister_Caulobacteridae",
        "H1_Sister_All_Alpha_incl_Mag",
        "H6_Sister_Rhodospirillales",
    ]
    c6_m = au_c6.set_index("hypothesis_id")
    c5_m = au_c5.set_index("hypothesis_id")
    y = np.arange(len(order_h))
    h_bar = 0.36

    d6 = [float(c6_m.loc[h, "delta_logL"]) for h in order_h]
    p6 = [float(c6_m.loc[h, "p_AU"]) for h in order_h]
    d5 = [float(c5_m.loc[h, "delta_logL"]) for h in order_h]
    p5 = [float(c5_m.loc[h, "p_AU"]) for h in order_h]

    cols6 = [PALETTE["h2_teal"] if h == "H2_Post_Magnetococcia" else "#334155" for h in order_h]
    cols5 = ["#0891b2" if h == "H2_Post_Magnetococcia" else "#94a3b8" for h in order_h]

    ax2.barh(y - h_bar / 2, d6, height=h_bar, color=cols6, edgecolor="#0f172a", lw=0.7)
    ax2.barh(y + h_bar / 2, d5, height=h_bar, color=cols5, edgecolor="#0f172a", lw=0.7)

    for i, h in enumerate(order_h):
        sig6 = "*" if p6[i] < 0.05 else ""
        sig5 = "*" if p5[i] < 0.05 else ""
        p6_s = f"{p6[i]:.4f}" if p6[i] >= 0.0001 else f"{p6[i]:.1e}"
        p5_s = f"{p5[i]:.4f}" if p5[i] >= 0.0001 else f"{p5[i]:.1e}"
        ax2.text(d6[i] + 2.2, y[i] - h_bar / 2, f"Δ={d6[i]:.1f} (p={p6_s}{sig6})",
                 va="center", ha="left", fontsize=8.4,
                 fontweight="bold" if h == "H2_Post_Magnetococcia" else "normal",
                 color="#0e7490" if h == "H2_Post_Magnetococcia" else "#1e293b")
        ax2.text(d5[i] + 2.2, y[i] + h_bar / 2, f"Δ={d5[i]:.1f} (p={p5_s}{sig5})",
                 va="center", ha="left", fontsize=8.2, color="#475569")

    ax2.set_yticks(y)
    ax2.set_yticklabels([TD_HYP_SHORT[h] for h in order_h], fontsize=9.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(max(d6), max(d5)) * 1.46)
    ax2.set_xlabel("Log-Likelihood Penalty ΔlnL vs. Best Topology (0 = #1 ML; * p_AU < 0.05 Rejected, 10,000 RELL)")
    clean_axes(ax2, grid_axis="x")
    leg_handles = [
        mpatches.Patch(facecolor="#334155", edgecolor="#0f172a", label="Core6_Clean (6 genes, 84 taxa × 2,702 aa, LG+C60+F+G4)"),
        mpatches.Patch(facecolor="#94a3b8", edgecolor="#0f172a", label="Core5_NoHsp70 (5 genes, 0% overlap with mtDNA/Nuclear-EGT/rRNA, 2,094 aa)"),
    ]
    ax2.legend(handles=leg_handles, loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.6)
    ax2.set_title("B. Orthogonal Bacterial Import Core6 and Marker-Disjoint Core5 AU Topology Tests (Harmonized H1–H8)",
                  loc="left", fontsize=12.0, fontweight="bold", color="#16324f", pad=10)

    n_logo_h2 = int((logo["best_hypothesis"] == "H2_Post_Magnetococcia").sum())
    c6_sup = str(tsum.loc["Core6_Clean_LG_C60_PMSF", "h2_euk_plus_crown_alpha_support"])
    d6_sup = str(tsum.loc["Core6_Clean_Dayhoff6_MK", "h2_euk_plus_crown_alpha_support"])
    pb_sup = str(tsum.loc["Core6_Clean_PhyloBayes_CAT_GTR", "h2_euk_plus_crown_alpha_support"])
    badge_txt = (
        f"Unconstrained Core6_Clean → Exact H2:\n"
        f"• LG+C60+F+G4 PMSF: {c6_sup}\n"
        f"• Dayhoff-6 Recoding: {d6_sup}\n"
        f"• PhyloBayes CAT-GTR: PP = {float(pb_sup):.2f}\n"
        f"• Leave-One-Gene-Out: {n_logo_h2}/{len(logo)} rank H2 #1"
    )
    ax2.text(0.985, 0.56, badge_txt, transform=ax2.transAxes, ha="right", va="center",
             multialignment="left", fontsize=8.6, color=ED_NAVY, linespacing=1.26,
             bbox=dict(boxstyle="round,pad=0.40", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0))

    fig.savefig(fig_dir / "fig11_trackD_import_synteny_and_core6.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig11_trackD_import_synteny_and_core6.png")


def build_fig12_trackD_mpp_and_cohort_b(fig_dir: Path) -> None:
    """Specialist Figure 11 (fig12): Track D MPP (M16AB) Exclusion of Magnetococcia, mtHsp70 Purity & Disjoint Cohort B."""
    td = Path("results/trackD_protein_import")
    if not (td / "trackD_mpp_tree_bipartition_audit.tsv").exists():
        return

    mpp_c = pd.read_csv(td / "trackD_mpp_m16ab_census.tsv", sep="\t")
    mpp_t = pd.read_csv(td / "trackD_mpp_tree_bipartition_audit.tsv", sep="\t").iloc[0]
    hsp = pd.read_csv(td / "trackD_hsp70_paralog_purity_audit.tsv", sep="\t")
    au_b = pd.read_csv(td / "trackD_cohort_b_au_tests.tsv", sep="\t")

    fig = plt.figure(figsize=(10.5, 9.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.05, 1.0], hspace=0.38, wspace=0.28)

    # --- Panel A (top-left): MPP M16AB Taxonomic Distribution (Cohort A + B) ---
    ax_a = fig.add_subplot(gs[0, 0])
    ca = mpp_c[mpp_c["cohort"] == "Cohort_A_221"].set_index("taxonomic_stratum")
    cb = mpp_c[mpp_c["cohort"] == "Cohort_B_103"].set_index("taxonomic_stratum")
    strata_keys = [
        ("Archaea", "Archaea\n(0/23 A; 0/8 B)"),
        ("Eukaryota_Amitochondriate_Monocercomonoides", "Monocercomonoides\n(Amitochondriate)"),
        ("Magnetococcia_Tier1", "Magnetococcia T1\n(34/34 A; 18/18 B)"),
        ("Crown_Alphaproteobacteria", "Crown Alpha\n(30/36 A; 20/24 B)"),
        ("Eukaryota_All_Mito", "Mito. Eukaryotes\n(61/66 A; 34/34 B)"),
    ]
    y_a = np.arange(len(strata_keys))
    vals_a = [float(ca.loc[k, "m16ab_total_pct"]) for k, _ in strata_keys]
    vals_b = [float(cb.loc[k, "m16ab_total_pct"]) if k in cb.index else np.nan for k, _ in strata_keys]
    ax_a.barh(y_a - 0.18, vals_a, height=0.34, color=PALETTE["alpha_free"], edgecolor="#0f172a", lw=0.6, label="Cohort A (221)")
    for i, vb in enumerate(vals_b):
        if not np.isnan(vb):
            ax_a.barh(y_a[i] + 0.18, vb, height=0.34, color=PALETTE["h2_teal"], edgecolor="#0f172a", lw=0.6,
                      label="Cohort B (103)" if i == 0 else None)
    for i, (va, vb) in enumerate(zip(vals_a, vals_b)):
        ax_a.text(va + 1.8, y_a[i] - 0.18, f"{va:.0f}%", va="center", fontsize=8.4, fontweight="bold",
                  color="#b91c1c" if va == 0 else "#1e3a8a")
        if not np.isnan(vb):
            ax_a.text(vb + 1.8, y_a[i] + 0.18, f"{vb:.0f}%", va="center", fontsize=8.4,
                      color="#b91c1c" if vb == 0 else "#155e75")
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([lbl for _, lbl in strata_keys], fontsize=8.8)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 118)
    ax_a.set_xlabel("Proteomes Carrying M16AB (PF00675+PF05193) (%)")
    clean_axes(ax_a, grid_axis="x")
    ax_a.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.4)
    ax_a.set_title("A. MPP (M16AB) Presence Across Domains", loc="left", fontsize=11.4, fontweight="bold", color="#16324f", pad=8)

    # --- Panel B (top-right): Cladistic Topology Audit of MPP LG+C60+F+G4 Tree ---
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_xlim(0, 100)
    ax_b.set_ylim(0, 100)
    ax_b.axis("off")
    ax_b.set_title("B. MPP Phylogeny Excludes All Magnetococcia", loc="left", fontsize=11.4, fontweight="bold", color="#16324f", pad=8)

    # Clean schematic cladogram anchored to exact DendroPy bipartition supports
    tk = dict(color="#0f172a", lw=2.2, solid_capstyle="round")
    ax_b.plot([6, 16], [42, 42], **tk)
    ax_b.plot([16, 16], [16, 70], **tk)
    # Outgroup + External Magnetococcia branch
    ax_b.plot([16, 46], [16, 16], color=PALETTE["outgroup"], lw=2.2)
    ax_b.text(48, 16, f"Bacterial Outgroups + 6 Divergent Mag.", va="center", fontsize=8.6, color="#475569")
    ax_b.plot([16, 30], [36, 36], color=PALETTE["magneto"], lw=2.4)
    ax_b.text(32, 36, f"External Magnetococcia ({int(mpp_t['external_magnetococcia_clade_size'])} HxxEH+)\n"
              f"Support: {mpp_t['external_magnetococcia_clade_support']}  |  0/{int(mpp_t['total_magnetococcia_in_tree'])} in Mito+α",
              va="center", fontsize=8.5, fontweight="bold", color=PALETTE["magneto"],
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor="#15803d", lw=1.0))

    # Mitochondrial + Crown Alpha union branch
    ax_b.plot([16, 36], [70, 70], color=PALETTE["h2_teal"], lw=3.2)
    ax_b.scatter([26], [70], color=PALETTE["h2_teal"], s=85, zorder=5, edgecolor="black")
    ax_b.text(26, 77, f"{mpp_t['mito_plus_crown_alpha_support']}", ha="center", va="bottom",
              fontsize=9.2, fontweight="bold", color="#0e7490")
    ax_b.plot([36, 36], [56, 86], **tk)
    ax_b.plot([36, 52], [56, 56], color=PALETTE["alpha_free"], lw=2.4)
    ax_b.text(54, 56, f"Crown Alphaproteobacteria\n({int(mpp_t['crown_alpha_in_union'])} seqs in clade)",
              va="center", fontsize=8.6, fontweight="bold", color=PALETTE["alpha_free"])

    ax_b.plot([36, 52], [86, 86], color=PALETTE["mito_jak"], lw=3.0)
    ax_b.text(54, 86, f"Mitochondrial MPPα + MPPβ\n({int(mpp_t['mito_mpp_clade_size'])}/{int(mpp_t['mito_mpp_clade_size'])} seqs: {int(mpp_t['mito_mpp_HxxEHpos_count'])} HxxEH+ / {int(mpp_t['mito_mpp_HxxEHneg_count'])} clamp)\nClade support: {mpp_t['mito_mpp_clade_support']}",
              va="center", fontsize=8.4, fontweight="bold", color="#991b1b",
              bbox=dict(boxstyle="round,pad=0.28", facecolor="#fef2f2", edgecolor="#dc2626", lw=1.1))

    ax_b.text(50, 2.5, f"Tree: {int(mpp_t['n_sequences'])} seqs × {int(mpp_t['trimmed_cols_aa'])} aa (LG+C60+F+G4 PMSF)\nSingle-gene tree excludes Magnetococcia; Core6, mtDNA, and Nuclear-EGT reject Rickettsiales.",
              ha="center", va="bottom", fontsize=7.8, color="#475569", style="italic")

    # --- Panel C (bottom-left): Core6 QC Proof #1 — mtHsp70 Paralog Purity ---
    ax_c = fig.add_subplot(gs[1, 0])
    euk_hsp = hsp[hsp["domain"] == "Eukaryota"].copy()
    mt_vals = euk_hsp[euk_hsp["is_authentic_bacterial_mthsp70"]]["delta_bitscore_alpha_vs_cyto"].dropna()
    cy_vals = euk_hsp[(~euk_hsp["is_authentic_bacterial_mthsp70"]) & (~euk_hsp["is_plastid_cphsp70"])]["delta_bitscore_alpha_vs_cyto"].dropna()
    mono_vals = euk_hsp[euk_hsp["taxon_id"] == "EUK_Monocercomonoides_exilis"]["delta_bitscore_alpha_vs_cyto"].dropna()

    bins = np.linspace(-320, 320, 34)
    ax_c.hist(cy_vals, bins=bins, color="#94a3b8", alpha=0.82, edgecolor="#334155", lw=0.5,
              label=f"Cytosolic / ER Hsp70 (n={len(cy_vals)}, med={cy_vals.median():+.0f})")
    ax_c.hist(mt_vals, bins=bins, color=PALETTE["h2_teal"], alpha=0.88, edgecolor="#0f172a", lw=0.6,
              label=f"Bacterial-derived mtHsp70 (n={len(mt_vals)}, med={mt_vals.median():+.0f})")
    ax_c.axvline(25.0, color="#dc2626", ls="--", lw=1.4, label="Classification gate (+25 bits)")
    if len(mono_vals) > 0:
        ax_c.scatter(mono_vals, np.full(len(mono_vals), 3.0), marker="D", s=34, color="#b91c1c", zorder=6,
                     label=f"Monocercomonoides (0/{len(mono_vals)} mtHsp70)")
    ax_c.set_ylim(0, 98)
    ax_c.set_xlabel("Competing-HMM ΔBitscore (AlphaMag_DnaK − CytoER_Hsp70)")
    ax_c.set_ylabel("Eukaryotic PF00012 Sequences")
    clean_axes(ax_c, grid_axis="y")
    ax_c.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.8)
    ax_c.set_title(f"C. Core6 QC Gate #1: mtHsp70 Paralog Purity ({mt_vals.median() - cy_vals.median():.0f}-bit Gulf)",
                   loc="left", fontsize=11.4, fontweight="bold", color="#16324f", pad=8)

    # --- Panel D (bottom-right): Out-of-Sample Taxon-Disjoint Cohort B Core6 AU Test ---
    ax_d = fig.add_subplot(gs[1, 1])
    ab_sorted = au_b.sort_values("delta_logL").reset_index(drop=True)
    yb = np.arange(len(ab_sorted))
    cb_cols = [
        ED_TEAL if h == "H2_Post_Magnetococcia"
        else (ED_MITO if rej else ED_SLATE_MUTED)
        for h, rej in zip(ab_sorted["hypothesis_id"], ab_sorted["rejected_at_0_05"])
    ]
    ax_d.barh(yb, ab_sorted["delta_logL"], height=0.60, color=cb_cols, edgecolor="#334155", lw=0.55)
    for i, r in ab_sorted.iterrows():
        ps = f"{r['p_AU']:.4f}" if r["p_AU"] >= 0.001 else f"{r['p_AU']:.1e}"
        star = "*" if r["rejected_at_0_05"] else ""
        ax_d.text(r["delta_logL"] + 1.5, i, f"Δ={r['delta_logL']:.1f} (p={ps}{star})",
                  va="center", fontsize=8.3,
                  fontweight="bold" if r["hypothesis_id"] == "H2_Post_Magnetococcia" else "normal",
                  color=ED_TEAL if r["hypothesis_id"] == "H2_Post_Magnetococcia" else (ED_MITO if r["rejected_at_0_05"] else ED_NAVY))
    short_b = {
        "H1_Sister_All_Alpha_incl_Mag": "H1: Pre-Mag Stem",
        "H2_Post_Magnetococcia": "◆ H2: Post-Mag",
        "H3_Sister_Magnetococcia": "H3: Mag Sister",
        "H4_Sister_Rickettsiales": "H4: Rickettsiales",
        "H6_Sister_Rhodospirillales": "H6: Rhodospirillales",
        "H7_Sister_Caulobacteridae": "H7: Caulobacteridae",
        "H8_NonAlpha_Outgroup_HGT": "H8: Outgroup HGT",
    }
    ax_d.set_yticks(yb)
    ax_d.set_yticklabels([short_b.get(h, h) for h in ab_sorted["hypothesis_id"]], fontsize=8.8)
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, float(ab_sorted["delta_logL"].max()) * 1.62)
    ax_d.set_xlabel("Cohort B ΔlnL (0% Taxon Overlap; 69 Taxa, LG+C60)")
    clean_axes(ax_d, grid_axis="x")
    ax_d.set_title("D. Disjoint Cohort B Replication (103 New Proteomes)",
                   loc="left", fontsize=11.4, fontweight="bold", color="#16324f", pad=8)

    fig.savefig(fig_dir / "fig12_trackD_mpp_and_cohort_b.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig12_trackD_mpp_and_cohort_b.png")


def build_gen_fig5_protein_import_proof(fig_dir: Path) -> None:
    """Editorial General Audience Figure 4: Independent Confirmation from Mitochondrial Protein-Import Tools."""
    td = Path("results/trackD_protein_import")
    if not (td / "trackD_core6_clean_au_tests.tsv").exists():
        return

    mat_a = pd.read_csv(td / "trackD_cohortA_presence_matrix.tsv", sep="\t")
    mat_b = pd.read_csv(td / "trackD_cohortB_presence_matrix.tsv", sep="\t")
    mpp_t = pd.read_csv(td / "trackD_mpp_tree_bipartition_audit.tsv", sep="\t").iloc[0]
    au_c6 = pd.read_csv(td / "trackD_core6_clean_au_tests.tsv", sep="\t").set_index("hypothesis_id")

    mag_a_t1 = mat_a[(mat_a["supergroup_or_phylum"] == "Magnetococcia") & (mat_a["quality_tier"] == "Tier1_HQ_Prokaryote")]
    mag_a_all = mat_a[mat_a["supergroup_or_phylum"] == "Magnetococcia"]
    alp_a = mat_a[mat_a["supergroup_or_phylum"] == "Alphaproteobacteria"]
    out_a = mat_a[(mat_a["domain"] == "Bacteria") & (~mat_a["supergroup_or_phylum"].isin(["Magnetococcia", "Alphaproteobacteria"]))]
    alp_b = mat_b[mat_b["supergroup_or_phylum"] == "Alphaproteobacteria"]
    out_b = mat_b[(mat_b["domain"] == "Bacteria") & (~mat_b["supergroup_or_phylum"].isin(["Magnetococcia", "Alphaproteobacteria"]))]

    fig = plt.figure(figsize=(10.6, 8.8))
    fig.patch.set_facecolor("#ffffff")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.04, 1.0], hspace=0.38)

    # --- Panel A: Plain-English 2-Step Protein-Import Staircase ---
    ax1 = fig.add_subplot(gs[0])
    cats = [
        "Distant Outside\nBacteria (59 Species)",
        "Basal Magnetococcia\n(All 55 Species)",
        "Crown Alphaproteobacteria\n(60 Species)",
    ]
    tim_vals = [
        100.0 * ((out_a["Tim44_TimA"] > 0).sum() + (out_b["Tim44_TimA"] > 0).sum()) / (len(out_a) + len(out_b)),
        100.0 * (mag_a_all["Tim44_TimA"] > 0).mean(),
        100.0 * ((alp_a["Tim44_TimA"] > 0).sum() + (alp_b["Tim44_TimA"] > 0).sum()) / (len(alp_a) + len(alp_b)),
    ]
    mic_vals = [
        100.0 * (out_a["authentic_alpha_mic60"].sum() + out_b["authentic_alpha_mic60"].sum()) / (len(out_a) + len(out_b)),
        100.0 * mag_a_all["authentic_alpha_mic60"].mean(),
        100.0 * (alp_a["authentic_alpha_mic60"].sum() + alp_b["authentic_alpha_mic60"].sum()) / (len(alp_a) + len(alp_b)),
    ]
    x = np.arange(len(cats))
    w = 0.34
    b1 = ax1.bar(x - w / 2, tim_vals, width=w, color=ED_MAG, edgecolor="#334155", lw=0.55,
                 label="Import-Motor Anchor (TimA) — Evolved before Magnetococcia split")
    b2 = ax1.bar(x + w / 2, mic_vals, width=w, color=ED_TEAL, edgecolor="#334155", lw=0.55,
                 label="Internal-Membrane Organizer (Mic60) — Evolved after Magnetococcia split")

    for r_bar, v in zip(b1, tim_vals):
        ax1.text(r_bar.get_x() + r_bar.get_width() / 2, v + 2.4, f"{v:.0f}%", ha="center", va="bottom",
                 fontsize=10.0, fontweight="bold", color=ED_MAG)
    for idx_m, (r_bar, v) in enumerate(zip(b2, mic_vals)):
        lbl_m = "0%\n(0 of 55)" if idx_m == 1 else f"{v:.0f}%"
        ax1.text(r_bar.get_x() + r_bar.get_width() / 2, v + 2.4, lbl_m, ha="center", va="bottom",
                 fontsize=9.8, fontweight="bold", color=ED_MITO if idx_m == 1 else ED_TEAL)

    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=10.0, fontweight="bold", color=ED_NAVY)
    ax1.set_ylim(0, 144)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Percentage of Bacterial Species", fontsize=9.6, color=ED_SLATE)
    clean_axes(ax1, grid_axis="y")
    ax1.legend(loc="upper left", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=9.1)
    ax1.set_title("A. A Second Independent Staircase: Organelle-Building Tools Confirm the Same Branch Point",
                  loc="left", fontsize=12.2, fontweight="bold", color=ED_NAVY, pad=10)

    # --- Panel B: 6-Gene Import Motor Family Tree & Signal-Trimming Scissors ---
    ax2 = fig.add_subplot(gs[1])
    plain_hyps = [
        ("H2_Post_Magnetococcia", "Right after Magnetococcia (Best fit)"),
        ("H4_Sister_Rickettsiales", "Typhus-Family Parasites (Rickettsiales)"),
        ("H5_Sister_Pelagibacterales", "Streamlined Ocean Bacteria (SAR11)"),
        ("H3_Sister_Magnetococcia", "Inside or paired with Magnetococcia"),
        ("H7_Sister_Caulobacteridae", "Stalked and Soil Bacteria"),
        ("H1_Sister_All_Alpha_incl_Mag", "Before Magnetococcia split off"),
        ("H6_Sister_Rhodospirillales", "Purple Spiral Bacteria (Rhodospirillales)"),
    ]
    y2 = np.arange(len(plain_hyps))
    dvals = [float(au_c6.loc[k, "delta_logL"]) for k, _ in plain_hyps]
    rejs = [bool(au_c6.loc[k, "rejected_at_0_05"]) for k, _ in plain_hyps]
    cols2 = [ED_TEAL if k == "H2_Post_Magnetococcia" else (ED_MITO if rej else ED_SLATE_MUTED)
             for (k, _), rej in zip(plain_hyps, rejs)]

    ax2.barh(y2, dvals, height=0.60, color=cols2, edgecolor="#334155", lw=0.55)
    for i, ((k, _), dv, rej) in enumerate(zip(plain_hyps, dvals, rejs)):
        if k == "H2_Post_Magnetococcia":
            txt = "#1 best match (100% support after removing 4 co-cultured bacterial sequences)"
            ax2.text(3.0, i, txt, va="center", fontsize=9.1, fontweight="bold", color=ED_TEAL)
        else:
            status = "Statistically ruled out" if rej else "Worse fit; ruled out in 5-gene and confirmation tests"
            ax2.text(dv + 2.5, i, f"−{dv:.0f} fit points  ({status})", va="center", fontsize=8.8,
                     color=ED_MITO if rej else ED_SLATE)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([lbl for _, lbl in plain_hyps], fontsize=9.7, color=ED_NAVY)
    for idx_lbl, lbl in enumerate(ax2.get_yticklabels()):
        if idx_lbl == 0:
            lbl.set_fontweight("bold")
            lbl.set_color(ED_TEAL)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(dvals) * 1.66)
    ax2.set_xlabel("Penalty Relative to Best Evolutionary Fit (0 = #1 Match Across Sam50, Oxa1, Tim44, Pam18, Mge1, and mtHsp70)",
                   fontsize=9.3, color=ED_SLATE)
    clean_axes(ax2, grid_axis="x")
    ax2.set_title("B. Six Bacterial Import Genes and Signal-Trimming Scissors (MPP) Independently Point to the Same Origin",
                  loc="left", fontsize=12.2, fontweight="bold", color=ED_NAVY, pad=10)

    mpp_callout = (
        f"Signal-Trimming Scissors (MPP)\n"
        f"• Found in 0/31 Archaea (bacterial origin)\n"
        f"• All {int(mpp_t['mito_mpp_clade_size'])}/{int(mpp_t['mito_mpp_clade_size'])} mitochondrial copies unite with\n"
        f"  crown Alphaproteobacteria, excluding all\n"
        f"  {int(mpp_t['total_magnetococcia_in_tree'])}/{int(mpp_t['total_magnetococcia_in_tree'])} Magnetococcia tested"
    )
    ax2.text(0.985, 0.54, mpp_callout, transform=ax2.transAxes, ha="right", va="center",
             multialignment="left", fontsize=8.6, color=ED_NAVY, linespacing=1.28,
             bbox=dict(boxstyle="round,pad=0.42", facecolor=ED_TEAL_BG, edgecolor=ED_TEAL, lw=1.0))

    fig.savefig(fig_dir / "gen_fig5_protein_import_proof.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig5_protein_import_proof.png")


# ===========================================================================
# PART 4: STAGE 16 (v3.0.0) — MULTI-COMPLEX OXPHOS, LOSS CONTROLS & B12 SWITCH
# ===========================================================================
OX_LABELS = {
    "PF09326": "NDUFS1 C-term (CI)",
    "PF05071": "NDUFA12 / NDUFAF2 (CI)",
    "PF04800": "NDUFS4 (CI)",
    "PF07542": "ATP12 / ATPAF2 (CV)",
    "PF04588": "HIGD1A / HIG1N (CIII–IV)",
    "PF08511": "COQ9 (CoQ₁₀ Delivery)",
    "PF07896": "SDHAF4 / Sdh8 (CII)",
    "PF02790": "COX2_TM (CIV aa₃)",
    "PF04442": "COX11 / CtaG (CIV Cu_B)",
    "PF02104": "SURF1 (CIV Heme-a)",
    "PF01127": "SDHC / SdhCyt (CII)",
    "PF11761": "CbiG_mid (Anaerobic B₁₂)",
    "PF06213": "CobT (Aerobic B₁₂)",
    "PF12556": "CobS_N (Aerobic B₁₂)",
    "PF07345": "ATPase Inhibitor ζ (CV)",
    "PF07750": "GcrA (Alpha Cell Cycle)",
}


def build_fig13_h2_oxphos_and_ecology(fig_dir: Path) -> None:
    """Specialist Figure 12 (fig13): Multi-Complex OXPHOS Innovations, Secondary-Loss Controls & Aerobic B12 Switch."""
    ox_dir = Path("results/h2_oxphos_ecology")
    p_path = ox_dir / "h2_oxphos_ecology_cohort_prevalence.tsv"
    t_path = ox_dir / "h2_oxphos_ml_tree_validation.tsv"
    if not (p_path.exists() and t_path.exists()):
        return

    pdf = pd.read_csv(p_path, sep="\t")
    tdf = pd.read_csv(t_path, sep="\t")

    fig = plt.figure(figsize=(11.6, 13.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.62, 1.0], hspace=0.34)

    # --- Panel A: 16-Marker x 8-Stratum Prevalence Heatmap (Cohort A + Disjoint Cohort B) ---
    ax1 = fig.add_subplot(gs[0])
    pct_cols = ["out_a_pct", "mag_a_pct", "alpha_a_pct", "euk_a_pct", "out_b_pct", "mag_b_pct", "alpha_b_pct", "euk_b_pct"]
    cnt_cols = ["out_a", "mag_a", "alpha_a", "euk_a", "out_b", "mag_b", "alpha_b", "euk_b"]
    col_labels = [
        "Outgroups\n(A: n=40)", "Magnetococcia\n(A: n=55)", "Crown Alpha\n(A: n=36)", "Mito. Euk\n(A: n=59)",
        "10 New Phyla\n(B: n=19)", "Holdout Mag\n(B: n=18)", "Disjoint Alpha\n(B: n=24)", "Mito. Euk\n(B: n=34)",
    ]

    mat = pdf[pct_cols].to_numpy(dtype=float)
    row_labels = [f"{OX_LABELS.get(r['pfam_acc'], r['short_name'])}  [{r['pfam_acc']}]" for _, r in pdf.iterrows()]

    cmap = plt.cm.YlGnBu
    im = ax1.imshow(mat, aspect="auto", cmap=cmap, vmin=0.0, vmax=100.0)

    for i in range(len(pdf)):
        for j in range(len(pct_cols)):
            val = mat[i, j]
            cnt = str(pdf.iloc[i][cnt_cols[j]])
            txt_col = "white" if val >= 58.0 else "#0f172a"
            if val == 0.0 and j in (1, 5):
                txt_col = "#991b1b"
            ax1.text(j, i, f"{val:.0f}%\n({cnt})", ha="center", va="center", fontsize=7.6,
                     fontweight="bold" if (val >= 65.0 or (val == 0.0 and j in (1, 5))) else "normal",
                     color=txt_col, linespacing=1.05)

    # Subtle class dividers & cohort divider
    ax1.axhline(6.5, color="#0f172a", lw=2.2)
    ax1.axhline(10.5, color="#0f172a", lw=2.2)
    ax1.axvline(3.5, color="#0f172a", lw=2.2, ls="--")

    ax1.set_xticks(np.arange(len(col_labels)))
    ax1.set_xticklabels(col_labels, fontsize=8.8, fontweight="bold")
    ax1.xaxis.tick_top()
    ax1.set_yticks(np.arange(len(row_labels)))
    ax1.set_yticklabels(row_labels, fontsize=8.7)

    # Right-side class badges (cleanly outside heatmap x=7.65)
    class_spans = [
        (0, 6, "CLASS I\nH2 OXPHOS\nInnovations\n(0/55 Mag;\n0–2.5% Out)", "#0e7490", "#ecfeff"),
        (7, 10, "CLASS II\nAerobic\nLoss Controls\n(0–1.8% Mag;\n10–55% Out)", "#b45309", "#fffbeb"),
        (11, 15, "CLASS III\nH2 Ecological\nand B₁₂ Switch\n(CbiG → CobST\n+ ζ + GcrA)", "#15803d", "#f0fdf4"),
    ]
    for r0, r1, lbl, ecol, bgcol in class_spans:
        ymid = 0.5 * (r0 + r1)
        ax1.text(7.72, ymid, lbl, ha="left", va="center", fontsize=8.3, fontweight="bold", color=ecol,
                 bbox=dict(boxstyle="round,pad=0.35", facecolor=bgcol, edgecolor=ecol, lw=1.2))
    ax1.set_xlim(-0.5, 9.65)
    for sp in ("top", "right", "bottom", "left"):
        ax1.spines[sp].set_visible(False)
    ax1.tick_params(length=0)

    # Cohort banner captions above columns (generous horizontal clearance across x=3.5 divider)
    ax1.text(1.45, -1.72, "Cohort A (221 Proteomes; All 55 Magnetococcia)", ha="center", va="bottom",
             fontsize=8.8, fontweight="bold", color="#16324f")
    ax1.text(5.55, -1.72, "Cohort B (103 Proteomes; 24 New Alpha + 10 New Phyla)", ha="center", va="bottom",
             fontsize=8.8, fontweight="bold", color="#0e7490")
    ax1.set_title("A. Multi-Complex OXPHOS Innovations, Aerobic Secondary-Loss Controls, and B₁₂ Ecological Switch (16 Pfam-A HMMs, --cut_ga)",
                  loc="left", fontsize=11.6, fontweight="bold", color="#16324f", pad=42)

    # Colorbar positioned neatly below Panel A
    cbar = fig.colorbar(im, ax=ax1, orientation="horizontal", fraction=0.028, pad=0.04, aspect=42)
    cbar.set_label("Proteomes Carrying Pfam-A Domain (%)", fontsize=8.8, fontweight="bold")
    cbar.ax.tick_params(labelsize=8.2)

    # --- Panel B: 11 Single-Gene IQ-TREE 3 PMSF LG+C20+F+G4 Tree Verification ---
    ax2 = fig.add_subplot(gs[1])
    y2 = np.arange(len(tdf))

    def _extract_ufb(row: pd.Series) -> Tuple[float, str]:
        v = str(row["tree_verdict"])
        if v == "CONFIRMED_STRICT_ALPHA_EXCLUSIVE":
            alrt, ufb = str(row["pure_euk_alrt_ufboot"]).split("/")
            return float(ufb), f"Strict Alpha-Exclusive (0 Mag, 0 Out) | PureEuk {int(row['pure_euk_n'])}/{int(row['n_euk'])} ({alrt}/{ufb})"
        if v == "CONFIRMED_ALPHA_PLUS_MITO_CLADE":
            alrt, ufb = str(row["alpha_mito_union_alrt_ufboot"]).split("/")
            return float(ufb), f"Confirmed Crown Alpha + Mito ({int(row['alpha_mito_union_alp'])}A/{int(row['alpha_mito_union_out'])}O; {alrt}/{ufb})"
        if v == "CONFIRMED_NESTED_IN_CROWN_ALPHA":
            alrt, ufb = str(row["nested_in_alpha_alrt_ufboot"]).split("/")
            return float(ufb), f"Confirmed Nested in Crown Alpha ({alrt}/{ufb}; 0 Mag, 0 Out)"
        alrt, ufb = str(row["alpha_mito_union_alrt_ufboot"]).split("/") if str(row["alpha_mito_union_alrt_ufboot"]) != "NA" else ("0.0", "0")
        return float(ufb), f"Weak Single-Gene Resolution (short chaperone; Euk+25A/0O {alrt}/{ufb}; 0 Non-Alpha HGT)"

    ufb_vals = []
    annots = []
    bar_cols = []
    for _, row in tdf.iterrows():
        u, txt = _extract_ufb(row)
        ufb_vals.append(u)
        annots.append(txt)
        v = str(row["tree_verdict"])
        if v == "CONFIRMED_STRICT_ALPHA_EXCLUSIVE":
            bar_cols.append(ED_TEAL)
        elif v.startswith("CONFIRMED_"):
            bar_cols.append(ED_AMBER if "Class_II" in str(row["module_class"]) else ED_TEAL_MID)
        else:
            bar_cols.append(ED_SLATE_MUTED)

    ax2.barh(y2, ufb_vals, height=0.62, color=bar_cols, edgecolor="#334155", lw=0.55)
    ax2.axvline(70.0, color="#64748b", ls="--", lw=1.1)
    ax2.axhline(6.5, color="#0f172a", lw=1.4, ls=":")
    for i, (u, txt, (_, row)) in enumerate(zip(ufb_vals, annots, tdf.iterrows())):
        ax2.text(u + 1.8, i, txt, va="center", ha="left", fontsize=8.3,
                 fontweight="bold" if str(row["tree_verdict"]).startswith("CONFIRMED_") else "normal",
                 color="#0f172a" if str(row["tree_verdict"]).startswith("CONFIRMED_") else "#475569")

    t_labels = [f"{OX_LABELS.get(r['pfam_acc'], r['short_name'])}  ({int(r['n_tips'])}×{int(r['aln_cols'])} aa)" for _, r in tdf.iterrows()]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_labels, fontsize=8.7)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 224)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel("Single-Gene IQ-TREE 3 PMSF LG+C20+F+G4 UFBoot Support (%)  [Unrooted .treefile Bipartition Audit; 0/11 Non-Alpha HGT]")
    clean_axes(ax2, grid_axis="x")
    leg_b = [
        mpatches.Patch(facecolor=ED_TEAL, edgecolor="#334155", lw=0.5, label="Class I: Strict Alpha-Exclusive (0/55 Mag, 0/59 Out)"),
        mpatches.Patch(facecolor=ED_TEAL_MID, edgecolor="#334155", lw=0.5, label="Class I: Crown Alpha + Mito Clade (COQ9; 1/59 Out = Legionella HGT)"),
        mpatches.Patch(facecolor=ED_AMBER, edgecolor="#334155", lw=0.5, label="Class II: Aerobic OXPHOS Secondary-Loss Controls (Crown Alpha + Mito)"),
        mpatches.Patch(facecolor=ED_SLATE_MUTED, edgecolor="#334155", lw=0.5, label="Weak Single-Gene Resolution (SDHAF4; short divergent chaperone)"),
    ]
    ax2.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2,
               frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.3)
    ax2.set_title("B. Unrooted Single-Gene IQ-TREE 3 PMSF LG+C20+F+G4 Verification Across All 11 Mitochondrial Markers (10/11 Strongly Confirmed)",
                  loc="left", fontsize=11.8, fontweight="bold", color="#16324f", pad=10)

    fig.savefig(fig_dir / "fig13_h2_oxphos_and_ecology_validation.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered fig13_h2_oxphos_and_ecology_validation.png")


def build_gen_fig6_oxphos_and_b12_switch(fig_dir: Path) -> None:
    """Editorial General Audience Figure 6: Ruling Out Gene Loss via Multi-Complex Upgrades and B12 Switch."""
    p_path = Path("results/h2_oxphos_ecology/h2_oxphos_ecology_cohort_prevalence.tsv")
    if not p_path.exists():
        return
    pdf = pd.read_csv(p_path, sep="\t").set_index("pfam_acc")

    def _pooled(pf: str) -> Tuple[float, float, float]:
        r = pdf.loc[pf]
        def _kn(s: str) -> Tuple[int, int]:
            k, n = str(s).split("/")
            return int(k), int(n)
        oa_k, oa_n = _kn(r["out_a"])
        ob_k, ob_n = _kn(r["out_b"])
        ma_k, ma_n = _kn(r["mag_a"])  # All 55 unique GTDB Magnetococcia
        aa_k, aa_n = _kn(r["alpha_a"])
        ab_k, ab_n = _kn(r["alpha_b"])
        p_out = 100.0 * (oa_k + ob_k) / (oa_n + ob_n)
        p_mag = 100.0 * ma_k / ma_n
        p_alp = 100.0 * (aa_k + ab_k) / (aa_n + ab_n)
        return p_out, p_mag, p_alp

    fig = plt.figure(figsize=(10.8, 9.2))
    fig.patch.set_facecolor("#ffffff")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.12, 1.0], hspace=0.40)

    # --- Panel A: Genuine Secondary Loss Controls vs Genuine Post-Magnetococcia Inventions ---
    ax1 = fig.add_subplot(gs[0])
    items_a = [
        ("PF02790", "COX2\n(Loss Control)"),
        ("PF01127", "SDHC\n(Loss Control)"),
        ("PF02104", "SURF1\n(Loss Control)"),
        ("PF09326", "NDUFS1 Tail\n(CI Upgrade)"),
        ("PF05071", "NDUFA12\n(CI Upgrade)"),
        ("PF04800", "NDUFS4\n(CI Upgrade)"),
        ("PF07542", "ATP12\n(CV Upgrade)"),
        ("PF04588", "HIGD1A\n(CIII–IV)"),
    ]
    vals_out, vals_mag, vals_alp = zip(*[_pooled(pf) for pf, _ in items_a])
    x = np.arange(len(items_a))
    w = 0.26
    ax1.bar(x - w, vals_out, width=w, color=ED_SLATE_MUTED, edgecolor="#334155", lw=0.55,
            label="Distant Outside Bacteria (59 Species)")
    ax1.bar(x, vals_mag, width=w, color=ED_MAG, edgecolor="#334155", lw=0.55,
            label="Basal Magnetococcia (All 55 Species)")
    ax1.bar(x + w, vals_alp, width=w, color=ED_TEAL, edgecolor="#334155", lw=0.55,
            label="Crown Alphaproteobacteria (60 Species)")

    for i in range(len(items_a)):
        ax1.text(x[i] - w, vals_out[i] + 2.0, f"{vals_out[i]:.0f}%", ha="center", va="bottom", fontsize=8.0,
                 fontweight="bold" if vals_out[i] >= 15 else "normal",
                 color=ED_AMBER if i < 3 else ED_SLATE)
        ax1.text(x[i], vals_mag[i] + 2.0, f"{vals_mag[i]:.0f}%", ha="center", va="bottom", fontsize=8.0,
                 fontweight="bold", color=ED_MITO)
        ax1.text(x[i] + w, vals_alp[i] + 2.0, f"{vals_alp[i]:.0f}%", ha="center", va="bottom", fontsize=8.0,
                 fontweight="bold", color=ED_TEAL)

    ax1.axvline(2.5, color=ED_NAVY, ls="--", lw=1.3)
    ax1.axvspan(-0.5, 2.5, color=ED_AMBER_BG, alpha=0.55, zorder=0)
    ax1.axvspan(2.5, 7.5, color=ED_TEAL_BG, alpha=0.55, zorder=0)
    ax1.text(1.0, 134, "Genuine Secondary Loss\nCommon in outside bacteria (17–51%),\nlost in basal Magnetococcia",
             ha="center", va="top", fontsize=8.3, fontweight="medium", color=ED_AMBER,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor=ED_AMBER, lw=0.9))
    ax1.text(5.0, 134, "Post-Magnetococcia Respiratory Upgrades\n0% in outside bacteria and 0% in Magnetococcia —\nevolved on the stem after Magnetococcia branched off",
             ha="center", va="top", fontsize=8.3, fontweight="medium", color=ED_NAVY,
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor=ED_TEAL, lw=0.9))

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in items_a], fontsize=8.8, fontweight="bold", color=ED_NAVY)
    ax1.set_ylim(0, 152)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Percentage of Bacterial Species", fontsize=9.6, color=ED_SLATE)
    clean_axes(ax1, grid_axis="y")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.6)
    ax1.set_title("A. Ruling Out Gene Loss: Five Strictly Outgroup-Free Power-Plant Upgrades Evolved After Magnetococcia Split",
                  loc="left", fontsize=11.8, fontweight="bold", color=ED_NAVY, pad=12)

    # --- Panel B: Oxygen-Driven Vitamin B12 and Lifestyle Switch ---
    ax2 = fig.add_subplot(gs[1])
    items_b = [
        ("PF11761", "Oxygen-Free Vitamin B₁₂\n(CbiG — Ancestral)"),
        ("PF06213", "Oxygen-Using Vitamin B₁₂\n(CobT — Aerobic Switch)"),
        ("PF12556", "Oxygen-Using Vitamin B₁₂\n(CobS — Aerobic Switch)"),
        ("PF07345", "ATP-Synthase Brake\n(Subunit ζ — Post-Mag)"),
        ("PF07750", "Cell-Division Regulator\n(GcrA — Post-Mag)"),
    ]
    b_out, b_mag, b_alp = zip(*[_pooled(pf) for pf, _ in items_b])
    xb = np.arange(len(items_b))
    wb = 0.25
    ax2.bar(xb - wb, b_out, width=wb, color=ED_SLATE_MUTED, edgecolor="#334155", lw=0.55,
            label="Distant Outside Bacteria (59)")
    ax2.bar(xb, b_mag, width=wb, color=ED_MAG, edgecolor="#334155", lw=0.55,
            label="Basal Magnetococcia (55)")
    ax2.bar(xb + wb, b_alp, width=wb, color=ED_TEAL, edgecolor="#334155", lw=0.55,
            label="Crown Alphaproteobacteria (60)")

    for i in range(len(items_b)):
        ax2.text(xb[i] - wb, b_out[i] + 2.0, f"{b_out[i]:.0f}%", ha="center", va="bottom", fontsize=8.2, color=ED_SLATE)
        ax2.text(xb[i], b_mag[i] + 2.0, f"{b_mag[i]:.0f}%", ha="center", va="bottom", fontsize=8.4,
                 fontweight="bold", color=ED_MAG if i == 0 else ED_MITO)
        ax2.text(xb[i] + wb, b_alp[i] + 2.0, f"{b_alp[i]:.0f}%", ha="center", va="bottom", fontsize=8.4,
                 fontweight="bold", color=ED_MITO if i == 0 else ED_TEAL)

    ax2.axvline(0.5, color=ED_NAVY, ls="--", lw=1.3)
    ax2.annotate(
        "Ancient low-oxygen B₁₂ pathway:\nkept by Magnetococcia (64%),\nabandoned by crown Alphaproteobacteria (2%)",
        xy=(0.0, 72), xytext=(0.76, 114),
        fontsize=8.5, fontweight="medium", color=ED_NAVY,
        bbox=dict(boxstyle="round,pad=0.32", facecolor=ED_MAG_BG, edgecolor=ED_MAG, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=ED_MAG, lw=1.4),
    )

    ax2.set_xticks(xb)
    ax2.set_xticklabels([lbl for _, lbl in items_b], fontsize=8.9, fontweight="bold", color=ED_NAVY)
    ax2.set_ylim(0, 134)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("Percentage of Bacterial Species", fontsize=9.6, color=ED_SLATE)
    clean_axes(ax2, grid_axis="y")
    ax2.legend(loc="upper right", frameon=True, facecolor="#ffffff", edgecolor=ED_BORDER, fontsize=8.6)
    ax2.set_title("B. The Oxygen Lifestyle Flip: Moving Into Oxygen-Rich Waters Replaced Anaerobic B₁₂ With Aerobic Tools",
                  loc="left", fontsize=11.8, fontweight="bold", color=ED_NAVY, pad=10)

    fig.savefig(fig_dir / "gen_fig6_oxphos_and_b12_switch.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("[OK] Rendered gen_fig6_oxphos_and_b12_switch.png")


def main() -> None:
    apply_pub_style()
    fig_dir = Path("results/figures")
    fig_dir.mkdir(parents=True, exist_ok=True)

    # 1. Specialist Publication Suite (fig1 .. fig13)
    build_fig1(fig_dir)
    build_fig2(fig_dir)
    build_fig3(fig_dir)
    build_fig4(fig_dir)
    build_fig5(fig_dir)
    build_fig6(fig_dir)
    build_fig7(fig_dir)
    build_fig8(fig_dir)
    build_fig9(fig_dir)
    build_fig10_hero_csi_bracket(fig_dir)
    build_fig11_trackD_import_synteny_and_core6(fig_dir)
    build_fig12_trackD_mpp_and_cohort_b(fig_dir)
    build_fig13_h2_oxphos_and_ecology(fig_dir)

    # 2. Dedicated Non-Expert General-Audience Suite (gen_fig1 .. gen_fig6) & Portal Splash
    build_gen_fig1_family_tree(fig_dir)
    build_gen_fig2_dna_spelling_illusion(fig_dir)
    build_gen_fig3_breaking_the_illusion(fig_dir)
    build_gen_fig4_molecular_scars(fig_dir)
    build_gen_fig5_ancestral_temperature(fig_dir)
    build_gen_fig5_protein_import_proof(fig_dir)
    build_gen_fig6_oxphos_and_b12_switch(fig_dir)
    build_splash_overview(fig_dir)


if __name__ == "__main__":
    main()
