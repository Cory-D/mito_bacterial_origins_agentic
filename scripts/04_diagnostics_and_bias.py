#!/usr/bin/env python3
"""
04_diagnostics_and_bias.py
==========================
Quantifies systematic phylogenetic error sources in the concatenated
mitochondria-Alphaproteobacteria supermatrix before tree inference:

  1. Per-taxon amino acid composition: GARP (GC-biased) vs. FYMINK (AT-biased)
     ratios, RCFV (Relative Composition Frequency Variability), and chi-square
     stationarity tests.
  2. Amino-acid composition PCA showing whether Mitochondria converge in
     sequence composition with Rickettsiales / Pelagibacterales / HIMB59.
  3. Per-site compositional heterogeneity scoring (following Martijn et al.
     2018) and generation of compositionally stripped alignments (10%–40%).
  4. Alphabet recoding (SR4 and Dayhoff-6) with before/after RCFV quantification.
  5. Per-gene compositional shift diagnostics comparing soluble vs.
     transmembrane markers.
  6. Publication-quality diagnostic figures saved to results/figures/.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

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
from scipy.stats import chi2_contingency

AA_ALPHABET = list("ACDEFGHIKLMNPQRSTVWY")
AA_TO_IDX = {aa: i for i, aa in enumerate(AA_ALPHABET)}
GARP_SET = set("GARP")
FYMINK_SET = set("FYMINK")

# Standard SR4 (Susko & Roger 2007) and Dayhoff-6 recoding schemes
SR4_MAP = {
    **{aa: "A" for aa in "AGNPST"},
    **{aa: "C" for aa in "CHWY"},
    **{aa: "G" for aa in "DEKQR"},
    **{aa: "T" for aa in "FILMV"},
}
DAYHOFF6_MAP = {
    **{aa: "0" for aa in "AGPST"},
    **{aa: "1" for aa in "DENQ"},
    **{aa: "2" for aa in "HKR"},
    **{aa: "3" for aa in "ILMV"},
    **{aa: "4" for aa in "FWY"},
    "C": "5",
}


def load_taxon_annotations() -> Dict[str, Dict[str, str]]:
    """Load taxonomic metadata for both prokaryotes and mitochondria."""
    meta: Dict[str, Dict[str, str]] = {}
    prok_df = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t")
    for _, r in prok_df.iterrows():
        clade = str(r["clade_tag"])
        grp = str(r["selection_group"])
        if grp.startswith("Outgroup"):
            plot_group = "Outgroups (Gamma/Zeta/MNWR01)"
        elif grp == "Magnetococcia":
            plot_group = "Magnetococcia"
        elif clade == "Iodidimonas":
            plot_group = "Iodidimonas"
        elif clade == "Rickettsiales":
            plot_group = "Rickettsiales"
        elif clade in ("Pelagibacterales", "HIMB59"):
            plot_group = "Pelagibacterales / HIMB59"
        elif clade in ("Holosporales", "Paracaedibacterales", "Caedimonadales"):
            plot_group = "Holosporales s.l."
        elif grp == "Alphaproteobacteria_uncultured":
            plot_group = "Uncultured Alpha orders"
        else:
            plot_group = "Other Alphaproteobacteria"
        meta[r["taxon_id"]] = {
            "domain_group": grp,
            "clade": clade,
            "plot_group": plot_group,
            "gc_pct": float(r["gc_percentage"]) if pd.notna(r["gc_percentage"]) else np.nan,
            "organism": str(r["ncbi_organism_name"]),
        }

    mito_df = pd.read_csv("data/selected_mitochondria.tsv", sep="\t")
    for _, r in mito_df.iterrows():
        plot_group = "Mitochondria (Jakobida)" if r["group"] == "Jakobida" else "Mitochondria (Other Euk.)"
        meta[r["taxon_id"]] = {
            "domain_group": "Mitochondria",
            "clade": str(r["group"]),
            "plot_group": plot_group,
            "gc_pct": np.nan,
            "organism": str(r["species"]),
        }
    return meta


def compute_aa_matrix(records: List[SeqRecord]) -> Tuple[np.ndarray, np.ndarray]:
    """Return counts (ntaxa x 20) and frequencies (ntaxa x 20) of standard AAs."""
    counts = np.zeros((len(records), 20), dtype=np.float64)
    for i, rec in enumerate(records):
        for ch in str(rec.seq).upper():
            idx = AA_TO_IDX.get(ch)
            if idx is not None:
                counts[i, idx] += 1.0
    totals = counts.sum(axis=1, keepdims=True)
    freqs = np.divide(counts, np.where(totals > 0, totals, 1.0))
    return counts, freqs


def compute_rcfv(freqs: np.ndarray) -> Tuple[np.ndarray, float]:
    """Compute per-taxon and global RCFV (Zhong et al. 2011)."""
    mean_f = freqs.mean(axis=0, keepdims=True)
    # Per-taxon RCFV = sum_j |f_ij - mean_j| / n_taxa (normalized per taxon as sum |f_ij - mean_j| / 20)
    per_taxon_l1 = np.abs(freqs - mean_f).sum(axis=1) / 2.0  # Total variation distance [0, 1]
    global_rcfv = float(np.abs(freqs - mean_f).sum() / (freqs.shape[0]))
    return per_taxon_l1, global_rcfv


def recode_alignment(records: List[SeqRecord], cmap: Dict[str, str], out_path: Path, is_dna: bool = False) -> float:
    """Recode amino acid alignment into reduced alphabet and return global RCFV."""
    out_recs = []
    states = sorted(set(cmap.values()))
    st_idx = {s: i for i, s in enumerate(states)}
    counts = np.zeros((len(records), len(states)), dtype=np.float64)

    for i, rec in enumerate(records):
        new_chars = []
        for ch in str(rec.seq).upper():
            mapped = cmap.get(ch, "-")
            new_chars.append(mapped)
            if mapped in st_idx:
                counts[i, st_idx[mapped]] += 1.0
        out_recs.append(SeqRecord(Seq("".join(new_chars)), id=rec.id, description=""))

    SeqIO.write(out_recs, out_path, "fasta")
    totals = counts.sum(axis=1, keepdims=True)
    freqs = np.divide(counts, np.where(totals > 0, totals, 1.0))
    mean_f = freqs.mean(axis=0, keepdims=True)
    return float(np.abs(freqs - mean_f).sum() / freqs.shape[0])


def score_site_compositional_heterogeneity(
    records: List[SeqRecord],
    taxon_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Score each alignment site for compositional heterogeneity (following
    Martijn et al. 2018): quantifies how strongly each column's amino-acid
    distribution differs between AT-rich taxa (bottom quartile GARP/FYMINK,
    including Mitochondria/Rickettsiales/SAR11) vs. GC-rich taxa (top half
    GARP/FYMINK).
    """
    seq_arr = np.array([list(str(r.seq).upper()) for r in records])
    ntaxa, nsites = seq_arr.shape

    gf_vals = taxon_df.set_index("taxon_id")["garp_fymink_ratio"]
    ratios = np.array([gf_vals.loc[r.id] for r in records])
    q_low = np.quantile(ratios, 0.30)
    q_high = np.quantile(ratios, 0.50)
    at_mask = ratios <= q_low
    gc_mask = ratios >= q_high

    garp_arr = np.isin(seq_arr, list(GARP_SET))
    fymink_arr = np.isin(seq_arr, list(FYMINK_SET))
    valid_arr = np.isin(seq_arr, AA_ALPHABET)

    rows = []
    for s in range(nsites):
        col = seq_arr[:, s]
        # 1. Difference in (GARP - FYMINK) frequency between GC-rich and AT-rich clades
        v_at = valid_arr[at_mask, s].sum()
        v_gc = valid_arr[gc_mask, s].sum()
        if v_at < 3 or v_gc < 5:
            chi_stat = 0.0
            gf_shift = 0.0
            n_states = 0
        else:
            # 20-state L1/chi-square divergence between AT-rich and GC-rich groups at site s
            c_at = np.array([np.sum(col[at_mask] == aa) for aa in AA_ALPHABET], dtype=float)
            c_gc = np.array([np.sum(col[gc_mask] == aa) for aa in AA_ALPHABET], dtype=float)
            f_at = c_at / v_at
            f_gc = c_gc / v_gc
            # Normalized chi-square-like heterogeneity score across the 20 states
            p_pool = (c_at + c_gc) / (v_at + v_gc)
            nz = p_pool > 0
            chi_stat = float(np.sum(((f_at[nz] - f_gc[nz]) ** 2) / p_pool[nz]))
            gf_at = (garp_arr[at_mask, s].sum() - fymink_arr[at_mask, s].sum()) / v_at
            gf_gc = (garp_arr[gc_mask, s].sum() - fymink_arr[gc_mask, s].sum()) / v_gc
            gf_shift = float(abs(gf_gc - gf_at))
            n_states = int(nz.sum())

        gap_frac = 1.0 - (valid_arr[:, s].sum() / ntaxa)
        rows.append(
            {
                "site_1idx": s + 1,
                "comp_het_score": chi_stat,
                "garp_fymink_shift": gf_shift,
                "n_aa_states": n_states,
                "gap_fraction": round(gap_frac, 4),
            }
        )
    return pd.DataFrame(rows)


def write_stripped_alignments(
    records: List[SeqRecord],
    site_df: pd.DataFrame,
    fractions: List[float],
    out_dir: Path,
) -> None:
    """Remove top X% most compositionally heterogeneous sites."""
    nsites = len(site_df)
    order = np.argsort(site_df["comp_het_score"].values)[::-1]  # worst first
    seq_strs = [str(r.seq) for r in records]
    ids = [r.id for r in records]

    for frac in fractions:
        n_drop = int(round(nsites * frac))
        drop_set = set(order[:n_drop].tolist())
        keep_idx = [i for i in range(nsites) if i not in drop_set]
        pct = int(round(frac * 100))
        out_p = out_dir / f"supermatrix_comp_strip_{pct}pct.faa"
        out_recs = [
            SeqRecord(Seq("".join(s[i] for i in keep_idx)), id=tid, description="")
            for tid, s in zip(ids, seq_strs)
        ]
        SeqIO.write(out_recs, out_p, "fasta")
        print(f"  [STRIP] Removed top {pct:2d}% comp-het sites -> {out_p} ({len(keep_idx)} aa retained)")


def make_figures(
    taxon_df: pd.DataFrame,
    freqs: np.ndarray,
    gene_df: pd.DataFrame,
    fig_dir: Path,
) -> None:
    """Generate publication-quality diagnostic figures."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="notebook")

    palette = {
        "Mitochondria (Jakobida)": "#d62728",
        "Mitochondria (Other Euk.)": "#ff7f0e",
        "Rickettsiales": "#9467bd",
        "Pelagibacterales / HIMB59": "#e377c2",
        "Holosporales s.l.": "#8c564b",
        "Iodidimonas": "#17becf",
        "Magnetococcia": "#2ca02c",
        "Uncultured Alpha orders": "#bcbd22",
        "Other Alphaproteobacteria": "#1f77b4",
        "Outgroups (Gamma/Zeta/MNWR01)": "#7f7f7f",
    }

    # --- FIGURE 1: Compositional Landscape (PCA + GARP/FYMINK Boxplot) ---
    X = freqs - freqs.mean(axis=0, keepdims=True)
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    var_exp = (s ** 2) / np.sum(s ** 2) * 100.0
    pc1, pc2 = u[:, 0] * s[0], u[:, 1] * s[1]
    taxon_df = taxon_df.copy()
    taxon_df["PC1"] = pc1
    taxon_df["PC2"] = pc2

    fig, axes = plt.subplots(1, 2, figsize=(16, 6.8), gridspec_kw={"width_ratios": [1.15, 1.0]})

    ax = axes[0]
    order_groups = list(palette.keys())
    for grp in order_groups:
        sub = taxon_df[taxon_df["plot_group"] == grp]
        if len(sub) == 0:
            continue
        marker = "D" if grp.startswith("Mito") else ("*" if grp == "Iodidimonas" else ("s" if grp == "Magnetococcia" else "o"))
        size = 95 if marker in ("D", "*", "s") else 55
        ax.scatter(
            sub["PC1"], sub["PC2"],
            label=f"{grp} (n={len(sub)})",
            color=palette[grp], marker=marker, s=size, alpha=0.88, edgecolor="black", linewidth=0.45,
        )
    ax.set_xlabel(f"Amino-Acid Composition PC1 ({var_exp[0]:.1f}% variance — GC/AT axis)", fontsize=11)
    ax.set_ylabel(f"Amino-Acid Composition PC2 ({var_exp[1]:.1f}% variance)", fontsize=11)
    ax.set_title("A. Convergent AA Composition (Why Stationary Models Misplace Mitochondria)", fontsize=12, fontweight="bold")
    ax.legend(loc="best", fontsize=8.5, frameon=True, framealpha=0.92)

    ax2 = axes[1]
    grp_order = (
        taxon_df.groupby("plot_group")["garp_fymink_ratio"]
        .median()
        .sort_values()
        .index.tolist()
    )
    sns.boxplot(
        data=taxon_df, y="plot_group", x="garp_fymink_ratio",
        order=grp_order, palette=palette, hue="plot_group", legend=False,
        fliersize=0, width=0.62, ax=ax2, boxprops={"alpha": 0.72},
    )
    sns.stripplot(
        data=taxon_df, y="plot_group", x="garp_fymink_ratio",
        order=grp_order, color="black", size=3.5, alpha=0.55, jitter=0.18, ax=ax2,
    )
    ax2.axvline(1.0, color="gray", linestyle="--", linewidth=1.0, alpha=0.7)
    ax2.set_xlabel("GARP / FYMINK Ratio  (← AT-rich / FYMINK  |  GC-rich / GARP →)", fontsize=11)
    ax2.set_ylabel("")
    ax2.set_title("B. Lineage-Specific Compositional Bias Across Clades", fontsize=12, fontweight="bold")

    plt.tight_layout()
    fig.savefig(fig_dir / "fig1_compositional_landscape.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # --- FIGURE 2: Per-Gene Biophysical Bias & Alignment Retention ---
    if len(gene_df) > 0:
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.2))
        cat_palette = {
            "ribosomal": "#1f77b4",
            "respiratory_soluble": "#2ca02c",
            "respiratory_transmembrane": "#d62728",
            "transcription": "#9467bd",
            "secretion": "#ff7f0e",
        }
        gdf_sorted = gene_df.sort_values("gf_ratio_delta_alpha_minus_mito", ascending=False)
        ax = axes[0]
        sns.barplot(
            data=gdf_sorted, x="gf_ratio_delta_alpha_minus_mito", y="marker",
            hue="category", palette=cat_palette, dodge=False, ax=ax,
        )
        ax.set_xlabel("GARP/FYMINK Shift (Non-AT Alphaproteobacteria − Mitochondria)", fontsize=10.5)
        ax.set_ylabel("Core Marker Gene", fontsize=10.5)
        ax.set_title("A. Per-Gene Compositional Divergence by Protein Compartment", fontsize=11.5, fontweight="bold")
        ax.legend(title="Category", fontsize=8.5, loc="lower right")

        ax2 = axes[1]
        sns.scatterplot(
            data=gene_df, x="bmge_len", y="mean_mito_garp_fymink",
            hue="category", size="n_clean", sizes=(45, 220),
            palette=cat_palette, ax=ax2, edgecolor="black", alpha=0.88,
        )
        for _, row in gene_df.iterrows():
            ax2.annotate(row["marker"], (row["bmge_len"] + 3, row["mean_mito_garp_fymink"]), fontsize=7.5, alpha=0.85)
        ax2.set_xlabel("BMGE-Trimmed Alignment Length (aa)", fontsize=10.5)
        ax2.set_ylabel("Mean Mitochondrial GARP/FYMINK Ratio", fontsize=10.5)
        ax2.set_title("B. Mitochondrial AT-Bias vs. Marker Length", fontsize=11.5, fontweight="bold")
        ax2.legend(fontsize=8, loc="upper right")

        plt.tight_layout()
        fig.savefig(fig_dir / "fig2_gene_biophysics_and_qc.png", dpi=220, bbox_inches="tight")
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run compositional heterogeneity, saturation, and recoding diagnostics.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    diag_dir = Path("results/diagnostics")
    fig_dir = Path("results/figures")
    trim_dir = Path("data/trimmed")
    diag_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    super_faa = trim_dir / "supermatrix_bmge.faa"
    records = list(SeqIO.parse(super_faa, "fasta"))
    meta = load_taxon_annotations()

    counts, freqs = compute_aa_matrix(records)
    per_taxon_tv, global_rcfv = compute_rcfv(freqs)
    global_counts = counts.sum(axis=0)

    garp_idx = [AA_TO_IDX[a] for a in GARP_SET]
    fymink_idx = [AA_TO_IDX[a] for a in FYMINK_SET]

    rows = []
    for i, rec in enumerate(records):
        tid = rec.id
        m = meta.get(tid, {"domain_group": "unknown", "clade": "unknown", "plot_group": "unknown", "gc_pct": np.nan, "organism": tid})
        tot = counts[i].sum()
        garp_f = freqs[i, garp_idx].sum()
        fymink_f = freqs[i, fymink_idx].sum()
        gf_ratio = garp_f / fymink_f if fymink_f > 0 else np.nan
        # Chi-square test comparing taxon's AA counts vs rest of alignment
        other = global_counts - counts[i]
        table = np.vstack([counts[i], other])
        nz_cols = table.sum(axis=0) > 0
        chi2, pval, _, _ = chi2_contingency(table[:, nz_cols])
        gap_pct = (1.0 - tot / len(rec.seq)) * 100.0
        rows.append(
            {
                "taxon_id": tid,
                "organism": m["organism"],
                "plot_group": m["plot_group"],
                "clade": m["clade"],
                "genome_gc_pct": m["gc_pct"],
                "non_gap_aa": int(tot),
                "missing_pct": round(gap_pct, 2),
                "garp_freq": round(float(garp_f), 4),
                "fymink_freq": round(float(fymink_f), 4),
                "garp_fymink_ratio": round(float(gf_ratio), 4),
                "comp_tv_from_mean": round(float(per_taxon_tv[i]), 4),
                "chi2_stat": round(float(chi2), 2),
                "chi2_pval": float(pval),
                "fails_stationarity_p001": bool(pval < 0.001),
            }
        )

    taxon_df = pd.DataFrame(rows)
    taxon_df.to_csv(diag_dir / "taxon_compositional_stats.tsv", sep="\t", index=False)

    n_fail = taxon_df["fails_stationarity_p001"].sum()
    print(f"[DIAG] Global AA RCFV = {global_rcfv:.4f} | Taxa failing chi2 stationarity (p<0.001): {n_fail}/{len(taxon_df)} ({n_fail/len(taxon_df)*100:.1f}%)")
    print("\n=== Mean GARP/FYMINK Ratio by Clade ===")
    print(
        taxon_df.groupby("plot_group")[["garp_fymink_ratio", "comp_tv_from_mean", "fails_stationarity_p001"]]
        .agg({"garp_fymink_ratio": "mean", "comp_tv_from_mean": "mean", "fails_stationarity_p001": "mean"})
        .sort_values("garp_fymink_ratio")
        .round(3)
        .to_string()
    )

    # Site-level compositional heterogeneity & stripped alignments
    site_df = score_site_compositional_heterogeneity(records, taxon_df)
    site_df.to_csv(diag_dir / "site_compositional_scores.tsv", sep="\t", index=False)
    strip_fracs = [float(x) for x in cfg["phylogenetics"]["site_stripping_fractions"]]
    write_stripped_alignments(records, site_df, strip_fracs, trim_dir)

    # Alphabet recoding (SR4 and Dayhoff-6)
    sr4_rcfv = recode_alignment(records, SR4_MAP, trim_dir / "supermatrix_sr4.faa", is_dna=True)
    day6_rcfv = recode_alignment(records, DAYHOFF6_MAP, trim_dir / "supermatrix_dayhoff6.faa", is_dna=False)
    print(f"[RECODE] Global RCFV: AA20={global_rcfv:.4f} -> Dayhoff-6={day6_rcfv:.4f} -> SR4={sr4_rcfv:.4f}")

    # Per-gene compositional bias table
    qc_df = pd.read_csv("results/qc/marker_qc_summary.tsv", sep="\t")
    kept_qc = qc_df[qc_df["passed_qc"]].copy()
    gene_rows = []
    for _, row in kept_qc.iterrows():
        mk = row["marker"]
        bf = trim_dir / "bmge" / f"{mk}.bmge.faa"
        if not bf.exists():
            continue
        grecs = list(SeqIO.parse(bf, "fasta"))
        _, gfreqs = compute_aa_matrix(grecs)
        mito_gf, alpha_gc_gf = [], []
        for idx, r in enumerate(grecs):
            g_f = gfreqs[idx, garp_idx].sum()
            f_f = gfreqs[idx, fymink_idx].sum()
            if f_f <= 0:
                continue
            ratio = g_f / f_f
            pg = meta.get(r.id, {}).get("plot_group", "")
            if r.id.startswith("MIT_"):
                mito_gf.append(ratio)
            elif pg in ("Other Alphaproteobacteria", "Magnetococcia", "Iodidimonas"):
                alpha_gc_gf.append(ratio)
        if mito_gf and alpha_gc_gf:
            gene_rows.append(
                {
                    "marker": mk,
                    "category": row["category"],
                    "complex": row["complex"],
                    "n_clean": int(row["n_clean"]),
                    "bmge_len": int(row["bmge_len"]),
                    "mean_mito_garp_fymink": round(float(np.mean(mito_gf)), 4),
                    "mean_gc_alpha_garp_fymink": round(float(np.mean(alpha_gc_gf)), 4),
                    "gf_ratio_delta_alpha_minus_mito": round(float(np.mean(alpha_gc_gf) - np.mean(mito_gf)), 4),
                }
            )
    gene_df = pd.DataFrame(gene_rows)
    gene_df.to_csv(diag_dir / "gene_compositional_stats.tsv", sep="\t", index=False)

    make_figures(taxon_df, freqs, gene_df, fig_dir)
    print(f"[OK] Saved diagnostic tables to {diag_dir} and figures to {fig_dir}")


if __name__ == "__main__":
    main()
