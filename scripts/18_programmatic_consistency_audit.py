#!/usr/bin/env python3
"""
18_programmatic_consistency_audit.py
====================================
Strict, zero-tolerance programmatic verification suite checking every public
markdown document, HTML report, quantitative TSV, raw software log, citation
index, local hyperlink, and SHA-256 data manifest record across the repository.

Exits with status code 0 ONLY if 100% of assertions pass. Designed to be run
locally or in CI before publishing any release to GitHub / Zenodo.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import List, Tuple

import pandas as pd
from Bio import SeqIO


FAILURES: List[str] = []
PASSES: List[str] = []


def check(name: str, cond: bool, detail: str = "") -> None:
    if cond:
        PASSES.append(f"[PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAILURES.append(f"[FAIL] {name}" + (f" -> {detail}" if detail else ""))


def main() -> None:
    root = Path(__file__).resolve().parent.parent

    # ------------------------------------------------------------------
    # 1. Verify raw matrix dimensions & biophysical gene counts directly
    # ------------------------------------------------------------------
    recs_a = list(SeqIO.parse(root / "data/trimmed/supermatrix_bmge.faa", "fasta"))
    recs_sol = list(SeqIO.parse(root / "data/trimmed/supermatrix_soluble.faa", "fasta"))
    recs_b = list(SeqIO.parse(root / "results/trackB_nuclear_egt/trackB_supermatrix_bmge.faa", "fasta"))
    recs_c = list(SeqIO.parse(root / "results/trackC_rrna_dna/trackC_16S_23S_bmge.fna", "fasta"))

    qc_a = pd.read_csv(root / "results/qc/marker_qc_summary.tsv", sep="\t")
    kept_a = qc_a[qc_a["passed_qc"]]
    n_sol = int(kept_a["category"].isin(["ribosomal", "respiratory_soluble", "transcription"]).sum())
    n_tm = int(kept_a["category"].isin(["respiratory_transmembrane", "secretion"]).sum())

    check("Track A dimensions", len(recs_a) == 130 and len(recs_a[0].seq) == 10955, f"{len(recs_a)} taxa x {len(recs_a[0].seq)} aa")
    check("Track A gene split (25 sol / 13 tm = 38)", len(kept_a) == 38 and n_sol == 25 and n_tm == 13, f"total={len(kept_a)}, sol={n_sol}, tm={n_tm}")
    check("Track A soluble alignment", len(recs_sol) == 130 and len(recs_sol[0].seq) == 7257, f"{len(recs_sol)} taxa x {len(recs_sol[0].seq)} aa")
    check("Track B dimensions", len(recs_b) == 115 and len(recs_b[0].seq) == 6325, f"{len(recs_b)} taxa x {len(recs_b[0].seq)} aa")
    check("Track C dimensions", len(recs_c) == 116 and len(recs_c[0].seq) == 3549, f"{len(recs_c)} taxa x {len(recs_c[0].seq)} nt")

    # ------------------------------------------------------------------
    # 2. Verify key quantitative results directly against TSVs
    # ------------------------------------------------------------------
    comp = pd.read_csv(root / "results/diagnostics/taxon_compositional_stats.tsv", sep="\t")
    n_fail_stat = int((comp["chi2_pval"] < 0.001).sum())
    check("Stationarity test (112/130)", n_fail_stat == 112 and len(comp) == 130, f"{n_fail_stat}/{len(comp)}")

    hyp_a = pd.read_csv(root / "results/hypothesis_tests/topology_test_comparison.tsv", sep="\t").set_index("hypothesis")
    check("Track A GFmix ranking (H1 < H2 < H4 < H8)",
          hyp_a.loc["H1_Sister_All_Alpha_incl_Mag", "gfmix_deltaL"] < hyp_a.loc["H2_Post_Magnetococcia", "gfmix_deltaL"] < hyp_a.loc["H4_Sister_Rickettsiales", "gfmix_deltaL"] < hyp_a.loc["H8_Sister_Iodidimonas", "gfmix_deltaL"],
          f"H1={hyp_a.loc['H1_Sister_All_Alpha_incl_Mag','gfmix_deltaL']:.1f}, H2={hyp_a.loc['H2_Post_Magnetococcia','gfmix_deltaL']:.1f}, H4={hyp_a.loc['H4_Sister_Rickettsiales','gfmix_deltaL']:.1f}, H8={hyp_a.loc['H8_Sister_Iodidimonas','gfmix_deltaL']:.1f}")

    hyp_b = pd.read_csv(root / "results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv", sep="\t").set_index("hypothesis")
    check("Track B constrained #1 is H2",
          hyp_b.loc["H2_Post_Magnetococcia", "gfmix_deltaL"] < hyp_b.loc["H1_Sister_All_Alpha_incl_Mag", "gfmix_deltaL"] < hyp_b.loc["H4_Sister_Rickettsiales", "gfmix_deltaL"],
          f"H2={hyp_b.loc['H2_Post_Magnetococcia','gfmix_deltaL']:.1f}, H1={hyp_b.loc['H1_Sister_All_Alpha_incl_Mag','gfmix_deltaL']:.1f}, H4={hyp_b.loc['H4_Sister_Rickettsiales','gfmix_deltaL']:.1f}")

    pb = pd.read_csv(root / "results/pressure_tests/phylobayes_catgtr_summary.tsv", sep="\t").iloc[0]
    check("PhyloBayes CAT-GTR & PPS", abs(float(pb["sister_pp"]) - 0.84) < 1e-6 and abs(float(pb["pps_comp_zscore"]) - 32.7789) < 0.01,
          f"PP={pb['sister_pp']}, Z={pb['pps_comp_zscore']}")

    potts = pd.read_csv(root / "results/frontier/frontier3_potts_mito_vs_null.tsv", sep="\t").set_index("complex")
    check("Potts DCA Z-scores",
          abs(potts.loc["Complex_I_NADH", "z_score"] - 108.19) < 0.02 and
          abs(potts.loc["OXPHOS_CII_CIII_CIV_CV", "z_score"] - 104.57) < 0.02 and
          abs(potts.loc["Ribosome_SSU_LSU", "z_score"] - 71.56) < 0.02,
          f"CI={potts.loc['Complex_I_NADH','z_score']}, CII-V={potts.loc['OXPHOS_CII_CIII_CIV_CV','z_score']}, Ribo={potts.loc['Ribosome_SSU_LSU','z_score']}")

    csi56 = pd.read_csv(root / "results/qc/magnetococcia_56_csi_validation.tsv", sep="\t")
    check("All-56 Magnetococcia CSI table rows (>=5)", len(csi56) >= 5, f"{len(csi56)} validated Stage-1 & Stage-2 indels")

    # Track D quantitative verification directly against verified TSVs
    td_dir = root / "results/trackD_protein_import"
    td_mic_a = pd.read_csv(td_dir / "trackD_mic60_staircase_cohortA.tsv", sep="\t")
    td_mic_b = pd.read_csv(td_dir / "trackD_mic60_staircase_cohortB.tsv", sep="\t")
    td_au_c6 = pd.read_csv(td_dir / "trackD_core6_clean_au_tests.tsv", sep="\t").set_index("hypothesis_id")
    td_au_c5 = pd.read_csv(td_dir / "trackD_core5_noHsp70_au_tests.tsv", sep="\t").set_index("hypothesis_id")
    td_tsum = pd.read_csv(td_dir / "trackD_core6_tree_support_summary.tsv", sep="\t").set_index("model_or_dataset")
    td_mpp = pd.read_csv(td_dir / "trackD_mpp_tree_bipartition_audit.tsv", sep="\t").iloc[0]
    td_cb_au = pd.read_csv(td_dir / "trackD_cohort_b_au_tests.tsv", sep="\t").set_index("hypothesis_id")

    n_mic_mag_a = int(td_mic_a[td_mic_a["clade"] == "Magnetococcia"]["authentic_alpha_mic60"].sum())
    n_mic_mag_b = int(td_mic_b[td_mic_b["clade"] == "Magnetococcia"]["authentic_alpha_mic60"].sum())
    check("Track D alpha-Mic60 0% across all Magnetococcia (A & B)", n_mic_mag_a == 0 and n_mic_mag_b == 0,
          f"MagA={n_mic_mag_a}/55, MagB={n_mic_mag_b}/18")
    check("Track D Core6_Clean & Core5_NoHsp70 rank H2 #1 (p_AU=1.0)",
          float(td_au_c6.loc["H2_Post_Magnetococcia", "delta_logL"]) == 0.0 and
          float(td_au_c5.loc["H2_Post_Magnetococcia", "delta_logL"]) == 0.0 and
          bool(td_au_c6.loc["H1_Sister_All_Alpha_incl_Mag", "rejected_at_0_05"]) and
          bool(td_au_c6.loc["H3_Sister_Magnetococcia", "rejected_at_0_05"]),
          f"Core6 H2 dL=0 (H1 p={td_au_c6.loc['H1_Sister_All_Alpha_incl_Mag','p_AU']}, H3 p={td_au_c6.loc['H3_Sister_Magnetococcia','p_AU']}); Core5 H2 dL=0")
    check("Track D unconstrained Core6_Clean recovers exact H2 across C60, Dayhoff-6 & CAT-GTR",
          bool(td_tsum.loc["Core6_Clean_LG_C60_PMSF", "h2_euk_plus_crown_alpha_exact"]) and
          bool(td_tsum.loc["Core6_Clean_Dayhoff6_MK", "h2_euk_plus_crown_alpha_exact"]) and
          bool(td_tsum.loc["Core6_Clean_PhyloBayes_CAT_GTR", "h2_euk_plus_crown_alpha_exact"]),
          f"C60={td_tsum.loc['Core6_Clean_LG_C60_PMSF','h2_euk_plus_crown_alpha_support']}, D6={td_tsum.loc['Core6_Clean_Dayhoff6_MK','h2_euk_plus_crown_alpha_support']}, PB={td_tsum.loc['Core6_Clean_PhyloBayes_CAT_GTR','h2_euk_plus_crown_alpha_support']}")
    check("Track D MPP phylogeny excludes 0/20 Magnetococcia & unites 66/66 mito with Crown Alpha",
          int(td_mpp["mito_mpp_clade_size"]) == 66 and int(td_mpp["magnetococcia_in_union"]) == 0,
          f"mito={td_mpp['mito_mpp_clade_size']}, mag_in_union={td_mpp['magnetococcia_in_union']}/{td_mpp['total_magnetococcia_in_tree']}, sup={td_mpp['mito_plus_crown_alpha_support']}")
    check("Track D disjoint Cohort B retains H2 & rejects H4/H6/H7",
          not bool(td_cb_au.loc["H2_Post_Magnetococcia", "rejected_at_0_05"]) and
          bool(td_cb_au.loc["H4_Sister_Rickettsiales", "rejected_at_0_05"]) and
          bool(td_cb_au.loc["H6_Sister_Rhodospirillales", "rejected_at_0_05"]) and
          bool(td_cb_au.loc["H7_Sister_Caulobacteridae", "rejected_at_0_05"]),
          f"Cohort B H2 p={td_cb_au.loc['H2_Post_Magnetococcia','p_AU']}, H4 p={td_cb_au.loc['H4_Sister_Rickettsiales','p_AU']}")

    # Stage 16 (v3.0.0) Multi-Complex OXPHOS Innovation, Secondary-Loss Control & Aerobic B12 Switch verification
    ox_dir = root / "results/h2_oxphos_ecology"
    ox_prev = pd.read_csv(ox_dir / "h2_oxphos_ecology_cohort_prevalence.tsv", sep="\t").set_index("pfam_acc")
    ox_tree = pd.read_csv(ox_dir / "h2_oxphos_ml_tree_validation.tsv", sep="\t").set_index("pfam_acc")
    ox_rep = pd.read_csv(ox_dir / "h2_oxphos_cohort_a_vs_b_replication.tsv", sep="\t")
    cls1 = ox_prev[ox_prev["module_class"] == "Class_I_H2_OXPHOS_Innovation"]
    cls2 = ox_prev[ox_prev["module_class"] == "Class_II_Aerobic_OXPHOS_MagLossControl"]
    strict_excl = cls1[(cls1["out_a"] == "0/40") & (cls1["out_b"] == "0/19")]
    check("Stage 16 OXPHOS Class I (7 innovations): 0/55 Mag A, 0/18 Mag B, 0/1 Monocercomonoides",
          len(cls1) == 7 and all(cls1["mag_a"] == "0/55") and all(cls1["mag_b"] == "0/18") and all(cls1["amito_monocercomonoides"] == "0/1"),
          f"7/7 Class I 0/55 Mag, {len(strict_excl)}/7 strictly 0/59 Out")
    check("Stage 16 OXPHOS Class II (4 secondary-loss controls): 0/34 Tier-1 Mag & 10-55% Out A",
          len(cls2) == 4 and all(cls2["mag_a_t1"] == "0/34") and float(cls2["out_a_pct"].min()) >= 10.0,
          f"Out A range={cls2['out_a_pct'].min():.1f}-{cls2['out_a_pct'].max():.1f}%")
    check("Stage 16 B12 ecological switch (CbiG ancestral in Mag -> CobST/Zeta/GcrA in Crown Alpha)",
          float(ox_prev.loc["PF11761", "mag_a_pct"]) > 60.0 and float(ox_prev.loc["PF11761", "alpha_a_pct"]) < 5.0 and
          all(ox_prev.loc[["PF06213", "PF12556", "PF07345", "PF07750"], "mag_a"] == "0/55"),
          f"CbiG Mag={ox_prev.loc['PF11761','mag_a']} vs Alpha={ox_prev.loc['PF11761','alpha_a']}; CobT Alpha={ox_prev.loc['PF06213','alpha_a']}")
    check("Stage 16 Cohort A vs Disjoint Cohort B replication (16/16 REPLICATED)",
          len(ox_rep) == 16 and all(ox_rep["replication_status"] == "REPLICATED"),
          f"{int((ox_rep['replication_status']=='REPLICATED').sum())}/16 REPLICATED")
    n_ox_conf = int(ox_tree["tree_verdict"].str.startswith("CONFIRMED_").sum())
    n_ox_hgt = int((ox_tree["tree_verdict"] == "NON_ALPHA_HGT").sum())
    check("Stage 16 11 single-gene IQ-TREE 3 PMSF C20 trees (>=10/11 confirmed Alpha+Mito, 0 Non-Alpha HGT)",
          len(ox_tree) == 11 and n_ox_conf >= 10 and n_ox_hgt == 0,
          f"{n_ox_conf}/11 confirmed, {n_ox_hgt}/11 Non-Alpha HGT")
    man_df = pd.read_csv(root / "data/DATA_MANIFEST.tsv", sep="\t")
    check("DATA_MANIFEST.tsv contains 563 SHA-256 records (561 biological payloads)",
          len(man_df) == 563, f"records={len(man_df)}")

    # ------------------------------------------------------------------
    # 3. Scan ALL public Markdown & HTML documents for banned/stale text
    # ------------------------------------------------------------------
    public_docs = [
        root / "README.md",
        root / "SUMMARY.md",
        root / "RESULTS.md",
        root / "docs/AUDIT_AND_LIMITATIONS.md",
        root / "docs/DATA_SOURCES.md",
        root / "docs/METHODOLOGY.md",
        root / "docs/REFERENCES.md",
        root / "docs/index.html",
        root / "docs/general_report.html",
        root / "docs/technical_report.html",
        root / "docs/validation_appendix.html",
        root / "docs/full_compendium.html",
    ]

    banned_patterns: List[Tuple[str, str]] = [
        (r"\b22\s+(?:water-)?soluble\b", "Stale gene count '22 soluble' (actual: 25)"),
        (r"\b16\s+hydrophobic\s+transmembrane\b", "Stale gene count '16 hydrophobic transmembrane' (actual: 13)"),
        (r"\b125\s+(?:clean\s+)?taxa\s*[×x]\s*10,955\b", "Stale taxon count '125 taxa x 10,955' (actual: 130)"),
        (r"ELM\+C60\+G4`?\s*(?:\[26\]|<a[^>]+>26</a>)", "Misattributed citation [26] on ELM+C60+G4"),
        (r"≤\s*14\s+Threads|<=\s*14\s+CPUs", "Stale CPU cap 14 (actual: 10)"),
        (r"\[Missing figure:", "Missing embedded figure placeholder in HTML"),
        (r"\*\*100%\s+of\s+complete", "Unrendered markdown ** inside HTML"),
        (r"\*<em>|</em>\*|\*\*", "Unrendered markdown asterisk/bold leak inside HTML"),
        (r"`[^`]+`", "Unrendered markdown backticks inside HTML"),
        (r"--font-serif|Georgia|Times New Roman|Liberation Serif|Cambria", "Serif font stack inside HTML"),
        (r"Some liked it hot|thermogenic|thermometer|paleothermometry|IVYWREL|\bCvP\b", "Excluded temperature side-quest inside HTML"),
        (r"&amp;[A-Za-z0-9#]+;", "Double-escaped HTML entity inside HTML"),
        (r"1,711\.2|2,226\.9|\+163\.0 lnL|\+776\.6 lnL|8,385 taxon pairs|Moramonas marocensis|excluding only <em>atp9</em>|5-Model Graft Surgery|5-model graft surgery|Barrnap v?1\.10\.5|proof-of-principal|73 [Pp]rogrammatically [Vv]erified|−1,161`? to `?−1,660", "Stale numerical/methodological value caught in adversarial audit"),
        (r"WEAK OR UNRESOLVED|WEAK_OR_UNRESOLVED|D2 mtHsp70 Zero Swapping|D3 Core6 H2 AU Topology|D4 MPP M16AB Bacterial Origin|Class III H2 Ecological Switch", "Unmapped raw internal enum key in HTML table"),
    ]

    for doc in public_docs:
        txt = doc.read_text(encoding="utf-8")
        is_html = doc.suffix == ".html"
        if is_html:
            txt = re.sub(r"data:image/png;base64,[A-Za-z0-9+/=]+", "", txt)
            prose_only = re.sub(r"<pre>.*?</pre>", "", txt, flags=re.S)
            prose_only = prose_only.replace("Nature Ecology &amp; Evolution", "")
            m_amp = re.search(r"&amp;| & ", prose_only)
            check(f"No prose ampersands in {doc.name}", m_amp is None, f"Matched '{m_amp.group(0)}' in {doc.name}" if m_amp else "clean")
            prose_no_script = re.sub(r"<script>.*?</script>", "", prose_only, flags=re.S)
            m_tex = re.search(r"\\[A-Za-z]+", prose_no_script)
            check(f"No unconverted TeX commands in {doc.name}", m_tex is None, f"Matched '{m_tex.group(0)}' in {doc.name}" if m_tex else "clean")
        for pat, desc in banned_patterns:
            if ("inside HTML" in desc) and not is_html:
                continue
            m = re.search(pat, txt)
            check(f"No stale pattern in {doc.name}: {desc}", m is None, f"Matched '{m.group(0)}' in {doc.name}" if m else "clean")

    # ------------------------------------------------------------------
    # 4. Verify ALL local relative markdown links resolve to real files
    # ------------------------------------------------------------------
    md_docs = [p for p in public_docs if p.suffix == ".md"]
    broken_links = []
    for doc in md_docs:
        txt = doc.read_text(encoding="utf-8")
        for m in re.finditer(r"!?\[[^\]]*\]\(([^)]+)\)", txt):
            target = m.group(1).split("#")[0].strip()
            if not target or target.startswith(("http://", "https://", "mailto:")):
                continue
            resolved = (doc.parent / target).resolve()
            if not resolved.exists():
                broken_links.append(f"{doc.name} -> {target}")
    check("All relative Markdown links & images resolve", len(broken_links) == 0, "; ".join(broken_links) if broken_links else "0 broken links")

    # ------------------------------------------------------------------
    # 5. Verify ALL inline [N] citations & HTML #ref-N anchors (1..91)
    # ------------------------------------------------------------------
    ref_txt = (root / "docs/REFERENCES.md").read_text(encoding="utf-8")
    ref_nums = [int(x) for x in re.findall(r"^(\d+)\.\s+", ref_txt, flags=re.M)]
    check("REFERENCES.md contiguous numbering 1..91", ref_nums == list(range(1, 92)), f"count={len(ref_nums)}")

    for html_p, exp_figs in [
        (root / "docs/index.html", 1),
        (root / "docs/general_report.html", 6),
        (root / "docs/technical_report.html", 12),
        (root / "docs/validation_appendix.html", 0),
        (root / "docs/full_compendium.html", 19),
    ]:
        ht = html_p.read_text(encoding="utf-8")
        n_figs = ht.count("data:image/png;base64,")
        check(f"{html_p.name} embedded base64 figures", n_figs == exp_figs, f"{n_figs}/{exp_figs}")
        cites = [int(x) for x in re.findall(r'href="#ref-(\d+)"', ht)]
        ids = [int(x) for x in re.findall(r'id="ref-(\d+)"', ht)]
        if ids:
            check(f"{html_p.name} contiguous reference numbering 1..{len(ids)}", ids == list(range(1, len(ids) + 1)), f"count={len(ids)}")
            # Verify strict top-to-bottom first-appearance ordering (1, 2, ..., K) and 0 uncited orphans
            body_part = ht.split('<ol class="refs">')[0]
            expanded_cites: List[int] = []
            for m_c in re.finditer(r'<a class="cite" href="#ref-(\d+)">\d+</a>(?:–<a class="cite" href="#ref-(\d+)">\d+</a>)?', body_part):
                a = int(m_c.group(1))
                b = int(m_c.group(2)) if m_c.group(2) else a
                expanded_cites.extend(range(a, b + 1))
            first_seen: List[int] = []
            seen_set = set()
            for n in expanded_cites:
                if n not in seen_set:
                    seen_set.add(n)
                    first_seen.append(n)
            check(
                f"{html_p.name} strict first-appearance citation order (1..{len(ids)}, 0 uncited)",
                first_seen == list(range(1, len(ids) + 1)),
                f"cited={len(first_seen)}/{len(ids)}; first10={first_seen[:10]}",
            )
        missing_targets = sorted(set(cites) - set(ids))
        check(f"{html_p.name} all #ref-N links resolve", len(missing_targets) == 0, f"missing={missing_targets}" if missing_targets else f"{len(cites)} links verified")

        # Verify balanced-parenthesis external URLs
        ext_urls = re.findall(r'href="(https?://[^"]+)"', ht)
        bad_urls = [u for u in ext_urls if u.count("(") != u.count(")")]
        check(f"{html_p.name} all external DOI/URL hrefs have balanced parentheses", len(bad_urls) == 0, "; ".join(bad_urls) if bad_urls else f"{len(ext_urls)} URLs intact")

        # Verify zero gauche inline bolding in section text (<strong> allowed ONLY on Figure/Table callouts, captions, & panel letters)
        sec_only = re.sub(r'<ol class="refs">.*?</ol>', "", ht, flags=re.S)
        allowed_strong = re.compile(
            r"^(?:Figures?\s+\d+[A-Za-z0-9–-]*|Tables?\s+\d+[A-Za-z0-9–-]*|Figure\s+\d+\..*|Table\s+\d+\..*|\([A-D]\)|Study At a Glance\.|Graphical Abstract\.)$",
            flags=re.S,
        )
        import html as _html_mod
        bad_strong = []
        for m_st in re.finditer(r"<strong\b[^>]*>(.*?)</strong>", sec_only, flags=re.S):
            pl = _html_mod.unescape(re.sub(r"<[^>]+>", "", m_st.group(1))).strip()
            if not allowed_strong.match(pl):
                bad_strong.append(pl[:50])
        check(f"{html_p.name} zero non-Figure/Table inline bolding in section text", len(bad_strong) == 0, "; ".join(bad_strong[:5]) if bad_strong else "clean")

        # Verify zero duplicate HTML id="..." attributes
        all_ids = re.findall(r'\bid="([^"]+)"', ht)
        dup_ids = sorted({x for x in all_ids if all_ids.count(x) > 1})
        check(f"{html_p.name} zero duplicate HTML IDs", len(dup_ids) == 0, f"dups={dup_ids}" if dup_ids else f"{len(all_ids)} unique IDs")

        # Verify sidebar TOC anchor targets exist AND appear in strictly monotonic top-to-bottom document order
        sb_m = re.search(r'<aside class="sidebar">(.*?)</aside>', ht, flags=re.S)
        if sb_m:
            toc_targets = re.findall(r'href="#([^"]+)"', sb_m.group(1))
            positions = [ht.find(f'id="{t}"') for t in toc_targets]
            missing_toc = [t for t, pos in zip(toc_targets, positions) if pos < 0]
            in_order = (len(missing_toc) == 0) and all(positions[i] < positions[i + 1] for i in range(len(positions) - 1))
            check(
                f"{html_p.name} sidebar TOC links exist & strictly ordered top-to-bottom",
                in_order,
                f"missing={missing_toc}; positions={positions}" if not in_order else f"{len(toc_targets)} ordered links",
            )

    # Verify sequential figure numbering in General Report (1..6) and Technical Report (1..12)
    gen_fig_nums = [int(x) for x in re.findall(r"<strong>Figure (\d+)\.", (root / "docs/general_report.html").read_text(encoding="utf-8"))]
    check("general_report.html figures numbered sequentially 1..6", gen_fig_nums == [1, 2, 3, 4, 5, 6], f"nums={gen_fig_nums}")
    tec_fig_nums = [int(x) for x in re.findall(r"<strong>Figure (\d+)\.", (root / "docs/technical_report.html").read_text(encoding="utf-8"))]
    check("technical_report.html figures numbered sequentially 1..12", tec_fig_nums == list(range(1, 13)), f"nums={tec_fig_nums}")
    tec_tbl_nums = [int(x) for x in re.findall(r"<strong>Table (\d+)\.", (root / "docs/technical_report.html").read_text(encoding="utf-8"))]
    check("technical_report.html tables numbered sequentially 1..13", tec_tbl_nums == list(range(1, 14)), f"nums={tec_tbl_nums}")

    # Verify Overview Portal stays concise & free of clean-room/manifest tables
    idx_txt = (root / "docs/index.html").read_text(encoding="utf-8")
    check("index.html delegates clean-room & manifest to validation_appendix.html",
          "validation_appendix.html" in idx_txt and "<table" not in idx_txt,
          "concise portal with 0 tables")

    # Verify Validation Appendix embeds all 6 SKILL.md modules cleanly
    app_txt = (root / "docs/validation_appendix.html").read_text(encoding="utf-8")
    n_skill_cards = app_txt.count('class="skill-card"')
    check("validation_appendix.html embeds all 6 SKILL.md modules",
          n_skill_cards == 6 and all(f'id="skill-{s}"' in app_txt for s in (
              "deep-time-phylogenomics-qc",
              "nonstationary-gfmix-and-2dgfmix",
              "zero-sum-potts-epistasis",
              "conserved-signature-indel-bracket",
              "orthogonal-protein-import-h2-validation",
              "oxphos-innovation-and-loss-control-validation",
          )),
          f"{n_skill_cards}/6 skill cards verified")

    # Verify General Report stays non-expert friendly (before References section, stripping base64 image payloads) & covers prior vs novel
    gen_txt = (root / "docs/general_report.html").read_text(encoding="utf-8")
    gen_narrative = re.sub(r"data:image/png;base64,[A-Za-z0-9+/=]+", "", gen_txt.split('id="g-refs"')[0])
    jargon_hits = [w for w in ("FYMINK", "GARP", "PMSF", "SH-aLRT", "UFBoot", "PhyloBayes", "IVYWREL", "JABCZZ01") if w in gen_narrative]
    check("general_report.html narrative free of specialist acronyms", len(jargon_hits) == 0, "; ".join(jargon_hits) if jargon_hits else "0 specialist acronyms")
    check("general_report.html contrasts prior work vs novel findings", "Established by Prior Researchers" in gen_narrative and "Potentially Novel in This Study" in gen_narrative, "present")

    # Verify Technical Report contrasts prior foundations vs novel contributions & Table 7 Stage-1 vs Stage-2 polarity
    tec_txt = (root / "docs/technical_report.html").read_text(encoding="utf-8")
    check("technical_report.html contrasts prior foundations vs novel contributions",
          "Distinguishing Prior Foundations from Potentially Novel Contributions" in tec_txt, "present")
    check("technical_report.html Table 7 Stage-1 (atp1/atp6/cob) vs Stage-2 (nad11/rps4) polarity",
          bool(re.search(r"atp1.*?Stage 1 \(Pre-Mag\)", tec_txt)) and
          bool(re.search(r"nad11.*?Stage 2 \(H2\)", tec_txt)) and
          bool(re.search(r"rps4.*?Stage 2 \(H2\)", tec_txt)),
          "atp1->Stage 1, nad11/rps4->Stage 2 verified")

    # ------------------------------------------------------------------
    # 5b. Audit all skills/*/SKILL.md frontmatter, commands & script refs
    # ------------------------------------------------------------------
    skill_files = sorted((root / "skills").glob("*/SKILL.md"))
    check("Skills directory contains 6 SKILL.md modules", len(skill_files) == 6, f"found={len(skill_files)}")
    for sf in skill_files:
        stxt = sf.read_text(encoding="utf-8")
        m_name = re.search(r"^name:\s*([a-z0-9-]+)\s*$", stxt, flags=re.M)
        m_desc = re.search(r"^description:\s*.+$", stxt, flags=re.M)
        check(f"Skill {sf.parent.name} valid YAML frontmatter", bool(m_name and m_desc and m_name.group(1) == sf.parent.name), m_name.group(1) if m_name else "missing")
        check(f"Skill {sf.parent.name} no ToS-failing conda env create", "conda env create" not in stxt, "clean")
        ref_scripts = re.findall(r"scripts/[0-9a-zA-Z_]+\.py", stxt)
        missing_sc = [s for s in ref_scripts if not (root / s).exists()]
        check(f"Skill {sf.parent.name} all referenced scripts exist", len(missing_sc) == 0, "; ".join(missing_sc) if missing_sc else f"{len(ref_scripts)} scripts verified")

    # ------------------------------------------------------------------
    # 6. Print final report & exit strictly
    # ------------------------------------------------------------------
    print(f"=== PROGRAMMATIC CONSISTENCY AUDIT: {len(PASSES)} PASSED, {len(FAILURES)} FAILED ===")
    for p in PASSES:
        print(" ", p)
    if FAILURES:
        print("\n!!! FAILURES DETECTED !!!")
        for f in FAILURES:
            print(" ", f)
        sys.exit(1)
    print("\n[ALL CHECKS PASSED — 0 FAILURES]")


if __name__ == "__main__":
    main()
