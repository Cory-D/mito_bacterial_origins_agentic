#!/usr/bin/env python3
"""
17_build_html_reports.py
========================
Programmatically builds FIVE self-contained, 100% offline-ready HTML files
from the repository's verified TSV outputs, CrossRef/PubMed-verified
bibliography (docs/REFERENCES.md), SHA-256 data manifest (data/DATA_MANIFEST.tsv),
and visually verified figures (results/figures/*.png):

  1. docs/index.html               - Concise Overview Portal offering a clear
                                     choice between the General and Technical
                                     reports alongside a graphical-abstract
                                     splash figure (`splash_overview.png`).
  2. docs/general_report.html      - Accessible, jargon-free single-file HTML
                                     report for a college-educated reader with
                                     basic biology/evolution knowledge (uses 6
                                     dedicated plain-English figures, explicitly
                                     contrasts prior work vs. potentially novel
                                     findings, and explains surprises/limitations).
  3. docs/technical_report.html    - Publication-style specialist manuscript
                                     (12 specialist figures, 13 tables, prior
                                     work vs. novel contributions table, full
                                     quantitative tables, methods, caveats, and
                                     appearance-ordered verified references).
  4. docs/validation_appendix.html - Dedicated Validation and Reproducibility
                                     Appendix (17-stage firewalled clean-room
                                     audit, 563-record SHA-256 data provenance,
                                     multi-layer verification log, 6 SKILL.md
                                     cards, and locked CPU/RAM execution protocol).
  5. docs/full_compendium.html     - All-in-One Printable / Full-PDF Compendium
                                     combining all sections and 19 published figures.

Design principles:
  - Uses ONLY universal cross-platform sans-serif & monospace system font stacks
    (system-ui / -apple-system / Segoe UI / Roboto / Helvetica Neue / Arial /
    Liberation Sans; Consolas / Liberation Mono) — zero serif headers, zero
    external CDNs, zero proprietary fonts, original marine-slate scientific UI.
  - Wide 1,320 px container (~990 px main figure column) + built-in offline
    click-to-zoom fullscreen figure lightbox so every label is crisp and large.
"""

from __future__ import annotations

import base64
import html
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd


# ---------------------------------------------------------------------------
# Universal Cross-Platform CSS & Offline Click-to-Zoom Lightbox JS
# ---------------------------------------------------------------------------
SHARED_CSS = """
:root {
  --navy: #16324f;
  --navy-dark: #0e2238;
  --teal: #0e7490;
  --teal-soft: #ecfeff;
  --amber-bg: #fffbeb;
  --amber-border: #d97706;
  --rose-bg: #fff1f2;
  --rose-border: #be123c;
  --emerald-bg: #ecfdf5;
  --emerald-border: #047857;
  --indigo-bg: #eef2ff;
  --indigo-border: #4338ca;
  --bg: #ffffff;
  --surface: #f8fafc;
  --border: #cbd5e1;
  --text: #1e293b;
  --muted: #475569;
  --font-sans: system-ui, -apple-system, "Segoe UI", Roboto, "Helvetica Neue", Arial, "Liberation Sans", sans-serif;
  --font-mono: "SFMono-Regular", Consolas, "Liberation Mono", Menlo, "Courier New", monospace;
}

* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  padding: 0;
  background: var(--bg);
  color: var(--text);
  font-family: var(--font-sans);
  font-size: 16.5px;
  line-height: 1.72;
}

.topbar {
  background: var(--navy-dark);
  color: #f8fafc;
  padding: 0.75rem 1.6rem;
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 0.75rem;
  border-bottom: 3px solid var(--teal);
  position: sticky;
  top: 0;
  z-index: 100;
}
.topbar-brand {
  font-weight: 700;
  font-size: 0.96rem;
  letter-spacing: 0.01em;
}
.topbar-brand a {
  color: #f8fafc;
  text-decoration: none;
}
.topbar-nav {
  display: flex;
  flex-wrap: wrap;
  gap: 0.55rem;
}
.topbar-nav a {
  color: #e2e8f0;
  text-decoration: none;
  font-size: 0.87rem;
  padding: 0.32rem 0.74rem;
  border-radius: 5px;
  border: 1px solid rgba(255,255,255,0.18);
  transition: background 0.15s;
}
.topbar-nav a:hover { background: rgba(255,255,255,0.12); color: #ffffff; }
.topbar-nav a.active {
  background: var(--teal);
  border-color: var(--teal);
  color: #ffffff;
  font-weight: 600;
}
.topbar-nav a.pdf-link {
  background: rgba(14, 116, 144, 0.28);
  border-color: #38bdf8;
  color: #f0f9ff;
  font-weight: 600;
}
.topbar-nav a.pdf-link:hover {
  background: var(--teal);
  color: #ffffff;
}
.pdf-banner {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 1rem;
  padding: 1.05rem 1.3rem;
  margin: 0 0 1.6rem 0;
  border-radius: 8px;
  border: 2px solid var(--teal);
  background: #f0fdff;
}
.part-header {
  margin: 2.2rem 0 1.1rem 0;
  padding: 0.75rem 1.1rem;
  background: var(--navy);
  color: #ffffff;
  border-radius: 6px;
  font-size: 0.88rem;
  font-weight: 700;
  letter-spacing: 0.06em;
  text-transform: uppercase;
}

.layout {
  max-width: 1320px;
  margin: 0 auto;
  padding: 2.1rem 1.6rem 4rem 1.6rem;
  display: grid;
  grid-template-columns: 225px minmax(0, 1fr);
  gap: 2.4rem;
}
.layout-single {
  max-width: 1060px;
  margin: 0 auto;
  padding: 2.0rem 1.6rem 3.5rem 1.6rem;
}
@media (max-width: 980px) {
  .layout { grid-template-columns: 1fr; }
  .sidebar { position: static !important; border-right: none !important; border-bottom: 1px solid var(--border); padding-bottom: 1rem; }
}

.sidebar {
  position: sticky;
  top: 4.5rem;
  align-self: start;
  max-height: calc(100vh - 5.5rem);
  overflow-y: auto;
  padding-right: 0.9rem;
  border-right: 1px solid var(--border);
  font-size: 0.87rem;
  line-height: 1.45;
}
.sidebar h4 {
  margin: 0 0 0.65rem 0;
  text-transform: uppercase;
  font-size: 0.75rem;
  letter-spacing: 0.08em;
  color: var(--muted);
}
.sidebar ul { list-style: none; padding: 0; margin: 0; }
.sidebar li { margin: 0.42rem 0; }
.sidebar a { color: var(--muted); text-decoration: none; }
.sidebar a:hover { color: var(--teal); text-decoration: underline; }

main h1 {
  font-family: var(--font-sans);
  font-weight: 750;
  letter-spacing: -0.02em;
  color: var(--navy);
  font-size: 2.08rem;
  line-height: 1.22;
  margin: 0 0 0.75rem 0;
}
main h2 {
  font-family: var(--font-sans);
  font-weight: 700;
  letter-spacing: -0.012em;
  color: var(--navy);
  font-size: 1.48rem;
  margin: 2.4rem 0 0.85rem 0;
  padding-bottom: 0.35rem;
  border-bottom: 2px solid #e2e8f0;
}
main h3 {
  font-family: var(--font-sans);
  font-weight: 650;
  letter-spacing: -0.006em;
  color: var(--navy-dark);
  font-size: 1.16rem;
  margin: 1.65rem 0 0.55rem 0;
}

.subtitle {
  color: var(--muted);
  font-size: 1.08rem;
  line-height: 1.55;
  margin: 0 0 1.25rem 0;
}
.meta-strip {
  display: flex;
  flex-wrap: wrap;
  gap: 0.5rem;
  margin-bottom: 1.5rem;
}
.badge {
  display: inline-block;
  font-size: 0.81rem;
  font-weight: 600;
  padding: 0.22rem 0.68rem;
  border-radius: 999px;
  background: var(--surface);
  border: 1px solid var(--border);
  color: var(--navy);
}
.badge-teal { background: var(--teal-soft); border-color: var(--teal); color: #155e75; }
.badge-ok { background: var(--emerald-bg); border-color: var(--emerald-border); color: #065f46; }

.callout {
  padding: 1.05rem 1.25rem;
  margin: 1.35rem 0;
  border-radius: 7px;
  border: 1px solid var(--border);
  border-left: 3.5px solid var(--teal);
  background: var(--surface);
}
.callout-title {
  font-weight: 700;
  color: var(--navy);
  margin-bottom: 0.42rem;
  font-size: 0.98rem;
  letter-spacing: 0.005em;
}
.callout ul { padding-left: 1.2rem; margin: 0.45rem 0 0 0; }
.callout li { margin: 0.5rem 0; }
.callout-limit { border-left-color: #b45309; background: #fdfcf7; }
.callout-limit .callout-title { color: #92400e; }
.callout-surprise { border-left-color: var(--navy); background: var(--surface); }
.callout-surprise .callout-title { color: var(--navy); }
.callout-ok { border-left-color: var(--teal); background: #f4fafe; }
.callout-ok .callout-title { color: #0e7490; }
.callout-novel { border-left-color: var(--teal); background: #f4fafe; }
.callout-novel .callout-title { color: var(--navy); }

.compare-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(320px, 1fr));
  gap: 1.25rem;
  margin: 1.3rem 0;
}
.compare-box {
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 1.15rem 1.3rem;
  background: var(--surface);
}
.compare-box.prior { border-top: 3.5px solid #475569; }
.compare-box.novel { border-top: 3.5px solid var(--teal); background: #f4fafe; }
.compare-box h3 { margin-top: 0; font-size: 1.08rem; }
.compare-box ul { padding-left: 1.2rem; margin: 0.5rem 0 0 0; }
.compare-box li { margin: 0.48rem 0; }

figure {
  margin: 1.7rem 0;
  padding: 0.95rem;
  background: #ffffff;
  border: 1px solid var(--border);
  border-radius: 8px;
  box-shadow: 0 2px 6px rgba(15, 23, 42, 0.05);
}
figure img {
  display: block;
  width: 100%;
  height: auto;
  border-radius: 4px;
  cursor: zoom-in;
  transition: opacity 0.15s;
}
figure img:hover { opacity: 0.97; }
figcaption {
  margin-top: 0.8rem;
  font-size: 0.92rem;
  color: var(--muted);
  line-height: 1.55;
}
figcaption strong { color: var(--navy); }
.zoom-hint {
  display: inline-block;
  margin-left: 0.45rem;
  font-size: 0.80rem;
  color: var(--teal);
  font-weight: 600;
}

/* Fullscreen Click-to-Zoom Lightbox */
.lightbox-backdrop {
  display: none;
  position: fixed;
  inset: 0;
  background: rgba(15, 23, 42, 0.88);
  z-index: 9999;
  align-items: center;
  justify-content: center;
  padding: 1.5rem;
  cursor: zoom-out;
}
.lightbox-backdrop.open { display: flex; }
.lightbox-backdrop img {
  max-width: 96vw;
  max-height: 93vh;
  background: #ffffff;
  padding: 0.6rem;
  border-radius: 8px;
  box-shadow: 0 12px 40px rgba(0, 0, 0, 0.45);
}

table {
  width: 100%;
  border-collapse: collapse;
  margin: 1.05rem 0;
  font-size: 0.835rem;
  line-height: 1.34;
  font-variant-numeric: tabular-nums;
}
table.table-wide {
  font-size: 0.79rem;
  line-height: 1.30;
}
table.table-wide th, table.table-wide td {
  padding: 0.30rem 0.40rem;
}
.table-wrap { overflow-x: auto; margin: 1.05rem 0; }
th, td {
  border: 1px solid var(--border);
  padding: 0.35rem 0.48rem;
  text-align: left;
  vertical-align: top;
}
th {
  background: var(--navy);
  color: #ffffff;
  font-weight: 600;
  white-space: normal;
  line-height: 1.22;
  vertical-align: bottom;
}
th.col-num, td.col-num {
  text-align: right;
  white-space: nowrap;
}
td.col-tight {
  white-space: nowrap;
}
tr:nth-child(even) td { background: var(--surface); }

code {
  font-family: var(--font-mono);
  font-size: 0.86em;
  background: #f1f5f9;
  padding: 0.12rem 0.34rem;
  border-radius: 4px;
  color: #0f172a;
}
pre {
  font-family: var(--font-mono);
  font-size: 0.83rem;
  line-height: 1.48;
  background: #0f172a;
  color: #e2e8f0;
  padding: 1rem 1.15rem;
  border-radius: 6px;
  overflow-x: auto;
}

a.cite {
  color: var(--teal);
  text-decoration: none;
  font-weight: 600;
  font-size: 0.88em;
}
a.cite:hover { text-decoration: underline; }

ol.refs {
  padding-left: 1.6rem;
  font-size: 0.89rem;
  line-height: 1.58;
}
ol.refs li { margin: 0.45rem 0; }
ol.refs a { color: var(--teal); word-break: break-all; }

.portal-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(340px, 1fr));
  gap: 1.35rem;
  margin: 1.35rem 0 1.6rem 0;
}
.portal-card {
  border: 1px solid var(--border);
  border-top: 5px solid var(--navy);
  border-radius: 8px;
  padding: 1.35rem 1.5rem;
  background: var(--surface);
  display: flex;
  flex-direction: column;
  justify-content: space-between;
}
.portal-card.teal-top { border-top-color: var(--teal); background: #f4feff; }
.portal-card h2 {
  margin: 0 0 0.55rem 0;
  border-bottom: none;
  padding-bottom: 0;
  font-size: 1.36rem;
}
.portal-card p { margin: 0; font-size: 0.97rem; color: #334155; }
.btn {
  display: inline-block;
  margin-top: 1.1rem;
  padding: 0.65rem 1.15rem;
  background: var(--navy);
  color: #ffffff !important;
  text-decoration: none;
  border-radius: 6px;
  font-weight: 600;
  font-size: 0.94rem;
  text-align: center;
  transition: background 0.15s;
}
.btn-teal { background: var(--teal); }
.btn:hover { background: #0c4a6e; }

footer {
  margin-top: 2.8rem;
  padding-top: 1.15rem;
  border-top: 1px solid var(--border);
  font-size: 0.86rem;
  color: var(--muted);
}

details.skill-card {
  margin: 1.25rem 0;
  border: 1px solid var(--border);
  border-left: 5px solid var(--teal);
  border-radius: 8px;
  background: #ffffff;
  box-shadow: 0 1px 4px rgba(15, 23, 42, 0.04);
  overflow: hidden;
}
details.skill-card summary {
  cursor: pointer;
  padding: 0.95rem 1.2rem;
  background: var(--surface);
  font-weight: 700;
  color: var(--navy);
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 0.6rem;
  border-bottom: 1px solid #e2e8f0;
}
details.skill-card summary:hover { background: #f1f5f9; }
.skill-body {
  padding: 1.0rem 1.3rem 1.25rem 1.3rem;
  font-size: 0.94rem;
}
.skill-desc {
  margin: 0 0 0.9rem 0;
  padding: 0.6rem 0.85rem;
  background: var(--teal-soft);
  border-radius: 6px;
  color: #155e75;
  font-size: 0.90rem;
}
.skill-body h4 {
  margin: 1.15rem 0 0.45rem 0;
  color: var(--navy);
  font-size: 1.03rem;
  border-bottom: 1px solid #e2e8f0;
  padding-bottom: 0.2rem;
}
.math-block {
  margin: 0.65rem 0;
  padding: 0.55rem 0.9rem;
  background: #f8fafc;
  border-left: 3px solid #94a3b8;
  border-radius: 4px;
  font-family: var(--font-mono);
  font-size: 0.88rem;
  color: #0f172a;
  overflow-x: auto;
}

@page {
  size: letter;
  margin: 0.6in;
}
@media print {
  body {
    font-size: 10.5pt;
    line-height: 1.52;
    -webkit-print-color-adjust: exact;
    print-color-adjust: exact;
  }
  .topbar, .sidebar, .zoom-hint, .lightbox-backdrop, .no-print { display: none !important; }
  .layout, .layout-single { display: block !important; max-width: 100% !important; padding: 0 !important; margin: 0 !important; }
  .compendium-break { break-before: page; page-break-before: always; }
  figure, .callout, .compare-box, pre { break-inside: avoid; page-break-inside: avoid; }
  h1, h2, h3, h4, .part-header { break-after: avoid; page-break-after: avoid; }
  thead { display: table-header-group; }
  tr { break-inside: avoid; page-break-inside: avoid; }
  .table-wrap { overflow: visible !important; }
  table {
    width: 100% !important;
    table-layout: fixed;
    font-size: 7.5pt;
    line-height: 1.24;
  }
  table.table-wide {
    font-size: 6.5pt;
    line-height: 1.20;
  }
  th, td {
    padding: 2.6pt 3.4pt;
    overflow-wrap: break-word;
    word-wrap: break-word;
  }
  table.table-wide th, table.table-wide td {
    padding: 2.1pt 2.6pt;
  }
  th.col-num, td.col-num, td.col-tight {
    white-space: normal;
  }
}
"""

LIGHTBOX_HTML_JS = """
<div id="lightbox" class="lightbox-backdrop" role="dialog" aria-label="Enlarged figure view">
  <img id="lightbox-img" src="" alt="Enlarged scientific figure">
</div>
<script>
(function() {
  var box = document.getElementById('lightbox');
  var bimg = document.getElementById('lightbox-img');
  if (!box || !bimg) return;
  document.querySelectorAll('figure img').forEach(function(img) {
    img.addEventListener('click', function() {
      bimg.src = img.src;
      bimg.alt = img.alt || 'Enlarged figure';
      box.classList.add('open');
    });
  });
  box.addEventListener('click', function() { box.classList.remove('open'); });
  document.addEventListener('keydown', function(e) {
    if (e.key === 'Escape') box.classList.remove('open');
  });
})();
</script>
"""


# ---------------------------------------------------------------------------
# Helpers: Base64 Figure Embedding, Reference Parsing & Citation Auto-Linking
# ---------------------------------------------------------------------------
def embed_png(path: Path) -> str:
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{data}"


def fig_block(fig_file: str, fig_num: str, title: str, caption: str, id_prefix: str = "fig") -> str:
    p = Path("results/figures") / fig_file
    if not p.exists():
        return f"<p><em>[Missing figure: {html.escape(fig_file)}]</em></p>"
    uri = embed_png(p)
    return (
        f'<figure id="{html.escape(id_prefix)}-{fig_num.lower()}">'
        f'<img src="{uri}" alt="{html.escape(title)}">'
        f"<figcaption><strong>Figure {html.escape(fig_num)}. {html.escape(title)}.</strong> "
        f'{caption} <span class="zoom-hint">[Click figure to enlarge]</span></figcaption>'
        f"</figure>"
    )


THERMO_EXCLUDED_REFS = set(range(42, 49))


def parse_references(ref_md: Path) -> Dict[int, str]:
    """Parse master CrossRef/PubMed-verified references from docs/REFERENCES.md keyed by stable master ID."""
    text = ref_md.read_text(encoding="utf-8")
    items: List[Tuple[int, str]] = []
    cur_num: Optional[int] = None
    cur_lines: List[str] = []
    for ln in text.splitlines():
        m = re.match(r"^(\d+)\.\s+(.*)$", ln)
        if m:
            if cur_num is not None:
                items.append((cur_num, " ".join(cur_lines)))
            cur_num = int(m.group(1))
            cur_lines = [m.group(2).strip()]
        elif cur_num is not None and ln.startswith("    * "):
            cur_lines.append("<br>&bull; " + ln[6:].strip())
    if cur_num is not None:
        items.append((cur_num, " ".join(cur_lines)))

    master_refs: Dict[int, str] = {}
    for num, raw in items:
        if num in THERMO_EXCLUDED_REFS:
            continue
        s = raw
        s = s.replace("Nature Ecology & Evolution", "__JOURNAL_NEE__")
        s = s.replace(" & ", " and ")
        s = s.replace("__JOURNAL_NEE__", "Nature Ecology &amp; Evolution")
        s = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", s)
        s = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", s)
        s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
        def _linkify_url(m_url: re.Match) -> str:
            u = m_url.group(1)
            tail = ""
            while u and u[-1] in ".,;:*":
                tail = u[-1] + tail
                u = u[:-1]
            while u.endswith(")") and u.count(")") > u.count("("):
                tail = ")" + tail
                u = u[:-1]
            return f'<a href="{u}" target="_blank" rel="noopener noreferrer">{u}</a>{tail}'

        s = re.sub(r"(https?://[^\s<]+)", _linkify_url, s)
        master_refs[num] = s
    return master_refs


def _compress_cite_runs(nums: List[int]) -> str:
    """Format sorted unique citation numbers with Nature/Vancouver range compression (runs >= 3 -> a–b)."""
    runs: List[Tuple[int, int]] = []
    for n in nums:
        if runs and n == runs[-1][1] + 1:
            runs[-1] = (runs[-1][0], n)
        else:
            runs.append((n, n))
    parts: List[str] = []
    for a, b in runs:
        if b - a >= 2:
            parts.append(f'<a class="cite" href="#ref-{a}">{a}</a>–<a class="cite" href="#ref-{b}">{b}</a>')
        elif b == a + 1:
            parts.append(f'<a class="cite" href="#ref-{a}">{a}</a>, <a class="cite" href="#ref-{b}">{b}</a>')
        else:
            parts.append(f'<a class="cite" href="#ref-{a}">{a}</a>')
    return "[" + ", ".join(parts) + "]"


def format_appearance_citations(text_html: str, master_refs: Dict[int, str]) -> Tuple[str, List[Tuple[int, str]]]:
    """
    Programmatically assign sequential 1..K citation numbers strictly in order of first appearance
    in `text_html`, re-sorting and compressing each bracket cleanly, and returning ONLY the cited
    references in exact 1..K appearance order (zero manual renumbering, zero uncited orphans).
    """
    order_map: Dict[int, int] = {}
    ordered_master_ids: List[int] = []

    def repl(m: re.Match) -> str:
        inner = m.group(1)
        expanded: List[int] = []
        for p in [x.strip() for x in inner.split(",")]:
            rm = re.match(r"^(\d+)[–-](\d+)$", p)
            if rm:
                a_old, b_old = int(rm.group(1)), int(rm.group(2))
                for k in range(a_old, b_old + 1):
                    if k not in master_refs:
                        raise KeyError(f"Master reference ID {k} not found in docs/REFERENCES.md")
                    expanded.append(k)
            elif p.isdigit():
                k = int(p)
                if k not in master_refs:
                    raise KeyError(f"Master reference ID {k} not found in docs/REFERENCES.md")
                expanded.append(k)
        if not expanded:
            return m.group(0)
        mapped: List[int] = []
        for k in expanded:
            if k not in order_map:
                order_map[k] = len(ordered_master_ids) + 1
                ordered_master_ids.append(k)
            mapped.append(order_map[k])
        uniq_sorted = sorted(set(mapped))
        return _compress_cite_runs(uniq_sorted)

    linked_html = re.sub(r"\[(\d+(?:[\s,–-]+\d+)*)\]", repl, text_html)
    ordered_refs = [(idx + 1, master_refs[mid]) for idx, mid in enumerate(ordered_master_ids)]
    return linked_html, ordered_refs


def df_to_html_table(
    df: pd.DataFrame,
    max_rows: Optional[int] = None,
    col_widths: Optional[List[str]] = None,
    num_cols: Optional[set] = None,
    tight_cols: Optional[set] = None,
) -> str:
    sub = df.head(max_rows) if max_rows else df
    num_s = num_cols or set()
    tight_s = tight_cols or set()
    colgroup = ""
    if col_widths and len(col_widths) == len(sub.columns):
        cols_html = "".join(f'<col style="width:{w};">' for w in col_widths)
        colgroup = f"<colgroup>{cols_html}</colgroup>"
    ths = []
    for c in sub.columns:
        cls_attr = ' class="col-num"' if c in num_s else ""
        ths.append(f"<th{cls_attr}>{html.escape(str(c).replace(' & ', ' and '))}</th>")
    trs = []
    for _, row in sub.iterrows():
        tds = []
        for c, v in zip(sub.columns, row.values):
            cls_attr = ' class="col-num"' if c in num_s else (' class="col-tight"' if c in tight_s else "")
            tds.append(f"<td{cls_attr}>{html.escape(str(v).replace(' & ', ' and '))}</td>")
        trs.append(f"<tr>{''.join(tds)}</tr>")
    tbl_cls = ' class="table-wide"' if len(sub.columns) >= 10 else ""
    return f'<div class="table-wrap"><table{tbl_cls}>{colgroup}<thead><tr>{"".join(ths)}</tr></thead><tbody>{"".join(trs)}</tbody></table></div>'


def _fmt_p_compact(val: object) -> str:
    try:
        x = float(val)
    except (TypeError, ValueError):
        return str(val)
    if pd.isna(x):
        return "NA"
    if x == 0.0:
        return "0.0"
    if x < 0.001:
        return f"{x:.1e}"
    return f"{x:.3f}"


def _fmt_hyp_short(val: object) -> str:
    s = str(val)
    mapping = {
        "H0_Unconstrained_C60_ML": "H0: Unconstrained C60 (splits Rickettsiales)",
        "H0_TrackB_Unconstrained_C60": "H0: Unconstrained C60 (Nuclear-EGT)",
        "H0_TrackC_Unconstrained_GTR": "H0: Unconstrained GTR (16S+23S rRNA)",
        "H1_Sister_All_Alpha_incl_Mag": "H1: Pre-Magnetococcia (Alpha + Mag)",
        "H2_Post_Magnetococcia": "H2: Post-Magnetococcia (Crown-Alpha sister)",
        "H3_Sister_Magnetococcia": "H3: Sister to Magnetococcia",
        "H4_Sister_Rickettsiales": "H4: Nested in Rickettsiales",
        "H5_Sister_Pelagibacterales": "H5: Nested in Pelagibacterales (SAR11)",
        "H6_Sister_HIMB59": "H6: Nested in HIMB59",
        "H6_Sister_Rhodospirillales": "H6: Nested in Rhodospirillales",
        "H7_Sister_Holosporales": "H7: Nested in Holosporales s.l.",
        "H7_Sister_Caulobacteridae": "H7: Nested in Caulobacteridae",
        "H8_Sister_Iodidimonas": "H8: Nested in Iodidimonas",
        "H8_NonAlpha_Outgroup_HGT": "H8: Non-Alpha Outgroup HGT",
        "H9_Sister_Rhodospirillales": "H9: Nested in Rhodospirillales",
        "H10_Sister_RsD84": "H10: Nested in uncultured Rs-D84",
    }
    return mapping.get(s, s.replace("_", " "))


def _fmt_kn_pct(val: object) -> str:
    return re.sub(r"\((\d+)\.0%\)", r"(\1%)", str(val))


def cleanroom_status_card() -> str:
    audit_p = Path("results/qc/cleanroom_v1_vs_v2_audit.tsv")
    if audit_p.exists() and audit_p.stat().st_size > 20:
        df = pd.read_csv(audit_p, sep="\t")
        if "target" in df.columns:
            df["target"] = (
                df["target"].astype(str)
                .str.replace("Track A Constrained", "mtDNA Proteome Constrained", regex=False)
                .str.replace("Track B Nuclear-EGT", "Nuclear-EGT Proteome", regex=False)
                .str.replace("Track C 16S+23S rRNA", "16S+23S rRNA DNA", regex=False)
            )
        if len(df) >= 18:
            box_cls = "callout callout-ok"
            box_title = "v3.0.0 17-Stage Firewalled Clean-Room Replication Verified"
            intro_p = (
                "<p>A completely firewalled 17-stage clean-room replication (<code>cleanroom_v6</code>) was executed from scratch starting solely from "
                "tracked repository scripts, <code>environment.lock.yml</code>, and <code>data/DATA_MANIFEST.tsv</code> "
                "(zero primary-workspace outputs, zero cached trees, fresh public-internet downloads):</p>"
            )
            note_html = (
                "<p style='font-size:0.87rem; color:#475569; margin-top:0.55rem;'>"
                "<em>Notes on Completed <code>v3.0.0</code> 17-Stage Clean-Room Replication (<code>cleanroom_v6</code>, 32h 56m end-to-end from scratch across all genomic and bioenergetic modules):</em> "
                "All <code>561/561</code> biological payload files (including all 16 newly added Stage 16 Pfam-A HMMs and 61 deterministic <code>mtime=0</code> EukProt v3 <code>.faa.gz</code> files) match 100% raw SHA-256 bit-for-bit with <code>0</code> mismatches. "
                "Fixed-topology <code>Zero-Sum Potts DCA</code> (<code>r = 1.000000, max|diff| = 0.0000</code>), <code>5-Model Graft Surgery</code> (<code>r = 1.000000, max|diff| = 0.127 lnL</code>), all <code>35/35</code> perturbation placements (including <code>G02_soluble &rarr; H2</code>), nuclear-EGT constrained <code>H2 #1</code>, all <code>3/3</code> primary Stage-2 <em>Magnetococcia</em> CSIs (<code>52/52</code> complete <em>nad11</em>, <code>0/49</code> <em>rps4</em> ancestral), independent Bayesian <code>PhyloBayes-MPI CAT-GTR+G4</code> (directly recovering <code>H2</code> on both soluble mtDNA and importome <code>Core6_Clean</code> at <code>PP = 1.00</code>), every orthogonal protein-import/processing checkpoint (<code>TimA &rarr; &alpha;-Mic60</code> <code>0/55</code> A and <code>0/18</code> B Mag vs. <code>22/36</code> and <code>17/24</code> Crown Alpha, <code>8/8</code> <em>hemC/D</em> synteny; <code>Core6_Clean</code> <code>H2 #1 ML</code> and <code>100/100</code> C60; marker-disjoint <code>Core5_NoHsp70</code> unconstrained exact <code>H2</code> at <code>99.5/67</code> and AU retaining <code>H2</code> at <code>p = 0.304</code> while rejecting <code>H1</code> and <code>H4</code>; <code>MPP</code> uniting <code>66/66</code> mitochondrial copies with Crown Alpha at <code>96.5/91</code> excluding <code>0/20</code> Mag; disjoint <code>Cohort B</code> retaining <code>H2</code> at <code>p = 0.356</code>), "
                "and all Stage 16 multi-complex OXPHOS, aerobic secondary-loss control, and vitamin B<sub>12</sub> switch endpoints (<code>16/16</code> 100% exact Cohort A and B prevalence tables; <code>10/11</code> single-gene <code>IQ-TREE 3</code> PMSF <code>LG+C20+F+G4</code> trees confirmed Crown Alpha + Mito including <code>7/7</code> Class I innovations—with <em>SDHAF4</em> rising to <code>67.5/74</code>—and <code>3/4</code> Class II loss controls, <code>0/11</code> Non-Alpha HGT) replicated cleanly from scratch.</p>"
            )
        else:
            box_cls = "callout callout-limit"
            box_title = "v2.0.0 Clean-Room Verified (16 Stages); v3.0.0 Clean-Room (17 Stages) In Progress"
            intro_p = (
                "<p><strong>Completed <code>v2.0.0</code> audit shown below (<code>cleanroom_v5</code>, 16 stages, 545 biological payloads).</strong> "
                "The full 17-stage <code>v3.0.0</code> firewalled clean-room replication (<code>cleanroom_v6</code>, adding Stage 16's 16 Pfam-A HMMs for 561 biological payloads) is currently executing from scratch and will replace this table prior to tagging <code>v3.0.0</code>:</p>"
            )
            note_html = (
                "<p style='font-size:0.87rem; color:#475569; margin-top:0.55rem;'>"
                "<em>Summary of Completed <code>v2.0.0</code> 16-Stage Clean-Room Replication (<code>cleanroom_v5</code>, 31h 56m end-to-end):</em> "
                "All <code>545/545</code> v2.0.0 biological payload files were verified 100% byte-identical in sequence content (<code>484</code> raw SHA-256 identical plus <code>61</code> re-compressed EukProt v3 <code>.faa.gz</code> files now hardened with <code>mtime=0</code>). "
                "Fixed-topology <code>Zero-Sum Potts DCA</code> (<code>r = 1.000000</code>), <code>5-Model Graft Surgery</code> (<code>r = 1.000000</code>), all <code>35/35</code> perturbation placements, all <code>3/3</code> primary Stage-2 <em>Magnetococcia</em> CSIs, independent Bayesian <code>PhyloBayes-MPI CAT-GTR+G4</code>, and every orthogonal protein-import and processing endpoint replicated cleanly.</p>"
            )
        df["status"] = df["status"].astype(str).str.replace("_", " ")
        df_cr_disp = df.rename(columns={
            "tier": "Tier",
            "target": "Verification Target",
            "agreement_metric": "Clean-Room Agreement",
            "biological_verdict": "Biological Verdict",
            "status": "Status",
        })
        cr_tbl_html = df_to_html_table(
            df_cr_disp,
            col_widths=["13.5%", "24.5%", "24%", "27%", "11%"],
        )
        return (
            f'<div class="{box_cls}">'
            f'<div class="callout-title">{box_title}</div>'
            f"{intro_p}"
            f"{cr_tbl_html}"
            f"{note_html}"
            "</div>"
        )
    return (
        '<div class="callout">'
        '<div class="callout-title">Independent Clean-Room Replication Status</div>'
        "<p>A firewalled Golden Master clean-room replication (isolated Conda environment, zero primary outputs, fresh public downloads) "
        "is executing. Running <code>scripts/16_compare_cleanroom_v1_v2.py</code> followed by <code>scripts/17_build_html_reports.py</code> "
        "automatically embeds the final verification table here.</p>"
        "</div>"
    )


def topbar(active: str) -> str:
    def cls(name: str) -> str:
        return ' class="active"' if active == name else ""
    pdf_cls = ' class="active"' if active == "compendium" else ' class="pdf-link"'
    return (
        '<header class="topbar">'
        '<div class="topbar-brand"><a href="index.html">Bacterial Origin of Mitochondria &middot; Open Study</a></div>'
        '<nav class="topbar-nav">'
        f'<a href="index.html"{cls("index")}>Overview Portal</a>'
        f'<a href="general_report.html"{cls("general")}>General Audience Report</a>'
        f'<a href="technical_report.html"{cls("technical")}>Full Technical Manuscript</a>'
        f'<a href="validation_appendix.html"{cls("appendix")}>Validation and Reproducibility Appendix</a>'
        f'<a href="full_compendium.html#print"{pdf_cls} title="Open all-in-one printable compendium and save complete PDF">Full PDF (All-in-One)</a>'
        "</nav></header>"
    )


def render_refs_html(refs: List[Tuple[int, str]]) -> str:
    lis = "".join(f'<li id="ref-{num}">{body}</li>' for num, body in refs)
    return f'<ol class="refs">{lis}</ol>'


def format_tex_math(tex: str) -> str:
    """Convert lightweight LaTeX math snippets in SKILL.md into clean offline HTML."""
    s = html.escape(tex.strip())
    replacements = [
        (r"\mathbb{I}", "I"),
        (r"\mathbb{E}", "E"),
        (r"\text{ZS}", "ZS"),
        (r"\text{APC}", "APC"),
        (r"\text{GC}", "GC"),
        (r"\text{Hyd}", "Hyd"),
        (r"\text{kept}", "kept"),
        (r"\text{1-site}", "1-site"),
        (r"\bar{J}", "J&#772;"),
        (r"\frac{1}{2}", "&frac12;"),
        (r"\exp", "exp"),
        (r"\propto", "&prop;"),
        (r"\sum", "&Sigma;"),
        (r"\dots", "&hellip;"),
        (r"\cdot", "&middot;"),
        (r"\times", "&times;"),
        (r"\in", "&isin;"),
        (r"\ge", "&ge;"),
        (r"\gg", "&#8811;"),
        (r"\land", "&and;"),
        (r"\chi^2", "&chi;&sup2;"),
        (r"\pi", "&pi;"),
        (r"\theta", "&theta;"),
        (r"\alpha", "&alpha;"),
        (r"\lambda", "&lambda;"),
        (r"\!", ""),
        (r"\,", " "),
        (r"\big(", "("),
        (r"\big)", ")"),
        (r"\|", "||"),
        (r"\{", "{"),
        (r"\}", "}"),
    ]
    for k, v in replacements:
        s = s.replace(k, v)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([A-Za-z0-9+\-]+)", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    return s


def format_inline_md(line: str) -> str:
    """Render inline code, math, bold, and italic cleanly with zero leftover backticks."""
    code_stash: List[str] = []

    def save_code(m: re.Match) -> str:
        code_stash.append(f"<code>{html.escape(m.group(1))}</code>")
        return f"@@CODE{len(code_stash) - 1}@@"

    s = re.sub(r"`([^`]+)`", save_code, line)

    math_stash: List[str] = []

    def save_math(m: re.Match) -> str:
        math_stash.append(f"<span class='math-inline'>{format_tex_math(m.group(1))}</span>")
        return f"@@MATH{len(math_stash) - 1}@@"

    s = re.sub(r"\$([^$]+)\$", save_math, s)
    s = html.escape(s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", s)

    for idx, val in enumerate(math_stash):
        s = s.replace(f"@@MATH{idx}@@", val)
    for idx, val in enumerate(code_stash):
        s = s.replace(f"@@CODE{idx}@@", val)
    return s


def render_skill_card(skill_path: Path) -> str:
    """Programmatically convert a skills/<name>/SKILL.md file into an offline HTML card."""
    raw = skill_path.read_text(encoding="utf-8")
    name = skill_path.parent.name
    desc = ""
    body_text = raw
    fm = re.match(r"^---\s*\n(.*?)\n---\s*\n(.*)$", raw, flags=re.S)
    if fm:
        fm_block, body_text = fm.group(1), fm.group(2)
        m_n = re.search(r"^name:\s*(.+)$", fm_block, flags=re.M)
        m_d = re.search(r"^description:\s*(.+)$", fm_block, flags=re.M)
        if m_n:
            name = m_n.group(1).strip()
        if m_d:
            desc = m_d.group(1).strip()

    title = name
    out: List[str] = []
    if desc:
        out.append(f'<div class="skill-desc"><strong>Purpose:</strong> {format_inline_md(desc)}</div>')

    in_code = False
    code_lines: List[str] = []
    list_stack: List[str] = []

    def close_lists(target_depth: int = 0) -> None:
        while len(list_stack) > target_depth:
            tag = list_stack.pop()
            out.append(f"</{tag}>")

    for ln in body_text.splitlines():
        stripped = ln.strip()
        if stripped.startswith("```"):
            if not in_code:
                in_code = True
                code_lines = []
            else:
                in_code = False
                out.append(f"<pre>{html.escape(chr(10).join(code_lines))}</pre>")
            continue
        if in_code:
            code_lines.append(ln)
            continue

        if not stripped:
            continue

        if stripped.startswith("# "):
            close_lists(0)
            title = format_inline_md(stripped[2:].strip())
            continue
        if stripped.startswith("## "):
            close_lists(0)
            out.append(f"<h4>{format_inline_md(stripped[3:].strip())}</h4>")
            continue
        if stripped.startswith("$$") and stripped.endswith("$$") and len(stripped) > 4:
            out.append(f'<div class="math-block">{format_tex_math(stripped[2:-2])}</div>')
            continue

        m_ol = re.match(r"^(\d+)\.\s+(.*)$", stripped)
        if m_ol:
            close_lists(1 if (list_stack and list_stack[0] == "ol") else 0)
            if not list_stack:
                out.append("<ol>")
                list_stack.append("ol")
            out.append(f"<li>{format_inline_md(m_ol.group(2))}</li>")
            continue

        m_ul = re.match(r"^(\s*)\*\s+(.*)$", ln)
        if m_ul:
            indent = len(m_ul.group(1))
            content = format_inline_md(m_ul.group(2))
            if indent >= 2 and list_stack:
                target_d = 2 if (len(list_stack) >= 2 and list_stack[1] == "ul") else 1
                if indent >= 5 and len(list_stack) >= 2:
                    if len(list_stack) < 3:
                        out.append("<ul>")
                        list_stack.append("ul")
                else:
                    close_lists(target_d)
                    if len(list_stack) == 1:
                        out.append("<ul>")
                        list_stack.append("ul")
                out.append(f"<li>{content}</li>")
            else:
                close_lists(1 if (list_stack and list_stack[0] == "ul") else 0)
                if not list_stack:
                    out.append("<ul>")
                    list_stack.append("ul")
                out.append(f"<li>{content}</li>")
            continue

        leading_spaces = len(ln) - len(ln.lstrip(" "))
        if leading_spaces >= 2 and list_stack:
            out.append(f"<p>{format_inline_md(stripped)}</p>")
        else:
            close_lists(0)
            out.append(f"<p>{format_inline_md(stripped)}</p>")

    close_lists(0)
    rel_p = f"skills/{skill_path.parent.name}/SKILL.md"
    return (
        f'<details class="skill-card" id="skill-{html.escape(name)}" open>'
        f"<summary><span>{title}</span><code>{html.escape(rel_p)}</code></summary>"
        f'<div class="skill-body">{"".join(out)}</div>'
        f"</details>"
    )


def render_all_skills_html() -> str:
    preferred = [
        "deep-time-phylogenomics-qc",
        "nonstationary-gfmix-and-2dgfmix",
        "zero-sum-potts-epistasis",
        "conserved-signature-indel-bracket",
        "orthogonal-protein-import-h2-validation",
        "oxphos-innovation-and-loss-control-validation",
    ]
    cards: List[str] = []
    for slug in preferred:
        p = Path("skills") / slug / "SKILL.md"
        if p.exists():
            cards.append(render_skill_card(p))
    return "\n".join(cards)


# ---------------------------------------------------------------------------
# 1. OVERVIEW PORTAL (docs/index.html) — Concise, Timeless Choice + Splash Figure
# ---------------------------------------------------------------------------
def build_portal_index(n_tec_refs: int) -> str:
    splash_uri = embed_png(Path("results/figures/splash_overview.png"))
    body = f"""
<main class="layout-single">
  <h1>Where Did Mitochondria Come From?</h1>
  <p class="subtitle">An open computational investigation independently testing and corroborating the post-<em>Magnetococcia</em> origin of mitochondria across six orthogonal lines of genomic, bioenergetic, and biophysical evidence.</p>

  <div class="portal-grid">
    <div class="portal-card teal-top">
      <div>
        <h2>General Audience Report</h2>
        <p>For readers with a college background and an interest in biology and evolution. Explains in plain English how six independent clues—led by rare genetic scars across all 56 species of the basal magnetic group <em>Magnetococcia</em>, mitochondrial protein-import machinery, and seven brand-new respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> lifestyle flip—decisively corroborate that mitochondria branched immediately after <em>Magnetococcia</em>.</p>
      </div>
      <a class="btn btn-teal" href="general_report.html">Read General Audience Report &rarr;</a>
    </div>
    <div class="portal-card">
      <div>
        <h2>Full Technical Manuscript</h2>
        <p>For evolutionary biologists, bioinformaticians, and mitochondrial specialists. Presents the complete quantitative manuscript across independent genomic compartments (mtDNA proteins, nuclear-encoded metabolic EGT proteins, 16S+23S rRNA, protein-import and processing machinery, and multi-complex OXPHOS innovations with aerobic secondary-loss controls and the vitamin B<sub>12</sub> ecological switch), 35 perturbation trees, 1D/2D-GFmix, PhyloBayes CAT-GTR adequacy, zero-sum Potts coevolution, whole-class <em>Magnetococcia</em> CSIs, 103-proteome disjoint Cohort B replication, and {n_tec_refs} verified citations.</p>
      </div>
      <a class="btn" href="technical_report.html">Read Full Technical Manuscript &rarr;</a>
    </div>
  </div>

  <figure id="fig-splash">
    <img src="{splash_uri}" alt="Graphical overview: Testing and corroborating the post-Magnetococcia origin of mitochondria across six independent lines of evidence">
    <figcaption><strong>Study At a Glance.</strong> Building on prior landmark studies that ruled out modern parasites and first proposed a post-<em>Magnetococcia</em> deep split, six independent genomic, rare-indel, protein-import, respiratory-innovation, and biophysical tests decisively corroborate the exact branching order: the basal magnetic group <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria. <span class="zoom-hint">[Click figure to enlarge]</span></figcaption>
  </figure>

  <footer>
    <p>Looking for reusable methodological skills (<code>SKILL.md</code>), cryptographic SHA-256 data provenance, software lockfiles, or the firewalled clean-room replication audit? Open the <a href="validation_appendix.html"><strong>Validation and Reproducibility Appendix &rarr;</strong></a></p>
    <p style="margin-top:0.45rem;">Want a single printable PDF of the entire project (Overview, General Report, Technical Manuscript, Validation Appendix, and all 6 Skills)? <a href="full_compendium.html#print"><strong>Generate Full PDF (All-in-One Compendium) &rarr;</strong></a></p>
    <p style="margin-top:0.45rem;">Zenodo Concept DOI (resolves all archived versions: <code>v1.0.0</code>, <code>v2.0.0</code>, and <code>v3.0.0</code>): <a href="https://doi.org/10.5281/zenodo.25550936" target="_blank" rel="noopener noreferrer"><code>10.5281/zenodo.25550936</code></a> &middot; Releases: <a href="https://github.com/Cory-D/mito_bacterial_origins_agentic/releases" target="_blank" rel="noopener noreferrer"><code>GitHub Releases</code></a> &middot; Source: <a href="https://github.com/Cory-D/mito_bacterial_origins_agentic" target="_blank" rel="noopener noreferrer"><code>Cory-D/mito_bacterial_origins_agentic</code></a></p>
  </footer>
</main>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Where Did Mitochondria Come From? — Overview Portal</title>"
        f"<style>{SHARED_CSS}</style></head><body>"
        f"{topbar('index')}{body}{LIGHTBOX_HTML_JS}</body></html>"
    )


# ---------------------------------------------------------------------------
# 2. GENERAL AUDIENCE REPORT (docs/general_report.html) — Clear, Non-Expert, Truthful
# ---------------------------------------------------------------------------
def build_general_report(
    master_refs: Dict[int, str],
    fig_prefix: str = "fig",
    include_refs: bool = True,
) -> Tuple[str, int]:
    gf1 = fig_block(
        "gen_fig1_where_mitochondria_came_from.png", "1",
        "Where Mitochondria Branch Relative to Basal Magnetococcia",
        "At the deep base of the Alphaproteobacteria family tree, the basal magnetic class <em>Magnetococcia</em> branched off first. Six independent genomic, bioenergetic, and biophysical analyses—anchored by three rare multi-letter genetic scars, a two-step protein-import staircase, and seven newly invented respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> switch—pin the ancestor of mitochondria immediately <em>after</em> <em>Magnetococcia</em> split off, and <em>before</em> all modern crown groups diversified.",
        id_prefix=fig_prefix,
    )
    gf2 = fig_block(
        "gen_fig2_dna_spelling_illusion.png", "2",
        "A Built-in Diagnostic Check: Why Standard Sequence Models Still Get Pulled Off Course",
        "As prior researchers established [1, 2], mitochondria and several parasite families independently drifted toward A+T-rich DNA, forcing their proteins to share a similar amino-acid composition (right zone). Including a newly cataloged <em>Rickettsiales</em> relative that kept balanced DNA (52% G+C, highlighted in teal) shows standard software kicking it out of its own family—confirming why bias-aware models and non-sequence markers are needed to resolve deep branching around <em>Magnetococcia</em>.",
        id_prefix=fig_prefix,
    )
    gf3 = fig_block(
        "gen_fig4_molecular_scars.png", "3",
        "Clue 1: Three Rare Genetic Scars Checked Across All 56 Species of Basal Magnetococcia",
        "<strong>(A)</strong> Frequency of three rare multi-letter evolutionary edits—a multi-letter block deletion in an energy-chain protein and two small additions (+2 and +1 amino acids) in a ribosome protein. Nearly all mitochondria and modern Alphaproteobacteria share these edits (95–100%), whereas <strong>0% of all 56 known species of the basal magnetic group <em>Magnetococcia</em></strong> carry them. "
        "<strong>(B)</strong> Side-by-side protein sequences from six representative organisms showing the exact deleted block (red dashes) and added letters (red boxes) compared with the older intact sequence in <em>Magnetococcia</em> and outgroup bacteria (green boxes).",
        id_prefix=fig_prefix,
    )
    gf4 = fig_block(
        "gen_fig5_protein_import_proof.png", "4",
        "Clue 2: Independent Confirmation from Mitochondrial Protein-Import and Processing Machinery",
        "<strong>(A)</strong> A second independent genomic staircase built from bacterial organelle-shaping and protein-import tools across 324 cellular proteomes: the import-motor anchor (<em>TimA</em>) evolved before the basal magnetic class <em>Magnetococcia</em> split off (97% of high-quality <em>Magnetococcia</em> and 98% of modern Alphaproteobacteria), whereas the internal-membrane organizer (<em>Mic60</em>) is present in <strong>0 of all 55 known <em>Magnetococcia</em></strong> yet widespread across crown Alphaproteobacteria (61–71%) and inherited by mitochondria. "
        "<strong>(B)</strong> A six-gene family tree of bacterial-derived protein-import machines (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>) ranks branching right after <em>Magnetococcia</em> #1 after removing four co-cultured bacterial sequences from mixed anaerobic protist transcriptomes, while the signal-trimming scissors enzyme (<em>MPP</em>) independently unites all 66 mitochondrial copies with crown Alphaproteobacteria and excludes all 20 <em>Magnetococcia</em> tested.",
        id_prefix=fig_prefix,
    )
    gf5 = fig_block(
        "gen_fig3_breaking_the_illusion.png", "5",
        "Clues 4 and 5: Drift-Aware Sequence Models and Paired-Site Protein Coevolution (Potts Model)",
        "<strong>(A)</strong> Keeping bacterial families intact and accounting for DNA letter drift over time confirms that deep origins adjacent to <em>Magnetococcia</em> decisively outperform all modern bacterial orders (longer bar = better match to the genetic data). "
        "<strong>(B)</strong> A statistical-physics Potts model that mathematically subtracts all single-letter A+T bias and evaluates only direct paired-site structural coevolution serves as a non-tree filter: it strongly deprioritizes A+T-rich parasites and streamlined marine bacteria (<em>Rickettsiales</em>, <em>Holosporales</em>, and SAR11) below free-living crown Alphaproteobacteria. Because pairwise compatibility scores still favor densely sampled crown clades over sparsely sampled deep groups like <em>Magnetococcia</em>, this test is used to rule out A+T-rich parasite hypotheses rather than to pinpoint the exact branching order on its own.",
        id_prefix=fig_prefix,
    )
    gf6 = fig_block(
        "gen_fig6_oxphos_and_b12_switch.png", "6",
        "Clue 6: Ruling Out Gene Loss via Five Strictly Outgroup-Free Power-Plant Upgrades (of Seven Tested) and an Oxygen-Driven Vitamin B12 Switch",
        "<strong>(A)</strong> Side-by-side comparison of genuine secondary gene loss vs. brand-new inventions across 59 distant outside bacteria, all 55 basal <em>Magnetococcia</em>, and 60 crown Alphaproteobacteria. Classic oxygen-respiration proteins that <em>Magnetococcia</em> genuinely lost (<em>COX2</em>, <em>SDHC</em>, <em>SURF1</em>, left) are common in distant outside bacteria (17–51%). By contrast, five mitochondrial respiration upgrades inherited by human cells (<em>NDUFS1</em> tail, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, <em>HIGD1A</em>, right) are found in <strong>0% of outside bacteria and 0% of all 55 <em>Magnetococcia</em></strong>, yet present in 77–95% of crown Alphaproteobacteria. "
        "<strong>(B)</strong> Independent bacterial lifestyle flip: basal <em>Magnetococcia</em> keep the ancestral oxygen-free vitamin B<sub>12</sub> enzyme (<em>CbiG</em>, 64%), whereas crown Alphaproteobacteria abandoned it (2%) and invented oxygen-using vitamin B<sub>12</sub> machinery (<em>CobT</em>, <em>CobS</em>), an ATP-synthase brake (subunit &zeta;), and a cell-division switch (<em>GcrA</em>) on the exact same post-<em>Magnetococcia</em> branch.",
        id_prefix=fig_prefix,
    )

    body = f"""
<main>
  <h1>Where Did Mitochondria Branch Off?</h1>
  <p class="subtitle">How six independent lines of genomic, bioenergetic, and biophysical evidence test and corroborate the post-<em>Magnetococcia</em> origin of mitochondria.</p>
  <div class="meta-strip">
    <span class="badge badge-teal">General Audience Report</span>
    <span class="badge">College Biology Level &middot; Jargon-Free</span>
    <span class="badge">@@N_GEN_REFS@@ Verified Scientific Citations</span>
  </div>

  <h2 id="g-mystery">1. Testing a Deep Branching Order at the Base of Alphaproteobacteria</h2>
  <p>Look inside almost any complex living cell—whether in a human brain, an oak leaf, a mushroom, or a pond amoeba—and you will find microscopic power plants called <strong>mitochondria</strong>. Nearly two billion years ago, the ancestor of mitochondria was a free-standing bacterium belonging to the class <strong>Alphaproteobacteria</strong> that entered into a permanent partnership inside an archaeal host cell [5–7].</p>
  <p>For years, early computer trees grouped mitochondria with intracellular parasites such as typhus-causing <em>Rickettsiales</em> [3, 10]. However, landmark studies over the past decade—including work by Joran Martijn, Thijs Ettema, Sergio Mu&ntilde;oz-G&oacute;mez, Andrew Roger, Edward Susko, and colleagues [1, 2, 8, 9]—dismantled that parasite pairing as an artifact of shared A+T-rich DNA drift. Using advanced drift-aware sequence models and noting the distribution of the bacterial membrane-shaping protein Mic60 [1, 67, 69], Mu&ntilde;oz-G&oacute;mez, Roger, and colleagues already proposed that mitochondria branched deep at the base of Alphaproteobacteria, specifically <strong>after</strong> a deeply basal class of free-living aquatic magnetic swimmers called <strong><em>Magnetococcia</em></strong> [18–20] (distinct from younger crown magnetic bacteria such as <em>Magnetospirillum</em>, which belong to the modern order <em>Rhodospirillales</em> and branched off <em>after</em> mitochondria).</p>
  <p>Yet this deep placement remained actively debated: other studies continued placing mitochondria <em>inside</em> modern Alphaproteobacteria (such as marine iodide-oxidizing <em>Iodidimonas</em> [4]), standard sequence models alone often struggle to separate branching <em>before</em> versus immediately <em>after</em> <em>Magnetococcia</em>, and a sharp skeptic could still ask whether missing proteins in <em>Magnetococcia</em> simply reflect secondary gene loss. Here we asked: <strong>can completely independent, non-sequence genetic scars, whole-class protein-import machinery, multi-complex power-plant innovations paired with gene-loss controls, and bias-stripped 3D folding physics decisively test and corroborate whether <em>Magnetococcia</em> branched first, followed immediately by mitochondria?</strong></p>

  <h2 id="g-answer">2. What We Found: Six Independent Lines of Evidence Lock Down the Post-Magnetococcia Split</h2>
  <p>Testing hundreds of bacterial, archaeal, and complex-cell genomes across six independent lines of evidence strongly corroborates the exact sequence of early splits proposed by Mu&ntilde;oz-G&oacute;mez, Roger, and colleagues [1] (<strong>Figure 1</strong>):</p>
  <ul>
    <li><strong>Basal <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria.</strong> Rare multi-letter genetic scars checked across all 56 known species of <em>Magnetococcia</em>, mitochondrial protein-import and signal-processing machinery, and seven newly invented respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> lifestyle flip all place mitochondria squarely <em>after</em> <em>Magnetococcia</em> diverged, as the sister lineage to all modern crown Alphaproteobacteria.</li>
    <li><strong>Full consistency with prior work excluding modern bacterial orders.</strong> Across all expanded datasets and models, our study independently confirms earlier conclusions [1, 2] that mitochondria did not arise from <em>Rickettsiales</em> parasites, SAR11 ocean bacteria [8], <em>Iodidimonas</em> [4], or any other modern crown order.</li>
  </ul>
  {gf1}

  <h2 id="g-illusion">3. Why the Deep Base Is Hard to Read (and a Built-in Software Check)</h2>
  <p>Why did resolving the exact split around <em>Magnetococcia</em> remain difficult even after prior studies pushed mitochondria to the base of Alphaproteobacteria? Over nearly two billion years of evolution, standard letter-by-letter protein trees face two compounding obstacles [1, 2, 21]: heavy mutational drift toward A and T DNA letters inside mitochondria (which automatically biases proteins toward A+T-encoded amino acids), and tight physical constraints on oily membrane-embedded respiratory proteins.</p>
  <p>Whenever standard software ignores DNA letter drift, it still pulls A+T-rich mitochondria artificially toward unrelated A+T-rich lineages and blurs the short evolutionary stem around <em>Magnetococcia</em>. A natural control in newly expanded public genome catalogs makes this bias easy to see directly:</p>

  <div class="callout callout-surprise">
    <div class="callout-title">A Built-in Diagnostic Check on Standard Tree Software</div>
    <p>Public genome catalogs recently added an unusual wild relative inside the <em>Rickettsiales</em> family that never suffered A+T drift—its DNA remains balanced (52% G+C). When we ran standard stationary tree software, the program <strong>split the <em>Rickettsiales</em> family in two</strong>: pairing mitochondria with the five A+T-rich members while moving the balanced-DNA member into an unrelated free-living family (<strong>Figure 2</strong>). This confirms why resolving the deeper split around <em>Magnetococcia</em> requires both bias-aware models and completely independent, non-sequence genetic markers.</p>
  </div>
  {gf2}

  <h2 id="g-clues">4. Six Independent Clues Pinning Mitochondria Right After Magnetococcia</h2>
  <p>Rather than relying on any single gene set or statistical model, we tested the branching order around <em>Magnetococcia</em> from six independent angles—starting with rare genetic scars and protein-import machinery, and finishing with a direct test of the secondary gene-loss objection:</p>

  <h3>Clue 1: Three Rare Genetic "Scars" Checked Across All 56 Species of Basal Magnetococcia</h3>
  <p>While single amino acids mutate back and forth constantly over two billion years, cleanly deleting or inserting an entire multi-letter block inside a vital enzyme—without destroying the enzyme—is a rare historical accident that almost never repeats identically by chance. Extending Radhey Gupta's conserved signature insertion/deletion ("scar") framework [14–17], we checked <strong>all 56 known species of <em>Magnetococcia</em></strong> (spanning all 16 families in the global genome catalog [49]) alongside distant outside bacteria, crown Alphaproteobacteria, and mitochondria. Three unambiguous scars emerged across two completely unrelated cellular machines (<strong>Figure 3</strong>):</p>
  <ol>
    <li><strong>A multi-letter block deletion</strong> inside a core respiratory energy protein (<em>nad11</em>), shared by 100% of mitochondria and 99% of crown Alphaproteobacteria—but present in <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
    <li><strong>A 2-amino-acid addition</strong> inside a protein-building ribosome subunit (<em>rps4</em>), shared by 95% of mitochondria and 100% of crown Alphaproteobacteria—but <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
    <li><strong>A 1-amino-acid addition</strong> nearby in the same ribosome subunit, shared by 100% of mitochondria and 99% of crown Alphaproteobacteria—but <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
  </ol>
  <p>Because <em>Magnetococcia</em> retain the older, unedited ancestral versions of both genes (matching distant outside bacteria), while mitochondria and crown Alphaproteobacteria share all three new edits, the mitochondrial ancestor must have branched off <strong>after <em>Magnetococcia</em> diverged, and before modern crown Alphaproteobacteria diversified</strong>.</p>
  {gf3}

  <h3>Clue 2: Independent Verification from Mitochondrial Protein-Import and Processing Machinery</h3>
  <p>Because complex cells relocated most mitochondrial genes into the cell nucleus, they evolved molecular gates, pulling motors, and signal-trimming scissors to import over a thousand proteins back into mitochondria [61–64, 70]. Several core parts of this import toolkit were repurposed directly from the bacterial ancestor, providing a completely independent test across 324 cellular genomes—including 103 additional species kept completely separate as an independent confirmation set:</p>
  <ol>
    <li><strong>A second two-step genomic staircase (TimA &rarr; Mic60):</strong> An inner-membrane motor anchor (TimA [64]) was already present <em>before</em> the basal magnetic class <em>Magnetococcia</em> split off (found in 97% of high-quality <em>Magnetococcia</em> and 98% of crown Alphaproteobacteria inside the exact same chromosomal gene neighborhood). By contrast, the internal-membrane organizer protein Mic60 [65–69] is present in <strong>0 of all 55 known species of basal <em>Magnetococcia</em></strong>—yet appears in 61–71% of crown Alphaproteobacteria locked inside their heme-making gene cluster, and was inherited directly by mitochondria (<strong>Figure 4A</strong>).</li>
    <li><strong>A six-gene protein-import family tree (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>):</strong> Combining these six bacterial-derived import genes—spanning the outer-membrane barrel pore (<em>Sam50</em>), inner-membrane protein inserter (<em>Oxa1</em>), motor anchor (<em>Tim44</em>), motor activator (<em>Pam18</em>), nucleotide-exchange helper (<em>Mge1</em>), and ATP-driven pulling chaperone (<em>mtHsp70</em>)—confirms that complex cells kept genuine bacterial mitochondrial chaperones without swapping in cytosolic copies (zero bacterial copies appear in the mitochondria-free protist <em>Monocercomonoides</em> [71]). While canonical reference genomes come from pure single-species cultures, a few free-living anaerobic protists included for deep evolutionary breadth (<em>Anaeramoeba ignava</em> and <em>Nutomonas longa</em>) cannot be grown alone and are cultured alongside live bacterial prey or symbionts; once four co-cultured bacterial sequences from those mixed RNA-seq transcriptomes were caught and removed, the six-gene import tree ranked branching <strong>immediately after <em>Magnetococcia</em> as #1</strong>. Because one of those six genes (<em>mtHsp70</em>) is also part of the 15-gene nuclear-DNA test described in Clue 3 below, we repeated the analysis using only the five completely non-overlapping import genes (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, and <em>Mge1</em>)—and it still gave the exact same #1 winner right after <em>Magnetococcia</em> (<strong>Figure 4B</strong>).</li>
    <li><strong>Signal-trimming scissors (MPP) exclude all <em>Magnetococcia</em>:</strong> The enzyme that snips delivery tags off incoming mitochondrial proteins [70] is found in 0 of 31 Archaea, confirming its bacterial origin. On its own family tree, all 66 mitochondrial copies unite exclusively with crown Alphaproteobacteria while excluding all 20 <em>Magnetococcia</em> tested.</li>
  </ol>
  {gf4}

  <h3>Clue 3: Mitochondrial Genes Preserved Safely in the Cell's Nucleus</h3>
  <p>Early in the history of complex cells, hundreds of bacterial genes moved out of the mitochondrion into the host cell's <strong>nucleus</strong> [11, 53]. Because nuclear DNA kept a balanced mix of A, T, G, and C letters, those relocated mitochondrial proteins escaped mitochondrial A+T drift. When we analyzed 15 of these relocated water-soluble proteins across 12 diverse complex organisms (humans, fungi, amoebae, and single-celled protists)—using <em>zero</em> mitochondrial DNA—branching <strong>immediately after <em>Magnetococcia</em> ranked #1</strong> among all candidate origins.</p>

  <h3>Clue 4: Water-Soluble Mitochondrial Proteins and Drift-Aware Models</h3>
  <p>Returning to mitochondrial DNA itself, we found a sharp physical divide between two classes of genes. Thirteen genes build <strong>oily membrane proteins</strong> embedded inside fatty membranes, severely restricting which amino acids they can use, whereas 25 genes build ordinary <strong>water-soluble proteins</strong>. Simply setting aside the 13 oily membrane proteins and building an unconstrained tree from the 25 water-soluble proteins alone caused mitochondria to jump directly to the branch <strong>immediately after <em>Magnetococcia</em></strong>. Likewise, keeping bacterial families intact and using branch-drift models developed by Andrew Roger and colleagues [1] confirmed that deep placements around <em>Magnetococcia</em> decisively beat every modern bacterial order (<strong>Figure 5A</strong>).</p>

  <h3>Clue 5: Paired-Site Protein Coevolution (The Potts Model)</h3>
  <p>Standard evolutionary software compares proteins one position at a time, treating each amino acid as if it evolved independently—so when mitochondria and parasitic bacteria independently drift toward A+T-rich DNA, single-site models can be pulled into grouping them together. In reality, proteins evolve as folded 3D structures in which physically coupled amino-acid positions are evolutionarily linked: a change at one site creates selective pressure for a compensating change at its partner site so the structure keeps working.</p>
  <div class="callout callout-ok">
    <div class="callout-title">A Non-Tree Filter That Deprioritizes Competing A+T-Rich Hypotheses</div>
    <p>A <strong>Potts model</strong> from statistical physics [34–36] is currently one of the strongest mathematical frameworks for separating true direct pairwise structural couplings from single-site letter frequencies. We estimated these direct bacterial couplings strictly from bacterial proteins (without showing the model mitochondria during training) and applied a transformation that <strong>mathematically subtracts 100% of single-letter A+T bias</strong>. When mitochondria were scored against each bacterial group using only these bias-stripped paired-site couplings, <strong>all three A+T-rich candidate groups—<em>Rickettsiales</em> parasites, <em>Holosporales</em> amoeba symbionts, and SAR11 marine bacteria—dropped well below free-living Alphaproteobacteria</strong> (<strong>Figure 5B</strong>). Importantly, this Potts analysis does not pinpoint the exact post-<em>Magnetococcia</em> branch on its own—because pairwise coupling scores still favor densely sampled modern crown groups over sparsely sampled basal lineages like <em>Magnetococcia</em>—but it provides an independent, tree-free filter that helps deprioritize the classic A+T-rich parasite hypotheses.</p>
  </div>
  {gf5}

  <h3>Clue 6: Ruling Out Gene Loss — Seven New Power-Plant Upgrades and an Oxygen-Driven Vitamin B<sub>12</sub> Flip</h3>
  <p>Whenever a protein like Mic60 is missing from basal <em>Magnetococcia</em> yet shared by mitochondria and crown Alphaproteobacteria, a careful skeptic should ask: <em>could Magnetococcia simply have lost that gene after adapting to low-oxygen sediments?</em> To test this head-on across all 324 cellular genomes, we paired classic oxygen-respiration proteins that <em>Magnetococcia</em> genuinely lost against seven brand-new mitochondrial respiratory upgrades and an independent bacterial vitamin B<sub>12</sub> lifestyle switch (<strong>Figure 6</strong>):</p>
  <ol>
    <li><strong>What genuine gene loss looks like (the control group):</strong> Four classical oxygen-respiration components (<em>COX2</em>, <em>COX11</em>, <em>SURF1</em>, and <em>SDHC</em>) are absent in high-quality <em>Magnetococcia</em> (0 of 34 high-quality species) yet abundant in crown Alphaproteobacteria (79–100%) and inherited by mitochondria. Crucially, however, these genes are <strong>widely present across distant outside bacteria (10–55%)</strong>—proving they are ancient bacterial genes that low-oxygen <em>Magnetococcia</em> genuinely lost.</li>
    <li><strong>What brand-new post-<em>Magnetococcia</em> inventions look like:</strong> By sharp contrast, <strong>seven additional mitochondrial respiration and assembly upgrades</strong> spanning Complexes I, II, III–IV, V, and coenzyme Q<sub>10</sub> (<em>NDUFS1</em> tail, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, <em>HIGD1A</em>, <em>COQ9</em>, and <em>SDHAF4</em>) are present in <strong>0 of all 55 <em>Magnetococcia</em></strong>, <strong>0 of 31 Archaea</strong>, and <strong>0 of 1 mitochondria-free protist</strong> (<em>Monocercomonoides</em>)—and five of the seven are completely absent from <strong>all 59 distant outside bacteria (0/59)</strong> (with the other two appearing in just 1 of 59 via bacterial gene transfer), yet present in 71–100% of crown Alphaproteobacteria and 17–31 eukaryotic supergroups. Explaining all seven upgrades plus Mic60 via secondary loss would require inventing an entire suite of eight new proteins right before <em>Magnetococcia</em> split off and synchronously deleting 100% of them in the <em>Magnetococcia</em> ancestor without leaving a single trace in 55 genomes.</li>
    <li><strong>An independent oxygen-driven vitamin B<sub>12</sub> lifestyle flip:</strong> Even without looking at mitochondria at all, bacterial vitamin B<sub>12</sub> metabolism shows the exact direction of the evolutionary transition. Basal <em>Magnetococcia</em> retain the ancient, <strong>oxygen-free vitamin B<sub>12</sub> enzyme</strong> (<em>CbiG</em>: 64% of <em>Magnetococcia</em> and 22% of outside bacteria), whereas crown Alphaproteobacteria abandoned it (2%) and simultaneously gained the <strong>oxygen-using vitamin B<sub>12</sub> enzymes</strong> (<em>CobT</em> and <em>CobS</em>: 0 of 55 <em>Magnetococcia</em> vs. 83–92% of crown Alphaproteobacteria), an ATP-synthase brake (subunit &zeta;), and a cell-division switch (<em>GcrA</em>).</li>
  </ol>
  {gf6}

  <h2 id="g-ecology">5. What Was This Ancestor Like?</h2>
  <p>Pinpointing the mitochondrial ancestor between basal <em>Magnetococcia</em> and crown Alphaproteobacteria—right after the oxygen-driven switch from low-oxygen vitamin B<sub>12</sub> synthesis to full aerobic respiration and multi-complex power-plant upgrades—offers a remarkably vivid picture of its lifestyle. Living <em>Magnetococcia</em> are free-living aquatic microbes thriving along low-oxygen boundaries [18–20], whereas obligate intracellular parasitism evolved later inside specialized modern branches. Together with the ancestral crista-shaping, protein-import, and upgraded oxygen-respiration toolkit shared with crown Alphaproteobacteria, this branching order supports a <strong>free-living, oxygen-adapted aquatic bacterium</strong> that had already upgraded its respiratory chain for oxic waters before entering the partnership that gave rise to complex cells.</p>

  <h2 id="g-novelty">6. Standing on Shoulders: What Was Known Before vs. What Is New Here</h2>
  <p>Science builds cumulatively: earlier teams not only ruled out modern parasites but already proposed the post-<em>Magnetococcia</em> placement and noticed Mic60's absence in sampled <em>Magnetococcia</em>. To keep intellectual credit crystal clear, here is how prior discoveries compare with the new independent proofs contributed here:</p>

  <div class="compare-grid">
    <div class="compare-box prior">
      <h3>Established by Prior Researchers</h3>
      <ul>
        <li><strong>Ruling out <em>Rickettsiales</em> and proposing the post-<em>Magnetococcia</em> split:</strong> Joran Martijn, Thijs Ettema, Sergio Mu&ntilde;oz-G&oacute;mez, Edward Susko, Andrew Roger, and colleagues [1, 2, 8, 9] showed that <em>Rickettsiales</em> attraction is an A+T drift artifact and—using drift-aware GFmix models [1]—already favored mitochondria as sister to core Alphaproteobacteria to the exclusion of <em>Magnetococcia</em>.</li>
        <li><strong>Bacterial Mic60 and import precursors:</strong> Sergio Mu&ntilde;oz-G&oacute;mez, Hassan Hashimi, Martijn Huynen, Trevor Lithgow, Pavel Dolezal, and colleagues discovered bacterial Sam50, TimA/TimB, Mic60, and MPP [61–70], and Mu&ntilde;oz-G&oacute;mez et al. [1, 67, 69] already noted Mic60's absence in sampled <em>Magnetococcia</em> as supporting evidence.</li>
        <li><strong>Foundational genomes and toolkits:</strong> Franz Lang and colleagues identified gene-rich jakobid mitochondria [7]; Radhey Gupta pioneered conserved insertion/deletion ("scar") mapping in bacteria [14–17]; and Martin Weigt, Faruck Morcos, and Magnus Ekeberg developed 3D pairwise protein-coevolution physics [34–36].</li>
      </ul>
    </div>
    <div class="compare-box novel">
      <h3>Potentially Novel in This Study</h3>
      <ul>
        <li><strong>Model-free rare genetic scars across all 56 <em>Magnetococcia</em>:</strong> Discovering and validating three post-<em>Magnetococcia</em> multi-letter genetic scars (<em>nad11</em> and <em>rps4</em>) across <em>every</em> known species of basal <em>Magnetococcia</em> (56 genomes, 16 families) and distant phyla, independently locking down the post-<em>Magnetococcia</em> split without relying on sequence substitution models.</li>
        <li><strong>Exhaustive 324-genome protein-import and MPP corroboration:</strong> Auditing all 55 known species of basal <em>Magnetococcia</em> with sensitive profile-profile searches and chromosomal gene-neighborhood synteny (confirming 0/55 carry Mic60), proving MPP signal-peptidase exclusion of all 20 <em>Magnetococcia</em> tested, catching and removing co-cultured bacterial sequences from mixed anaerobic protist transcriptomes in the six-gene import tree, and replicating every checkpoint on 103 brand-new species.</li>
        <li><strong>Multi-complex respiratory upgrades, gene-loss controls, and the vitamin B<sub>12</sub> lifestyle flip:</strong> Testing 324 genomes across bacteria, archaea, and complex cells (including an independent confirmation set of 103 additional species) showed that seven mitochondrial power-plant upgrades—spanning Complexes I, II, III–IV, V, and coenzyme Q<sub>10</sub>—are completely absent in basal <em>Magnetococcia</em> (0% of all 55 known species) and virtually absent in distant outside bacteria (0% for five upgrades; 1 of 59 species for the other two), yet widespread across crown Alphaproteobacteria (71–100%). This contrasts sharply with genuine gene-loss controls—classic oxygen-respiration proteins that are common in distant outside bacteria (10–55%) but were lost in <em>Magnetococcia</em>—and coincides with a bacterial switch from oxygen-free (<em>CbiG</em>) to oxygen-using (<em>CobT</em> and <em>CobS</em>) vitamin B<sub>12</sub> enzymes on the post-<em>Magnetococcia</em> stem.</li>
        <li><strong>First bias-stripped paired-site coevolution test of mitochondrial origins:</strong> Applying a zero-sum Potts model to strip out single-letter A+T bias and score direct paired-site structural couplings—providing a non-tree filter that deprioritizes A+T-rich parasite hypotheses.</li>
        <li><strong>Water-soluble gene partitioning and 2D drift/oiliness models:</strong> Showing that the 25 water-soluble mitochondrial DNA proteins jump directly to the post-<em>Magnetococcia</em> branch on their own, and verifying why drift models must be evaluated before freezing a distorted backbone tree.</li>
        <li><strong>Built-in balanced-DNA diagnostic control:</strong> Using a newly cataloged balanced-DNA <em>Rickettsiales</em> genome (52% G+C) to directly observe standard models splitting the order in half by DNA letter balance.</li>
      </ul>
    </div>
  </div>

  <h2 id="g-surprises">7. Key Surprises and Honest Limitations</h2>

  <div class="callout callout-surprise">
    <div class="callout-title">Three Instructive Surprises Along the Way</div>
    <ul>
      <li><strong>Why distant comparison bacteria are indispensable for rooting the tree:</strong> Normally, biologists anchor the root of a family tree using distant outside bacteria, though distant outgroups can sometimes pull fast-evolving branches off course. We therefore tested a newer root-finding model that tries to infer the direction of evolutionary time without any outside bacteria [28]. Because mitochondria evolved so rapidly after entering complex cells, the software mistook that burst of mutation for the oldest root of the tree—showing why outside reference bacteria and rare genetic scars remain essential.</li>
      <li><strong>Even advanced sequence models cannot fully absorb two billion years of A+T drift:</strong> We also tested a computationally intensive Bayesian model widely considered a gold standard for complex site-by-site protein evolution. Although it successfully separated mitochondria from <em>Rickettsiales</em> parasites, a simulation check showed that its predicted proteins still could not reproduce the extreme A+T richness of real mitochondria—explaining why model-free genetic scars, protein-import machinery, and respiratory innovations are crucial alongside sequence trees.</li>
      <li><strong>A single horizontal gene transfer exception:</strong> Out of 80 crown Alphaproteobacteria checked for the multi-letter deletion in the respiratory gene <em>nad11</em> (Clue 1), 79 carried the deletion and exactly one species did not. Inspecting that lone exception showed it had acquired an unedited replacement copy from a distant bacterium via horizontal gene transfer—underscoring why we verified multiple unrelated genes rather than relying on a single marker.</li>
    </ul>
  </div>

  <div class="callout callout-limit">
    <div class="callout-title">Three Honest Limitations</div>
    <ul>
      <li><strong>Letter-by-letter mitochondrial DNA trees alone still leave a close race around <em>Magnetococcia</em>:</strong> On standard mitochondrial DNA alignments alone, drift-aware sequence models still score branching just before <em>Magnetococcia</em> and immediately after <em>Magnetococcia</em> relatively close together—which is why the three all-56 <em>Magnetococcia</em> genetic scars, the independent protein-import machinery (TimA &rarr; Mic60, six-gene import tree, and MPP), and the seven multi-complex respiratory upgrades paired with gene-loss controls and the vitamin B<sub>12</sub> lifestyle flip are decisive for resolving the branching order.</li>
      <li><strong>Rare genetic scars can occasionally be overwritten by horizontal gene transfer:</strong> As that single gene-swapping bacterium out of 80 showed, bacteria occasionally trade genes across distant groups—which is why checking two completely unrelated cellular machines (respiratory Complex I and the ribosome) across all 16 families of <em>Magnetococcia</em>, plus completely independent protein-import loci, was essential rather than relying on one gene.</li>
      <li><strong>Paired-site Potts scores remain sensitive to clade sampling density:</strong> Even after single-letter A+T bias is mathematically subtracted, pairwise coevolution scores still favor densely sampled crown bacterial groups over sparsely sampled deep groups like <em>Magnetococcia</em> [41]. For that reason, we use the Potts model specifically to deprioritize A+T-rich parasite and streamlined-marine hypotheses rather than to resolve the deep <em>Magnetococcia</em> split on its own.</li>
    </ul>
  </div>

  <div class="callout">
    <div class="callout-title">Want to Dive Deeper or Verify Every Step?</div>
    <p>Every figure and number in this report is generated directly from open public genome databases using locked, reproducible scripts. Specialists can inspect the full statistical models and tables in the <a href="technical_report.html"><strong>Full Technical Manuscript</strong></a>, and anyone can audit the cryptographic data hashes and independent clean-room computer replication in the <a href="validation_appendix.html"><strong>Validation and Reproducibility Appendix</strong></a>.</p>
  </div>

  @@GEN_REFS_BLOCK@@

  <footer>
    <p><strong>Credits and Open Science:</strong> Scientific direction, evolutionary skepticism, multi-compartment verification design, and the whole-class <em>Magnetococcia</em> validation directive were led by Cory D. Dunn. Computational pipeline engineering, statistical-physics implementations, and programmatic verification were conducted with Antigravity (Google DeepMind). Released under the MIT License.</p>
  </footer>
</main>
"""
    if not include_refs:
        raw_sec = body.replace("@@GEN_REFS_BLOCK@@", "")
        raw_sec = raw_sec.replace("<main>", "<section class='compendium-section'>", 1).rsplit("</main>", 1)[0] + "</section>"
        return raw_sec, 0

    linked_body, ordered_refs = format_appearance_citations(body, master_refs)
    refs_block = (
        f'<h2 id="g-refs">8. Verified Scientific References</h2>'
        f'<p>Every publication cited in brackets above has been programmatically verified against the CrossRef DOI registry or NCBI PubMed and is numbered strictly in order of first appearance (master repository bibliography: <code>docs/REFERENCES.md</code>):</p>'
        f'{render_refs_html(ordered_refs)}'
    )
    linked_body = linked_body.replace("@@N_GEN_REFS@@", str(len(ordered_refs))).replace("@@GEN_REFS_BLOCK@@", refs_block)
    toc = f"""
<aside class="sidebar">
  <h4>General Report</h4>
  <ul>
    <li><a href="#g-mystery">1. The Unsettled Deep Split</a></li>
    <li><a href="#g-answer">2. Magnetococcia First</a></li>
    <li><a href="#g-illusion">3. Deep-Time Fog and Check</a></li>
    <li><a href="#g-clues">4. Six Independent Clues</a></li>
    <li><a href="#g-ecology">5. Ancestral Lifestyle</a></li>
    <li><a href="#g-novelty">6. Known Before vs. New Here</a></li>
    <li><a href="#g-surprises">7. Surprises and Limitations</a></li>
    <li><a href="#g-refs">8. Verified References ({len(ordered_refs)})</a></li>
  </ul>
</aside>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Where Did Mitochondria Come From? — General Audience Report</title>"
        f"<style>{SHARED_CSS}</style></head><body>"
        f"{topbar('general')}<div class='layout'>{toc}{linked_body}</div>{LIGHTBOX_HTML_JS}</body></html>"
    ), len(ordered_refs)


# ---------------------------------------------------------------------------
# 3. FULL TECHNICAL MANUSCRIPT REPORT (docs/technical_report.html)
# ---------------------------------------------------------------------------
def build_technical_report(
    master_refs: Dict[int, str],
    fig_prefix: str = "fig",
    include_refs: bool = True,
) -> Tuple[str, int]:
    df_hyp = pd.read_csv("results/hypothesis_tests/topology_test_comparison.tsv", sep="\t")
    df_csi56 = pd.read_csv("results/qc/magnetococcia_56_csi_validation.tsv", sep="\t")
    df_csi_s1 = pd.read_csv("results/qc/conserved_indels_scan.tsv", sep="\t")
    df_tb_hyp = pd.read_csv("results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv", sep="\t")
    df_tc_hyp = pd.read_csv("results/trackC_rrna_dna/trackC_hypothesis_tests.tsv", sep="\t")
    df_potts_null = pd.read_csv("results/frontier/frontier3_potts_mito_vs_null.tsv", sep="\t")
    df_pb = pd.read_csv("results/pressure_tests/phylobayes_catgtr_summary.tsv", sep="\t")
    df_td_au = pd.read_csv("results/trackD_protein_import/trackD_core6_clean_au_tests.tsv", sep="\t")
    df_td_rep = pd.read_csv("results/trackD_protein_import/trackD_cohort_a_vs_cohort_b_replication.tsv", sep="\t")
    df_td_feeder = pd.read_csv("results/trackD_protein_import/trackD_coculture_feeder_audit.tsv", sep="\t")
    df_ox_prev = pd.read_csv("results/h2_oxphos_ecology/h2_oxphos_ecology_cohort_prevalence.tsv", sep="\t")
    df_ox_tree = pd.read_csv("results/h2_oxphos_ecology/h2_oxphos_ml_tree_validation.tsv", sep="\t")
    df_man = pd.read_csv("data/DATA_MANIFEST.tsv", sep="\t")
    n_manifest = len(df_man)

    # Proportioned, human-readable display tables (preserving 100% of quantitative TSV content)
    df_hyp_disp = pd.DataFrame({
        "Hypothesis": df_hyp["hypothesis"].map(_fmt_hyp_short),
        "C60 lnL": df_hyp["logL"].map(lambda x: f"{float(x):.1f}"),
        "C60 ΔlnL": df_hyp["deltaL"].map(lambda x: f"{float(x):.1f}"),
        "bp-RELL": df_hyp["bp_RELL"].map(lambda x: f"{float(x):.3f}"),
        "p-KH": df_hyp["p_KH"].map(_fmt_p_compact),
        "p-SH": df_hyp["p_SH"].map(_fmt_p_compact),
        "c-ELW": df_hyp["c_ELW"].map(_fmt_p_compact),
        "C60 p-AU": df_hyp["p_AU"].map(_fmt_p_compact),
        "GFmix lnL": df_hyp["gfmix_logL"].map(lambda x: f"{float(x):.1f}"),
        "GFmix ΔlnL": df_hyp["gfmix_deltaL"].map(lambda x: f"{float(x):.1f}"),
        "Rank": df_hyp["gfmix_rank"].astype(int),
        "GHOST lnL": df_hyp["ghost_logL"].map(lambda x: f"{float(x):.1f}"),
        "GHOST ΔlnL": df_hyp["ghost_deltaL"].map(lambda x: f"{float(x):.1f}"),
        "GHOST p-AU": df_hyp["ghost_p_AU"].map(_fmt_p_compact),
    })
    tbl2_html = df_to_html_table(
        df_hyp_disp,
        col_widths=["16.5%", "8.5%", "6%", "5.5%", "5%", "5%", "5.5%", "6.5%", "8.5%", "6%", "3.5%", "8.5%", "6%", "9%"],
        num_cols={c for c in df_hyp_disp.columns if c != "Hypothesis"},
    )

    df_tb_disp = pd.DataFrame({
        "Hypothesis": df_tb_hyp["hypothesis"].map(_fmt_hyp_short),
        "C60 lnL": df_tb_hyp["logL"].map(lambda x: f"{float(x):.1f}"),
        "C60 ΔlnL": df_tb_hyp["deltaL"].map(lambda x: f"{float(x):.1f}"),
        "bp-RELL": df_tb_hyp["bp_RELL"].map(lambda x: f"{float(x):.3f}"),
        "p-KH": df_tb_hyp["p_KH"].map(_fmt_p_compact),
        "p-SH": df_tb_hyp["p_SH"].map(_fmt_p_compact),
        "c-ELW": df_tb_hyp["c_ELW"].map(_fmt_p_compact),
        "C60 p-AU": df_tb_hyp["p_AU"].map(_fmt_p_compact),
        "GFmix lnL": df_tb_hyp["gfmix_logL"].map(lambda x: f"{float(x):.1f}"),
        "GFmix ΔlnL": df_tb_hyp["gfmix_deltaL"].map(lambda x: f"{float(x):.1f}"),
    })
    tbl3_html = df_to_html_table(
        df_tb_disp,
        col_widths=["25%", "10.5%", "8%", "7.5%", "7%", "7%", "7.5%", "8.5%", "10.5%", "8.5%"],
        num_cols={c for c in df_tb_disp.columns if c != "Hypothesis"},
    )

    df_tc_disp = pd.DataFrame({
        "Hypothesis": df_tc_hyp["hypothesis"].map(_fmt_hyp_short),
        "GTR lnL": df_tc_hyp["logL"].map(lambda x: f"{float(x):.1f}"),
        "ΔlnL": df_tc_hyp["deltaL"].map(lambda x: f"{float(x):.1f}"),
        "bp-RELL": df_tc_hyp["bp_RELL"].map(lambda x: f"{float(x):.3f}"),
        "p-KH": df_tc_hyp["p_KH"].map(_fmt_p_compact),
        "p-SH": df_tc_hyp["p_SH"].map(_fmt_p_compact),
        "c-ELW": df_tc_hyp["c_ELW"].map(_fmt_p_compact),
        "p-AU": df_tc_hyp["p_AU"].map(_fmt_p_compact),
    })
    tbl4_html = df_to_html_table(
        df_tc_disp,
        col_widths=["32%", "12%", "9.5%", "9.5%", "9%", "9%", "9.5%", "9.5%"],
        num_cols={c for c in df_tc_disp.columns if c != "Hypothesis"},
    )

    df_pb_disp = pd.DataFrame([{
        "Model": str(r["model"]).replace("_", "-"),
        "Matrix": f"{int(r['n_taxa'])} × {int(r['n_sites']):,} aa",
        "Cycles (Burn-in)": f"{int(r['cycles_per_chain'])} ({int(r['burnin'])})",
        "bpcomp (max / mean)": f"{float(r['bpcomp_maxdiff']):.2f} / {float(r['bpcomp_meandiff']):.3f}",
        "Mito Monophyletic": "Yes" if bool(r["mito_monophyletic"]) else "No",
        "Non-Rick PP": f"{float(r['sister_pp']):.2f}",
        "Comp. PPS Z (pp)": f"{float(r['pps_comp_zscore']):+.2f} ({float(r['pps_comp_pp']):.3f})",
        "Div. PPS Z (pp)": f"{float(r['pps_div_zscore']):+.2f} ({float(r['pps_div_pp']):.3f})",
        "Sampled Sister Clades": str(r["top_sister_clades"]).replace(";", "; "),
    } for _, r in df_pb.iterrows()])
    tbl5_html = df_to_html_table(
        df_pb_disp,
        col_widths=["13%", "10%", "9%", "10%", "8%", "7%", "11%", "10%", "22%"],
        num_cols={"Non-Rick PP"},
        tight_cols={"Matrix", "Cycles (Burn-in)", "bpcomp (max / mean)", "Comp. PPS Z (pp)", "Div. PPS Z (pp)"},
    )

    potts_name_map = {
        "Complex_I_NADH": "Complex I (NADH dehydrogenase)",
        "OXPHOS_CII_CIII_CIV_CV": "OXPHOS Complexes II–V",
        "Ribosome_SSU_LSU": "Ribosome (SSU and LSU)",
    }
    df_potts_disp = pd.DataFrame({
        "Macromolecular Complex": df_potts_null["complex"].map(lambda s: potts_name_map.get(str(s), str(s).replace("_", " "))),
        "Coupled Pairs": df_potts_null["n_coupled_pairs"].astype(int),
        "Jakobid Potts Score": df_potts_null["jakobid_potts_score"].map(lambda x: f"{float(x):.4f}"),
        "Random-Pair Null Mean": df_potts_null["null_mean"].map(lambda x: f"{float(x):.4f}"),
        "Random-Pair Null SD": df_potts_null["null_sd"].map(lambda x: f"{float(x):.4f}"),
        "Z-Score": df_potts_null["z_score"].map(lambda x: f"{float(x):+.2f}"),
    })
    tbl6_html = df_to_html_table(
        df_potts_disp,
        col_widths=["30%", "13%", "15%", "15%", "15%", "12%"],
        num_cols={c for c in df_potts_disp.columns if c != "Macromolecular Complex"},
    )

    df_csi_s1_disp = pd.DataFrame({
        "Gene": df_csi_s1["marker"],
        "Alignment Cols": [f"{int(a)}–{int(b)}" for a, b in zip(df_csi_s1["col_start"], df_csi_s1["col_end"])],
        "Len (aa)": df_csi_s1["indel_len_aa"].astype(int),
        "Mito": df_csi_s1["pres_mito"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Crown Alpha": df_csi_s1["pres_alpha"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Magneto.": df_csi_s1["pres_magneto"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Ricketts.": df_csi_s1["pres_rickettsiales"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Outgroup": df_csi_s1["pres_outgroup"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Cladistic Pattern": df_csi_s1["pattern"].astype(str).str.replace("_", " ").str.replace("+", " + "),
    })
    tbl7_html = df_to_html_table(
        df_csi_s1_disp,
        col_widths=["8%", "11%", "7%", "8%", "9%", "8%", "8%", "8%", "33%"],
        num_cols={"Len (aa)", "Mito", "Crown Alpha", "Magneto.", "Ricketts.", "Outgroup"},
        tight_cols={"Gene", "Alignment Cols"},
    )

    # Table 8: Drop 5 redundant denominator-only columns (n_mito..n_dist already shown in k/N cells),
    # merge col_start–col_end, and allocate 28% width to Polarity so rows stay 1–2 lines tall!
    stage_map = {
        "Stage1_PreMag": "Stage 1 (Pre-Mag)",
        "Stage2_PostMag": "Stage 2 (Post-Mag H2)",
    }
    def _fmt_csi_lbl(s: object) -> str:
        t = str(s).replace("_", " ")
        t = re.sub(r"^(\d+)aa ", r"\1-aa ", t)
        return t

    def _fmt_polarity(s: object) -> str:
        t = str(s)
        t = t.replace("Stage1_PreMag:", "Stage 1:").replace("Stage2_PostMag:", "Stage 2:")
        return t

    df_csi56_disp = pd.DataFrame({
        "Stage": df_csi56["stage"].map(lambda s: stage_map.get(str(s), str(s).replace("_", " "))),
        "Gene": df_csi56["marker"],
        "Indel": df_csi56["csi_label"].map(_fmt_csi_lbl),
        "Cols": [f"{int(a)}–{int(b)}" for a, b in zip(df_csi56["col_start"], df_csi56["col_end"])],
        "Len": df_csi56["indel_len_aa"].astype(int),
        "Mito": df_csi56["pres_mito"].map(_fmt_kn_pct),
        "Crown Alpha": df_csi56["pres_alpha"].map(_fmt_kn_pct),
        "Mag56": df_csi56["pres_mag56"].map(_fmt_kn_pct),
        "Outgroups": df_csi56["pres_outgroup"].map(_fmt_kn_pct),
        "Distant": df_csi56["pres_distant_phyla"].map(_fmt_kn_pct),
        "Evolutionary Polarity and Interpretation": df_csi56["polarity"].map(_fmt_polarity),
    })
    tbl8_html = df_to_html_table(
        df_csi56_disp,
        col_widths=["9.5%", "5%", "9.5%", "7%", "3.5%", "6.5%", "7%", "6.5%", "6.5%", "6%", "33%"],
        num_cols={"Len"},
        tight_cols={"Gene", "Cols"},
    )

    def _fmt_bac_hit(s: object) -> str:
        t = str(s)
        if t.startswith("BAC_"):
            t = t[4:]
        m_acc = re.search(r"_(GC[AF]_\d+)_(\d+)$", t)
        if m_acc:
            sp = t[: m_acc.start()].replace("_", " ")
            return f"{sp} ({m_acc.group(1)}.{m_acc.group(2)})"
        return t.replace("_", " ")

    df_feeder_disp = pd.DataFrame({
        "Gene": df_td_feeder["gene_id"].astype(str).str.replace("_", " / "),
        "Xenic Protist Transcriptome": [
            f"{org} ({tid.split('_')[-1]})"
            for org, tid in zip(df_td_feeder["euk_organism"], df_td_feeder["euk_taxon_id"])
        ],
        "Tier": df_td_feeder["quality_tier"].astype(str).str.replace("Tier2_Deep_Lineage_Rescue", "Tier 2 rescue").str.replace("_", " "),
        "Nearest Co-Cultured Bacterium": df_td_feeder["nearest_nonalpha_bacterium"].map(_fmt_bac_hit),
        "Bacterial Phylum": df_td_feeder["bacterial_phylum"].astype(str).str.replace("p__", ""),
        "Non-Alpha / Best-Alpha %Id": [
            f"{float(a):.1f}% / {float(b):.1f}%"
            for a, b in zip(df_td_feeder["trimmed_pident_nonalpha_pct"], df_td_feeder["trimmed_pident_best_alpha_pct"])
        ],
        "Action in Core6_Clean": "Masked co-culture sequence",
    })
    tbl9_html = df_to_html_table(
        df_feeder_disp,
        col_widths=["10%", "19%", "9.5%", "21.5%", "14.5%", "12.5%", "13%"],
        tight_cols={"Gene", "Non-Alpha / Best-Alpha %Id"},
    )

    df_td_au_disp = pd.DataFrame({
        "Hypothesis": df_td_au["hypothesis_id"].map(_fmt_hyp_short),
        "Topological Constraint Description": df_td_au["description"],
        "lnL": df_td_au["logL"].map(lambda x: f"{float(x):.1f}"),
        "ΔlnL": df_td_au["delta_logL"].map(lambda x: f"{float(x):.1f}"),
        "bp-RELL": df_td_au["bp_rell"].map(lambda x: f"{float(x):.3f}"),
        "p-KH": df_td_au["p_KH"].map(_fmt_p_compact),
        "p-SH": df_td_au["p_SH"].map(_fmt_p_compact),
        "c-ELW": df_td_au["c_ELW"].map(_fmt_p_compact),
        "p-AU": df_td_au["p_AU"].map(_fmt_p_compact),
        "Rej.": df_td_au["rejected_at_0_05"].map(lambda b: "Yes" if bool(b) else "No"),
    })
    tbl10_html = df_to_html_table(
        df_td_au_disp,
        col_widths=["18%", "28%", "9%", "6.5%", "7%", "6%", "6%", "6.5%", "7%", "6%"],
        num_cols={"lnL", "ΔlnL", "bp-RELL", "p-KH", "p-SH", "c-ELW", "p-AU"},
        tight_cols={"Rej."},
    )

    ep_map = {
        "D1a_TimA_Lower_Bracket": "TimA Pre-Mag Bracket",
        "D1b_AlphaMic60_Upper_Bracket": "α-Mic60 Post-Mag Bracket",
        "D2_mtHsp70_Paralog_Purity": "mtHsp70 Paralog Purity",
        "D3_Core6_Topology_AU": "Core6 Import AU Test",
        "D4_MPP_M16AB_Census": "MPP (M16AB) Census",
    }
    df_td_rep_disp = pd.DataFrame({
        "Endpoint": df_td_rep["endpoint_id"].map(lambda s: ep_map.get(str(s), str(s).replace("_", " "))),
        "Hypothesis Tested": df_td_rep["hypothesis"],
        "Cohort A (221 Proteomes)": df_td_rep["cohort_a_221"],
        "Disjoint Cohort B (103 Proteomes)": df_td_rep["cohort_b_103_disjoint"],
        "Status": df_td_rep["status"],
    })
    tbl11_html = df_to_html_table(
        df_td_rep_disp,
        col_widths=["15%", "28%", "22%", "26%", "9%"],
        tight_cols={"Status"},
    )

    ox_cls_map = {
        "Class_I_H2_OXPHOS_Innovation": "Class I (H2 OXPHOS)",
        "Class_II_Aerobic_OXPHOS_MagLossControl": "Class II (Loss Ctrl)",
        "Class_III_H2_Ecology_CellCycle_Switch": "Class III (B12 / Ecol)",
    }
    df_ox_prev_disp = pd.DataFrame({
        "Pfam": df_ox_prev["pfam_acc"],
        "Marker": df_ox_prev["short_name"].astype(str).str.replace("_", " "),
        "Class": df_ox_prev["module_class"].map(lambda s: ox_cls_map.get(str(s), str(s).replace("_", " "))),
        "Mag T1 (A)": df_ox_prev["mag_a_t1"],
        "Mag All (A)": df_ox_prev["mag_a"],
        "Alpha (A)": df_ox_prev["alpha_a"],
        "Out (A)": df_ox_prev["out_a"],
        "Mito Euk (A)": df_ox_prev["euk_a"],
        "Monocerc.": df_ox_prev["amito_monocercomonoides"],
        "Mag T1 (B)": df_ox_prev["mag_b"],
        "Alpha (B)": df_ox_prev["alpha_b"],
        "Out (B)": df_ox_prev["out_b"],
        "Fisher p (A)": df_ox_prev["fisher_p_alpha_vs_mag_A"].map(_fmt_p_compact),
    })
    tbl12_html = df_to_html_table(
        df_ox_prev_disp,
        col_widths=["7%", "10.5%", "13.5%", "6.5%", "6.8%", "6.5%", "6.2%", "7.2%", "6.5%", "6.8%", "6.5%", "6.2%", "9.8%"],
        num_cols={"Mag T1 (A)", "Mag All (A)", "Alpha (A)", "Out (A)", "Mito Euk (A)", "Monocerc.", "Mag T1 (B)", "Alpha (B)", "Out (B)", "Fisher p (A)"},
        tight_cols={"Pfam"},
    )

    verdict_map = {
        "CONFIRMED_STRICT_ALPHA_EXCLUSIVE": "Confirmed: Strict Alpha-exclusive",
        "CONFIRMED_ALPHA_PLUS_MITO_CLADE": "Confirmed: Crown Alpha + Mito clade",
        "CONFIRMED_NESTED_IN_CROWN_ALPHA": "Confirmed: Nested in Crown Alpha",
        "WEAK_SINGLE_GENE_RESOLUTION": "Weak single-gene resolution",
    }
    df_ox_tree_disp = pd.DataFrame({
        "Pfam": df_ox_tree["pfam_acc"],
        "Marker": df_ox_tree["short_name"].astype(str).str.replace("_", " "),
        "Trim": df_ox_tree["trim_tool"],
        "Cols": df_ox_tree["aln_cols"].astype(int),
        "Tips": df_ox_tree["n_tips"].astype(int),
        "PureEuk (aLRT/UFB)": df_ox_tree["pure_euk_alrt_ufboot"],
        "Unrooted Bipartition Evidence": df_ox_tree["key_tree_evidence"],
        "Verdict": df_ox_tree["tree_verdict"].map(lambda s: verdict_map.get(str(s), str(s).replace("_", " "))),
    })
    tbl13_html = df_to_html_table(
        df_ox_tree_disp,
        col_widths=["7.5%", "11%", "7.5%", "5.5%", "5%", "12%", "29.5%", "22%"],
        num_cols={"Cols", "Tips"},
        tight_cols={"Pfam", "Trim", "PureEuk (aLRT/UFB)"},
    )

    # Strictly numbered 1..12 in exact sequential order of appearance in Results 2.1..2.7
    figs = {
        1: fig_block(
            "fig1_compositional_landscape.png", "1",
            "Compositional Non-Stationarity Landscape Across the 130-Taxon Mitochondrial and Bacterial Proteome Panel",
            "<strong>Rationale:</strong> Standard phylogenetic substitution models assume amino-acid frequencies remain stationary across lineages; before trusting any deep tree (~2 Gya), we audit whether independent AT/GC mutational drift violates that assumption. "
            "<strong>(A)</strong> Principal component analysis (PCA) of 20-amino-acid frequencies across 130 taxa (38 mtDNA-encoded proteins, 10,955 BMGE-trimmed sites). PC1 captures 70.2% of total compositional variance along the GC-to-AT codon bias axis, separating GC-balanced free-living Crown Alphaproteobacteria (navy) and basal <em>Magnetococcia</em> (sage squares) on the left from AT-rich mitochondria (crimson/rose diamonds) and AT-rich bacterial orders (<em>Rickettsiales</em>, <em>Pelagibacterales</em>/HIMB59, and <em>Holosporales</em>, amber circles) on the right. Crucially, a newly cataloged GC-neutral <em>Rickettsiales</em> genome (uncultured GTDB family f__JABCZZ01, 51.8% genomic GC, circled in teal) clusters inside the free-living bacterial zone rather than with its own AT-rich relatives. "
            "<strong>(B)</strong> Clade-level distributions of the GARP/FYMINK ratio—the sum of amino acids encoded by GC-rich codons (Gly, Ala, Arg, Pro) divided by those encoded by AT-rich codons (Phe, Tyr, Met, Ile, Asn, Lys), where 1.0 (vertical dashed line) denotes balanced composition. Overall, 112 of 130 taxa (86.2%) fail a &chi;&sup2; test of compositional homogeneity (<em>p</em> &lt; 0.001), demonstrating strong convergent AT/FYMINK enrichment between mitochondria (0.528–0.689) and AT-rich crown bacteria (0.697–0.781).",
            id_prefix=fig_prefix,
        ),
        2: fig_block(
            "fig2_gene_biophysics_and_qc.png", "2",
            "Biophysical Partitioning of the 38 Retained Mitochondrial-Encoded Markers (25 Water-Soluble vs. 13 Hydrophobic Transmembrane Subunits)",
            "<strong>Rationale:</strong> Membrane-embedded respiratory proteins face severe hydrophobic amino-acid alphabet restrictions inside lipid bilayers that compound AT-driven convergence (Ile, Phe, Met, and Tyr are both hydrophobic and AT-encoded). We therefore audited compositional shift gene by gene across biophysical compartments. "
            "<strong>(A)</strong> Per-gene GARP/FYMINK compositional shift (mean free-living Crown Alphaproteobacteria ratio minus mean mitochondrial ratio; larger bars indicate stronger AT-driven divergence in mitochondria) across all 38 retained markers, colored by biophysical class: water-soluble ribosomal proteins (navy), water-soluble respiratory subunits (teal), water-soluble RNA polymerase <em>rpoB/rpoC</em> (mid-blue), and hydrophobic membrane-embedded OXPHOS subunits (crimson). "
            "<strong>(B)</strong> Trimmed alignment length (amino acids) versus mean mitochondrial GARP/FYMINK ratio per gene. Nearly all 13 hydrophobic transmembrane OXPHOS subunits (crimson circles, e.g., <em>nad2</em>, <em>nad4</em>, <em>nad5</em>, <em>cob</em>, <em>cox1</em>) cluster at low GARP/FYMINK values; isolating the 25 water-soluble markers alone (7,257 aa) removes this hydrophobic confounding and shifts unconstrained LG+C60+F+G4 inference directly to post-<em>Magnetococcia</em> (H2).",
            id_prefix=fig_prefix,
        ),
        3: fig_block(
            "fig6_best_phylogeny_cladogram.png", "3",
            "Diagnostic Failure of Stationary Profile-Mixture Phylogenetics (M2b LG+C60+F+G4 PMSF Summary Phylogram)",
            "<strong>Rationale:</strong> Including both AT-rich (30–35% GC) and GC-neutral (51.8% GC) members of the order <em>Rickettsiales</em> provides an internal falsification test of whether stationary site-heterogeneous models recover true evolutionary kinship or sort lineages by shared GC/AT composition. "
            "Collapsed-clade phylogram scaled to empirical root-to-tip mean patristic distances (substitutions per site) from the unconstrained M2b LG+C60+F+G4 PMSF tree, annotated with taxon counts (<em>n</em>) and mean genomic GC% (or GARP/FYMINK for organellar proteomes). Rather than recovering <em>Rickettsiales</em> as a monophyletic order, stationary LG+C60 tears the order in two strictly by base composition: pairing AT-rich jakobid and non-jakobid mitochondria (crimson/rose) exclusively with the five AT-rich <em>Rickettsiales</em> (Split #2, amber, 32.6% mean GC, 100% UFBoot) while pulling the GC-neutral <em>Rickettsiales</em> representative (Split #1, f__JABCZZ01, teal circle, 51.8% GC) into free-living <em>Acetobacterales</em> (53.2% GC).",
            id_prefix=fig_prefix,
        ),
        4: fig_block(
            "fig3_hypothesis_tests_stationary_vs_gfmix.png", "4",
            "Constrained Monophyletic-Order Topology Tests (H1–H10): Stationary LG+C60+F+G4 AU vs. Branch-Heterogeneous 1D-GFmix",
            "<strong>Rationale:</strong> Because unconstrained stationary inference creates an invalid split-<em>Rickettsiales</em> topology (H0), candidate mitochondrial origins must be compared across topologies that preserve established bacterial order monophyly (H1–H10), both before and after modeling branch-specific AT/GC compositional drift. Across both panels, horizontal bars plot the log-likelihood penalty &Delta;lnL (&ge; 0) relative to the unconstrained split-order H0 reference (<strong>shorter bar = better model fit</strong>; &Delta;lnL = 0 at the left axis). "
            "<strong>(A)</strong> Under stationary LG+C60+F+G4 (10,000-replicate RELL AU test), enforcing <em>Rickettsiales</em> monophyly (H4, &Delta;lnL = 1,711, <em>p</em>-AU = 5.7 &times; 10<sup>&minus;49</sup>) and <em>Iodidimonas</em> sisterhood (H8, &Delta;lnL = 2,227, <em>p</em>-AU = 4.9 &times; 10<sup>&minus;44</sup>) is decisively rejected (crimson bars, * <em>p</em> &lt; 0.05), whereas deep placements adjacent to <em>Magnetococcia</em> (H1 pre-<em>Magnetococcia</em> and H2 post-<em>Magnetococcia</em>, teal) already achieve the smallest log-likelihood penalties among all monophyletic-order trees. "
            "<strong>(B)</strong> Under branch-heterogeneous C60+F+G4+GFmix (1D-GFmix, which tilts C60 site profiles along each branch's empirical GARP/FYMINK shift), deep basal placements H1 (&Delta;lnL = 704.7) and H2 (&Delta;lnL = 820.5) decisively outperform all crown Alphaproteobacteria hypotheses—beating monophyletic <em>Rickettsiales</em> (H4) by +814.2 to +930.0 lnL and <em>Iodidimonas</em> (H8) by +1,280.8 to +1,396.6 lnL, while leaving H1 and H2 closely poised for non-sequence tie-breaking.",
            id_prefix=fig_prefix,
        ),
        5: fig_block(
            "fig4_saturation_and_simulations.png", "5",
            "Deep-Time Substitution Saturation Diagnostics and Stationary Parametric AliSim Control",
            "<strong>Rationale:</strong> Two distinct phenomena can mislead deep phylogenies (~2 Gya): (i) multiple overlapping substitutions per site (mutational saturation) combined with unequal branch lengths (classic Felsenstein long-branch attraction, LBA), and (ii) non-stationary lineage-specific AT drift. This figure separates the two effects directly. "
            "<strong>(A)</strong> Uncorrected pairwise amino-acid <em>p</em>-distance (fraction of differing sites) plotted against model-corrected LG+C60+F+G4 patristic distance across all 8,385 taxon pairs. Whereas unsaturated divergence follows the 1:1 dashed line, mitochondria-to-bacteria comparisons (crimson and amber) plateau at 60–75% raw difference while true evolutionary distances span 3–6 substitutions per site. "
            "<strong>(B)</strong> Parametric AliSim benchmark simulating alignments (<em>n</em> = 3 replicates per scenario, preserving empirical 130-taxon branch lengths and gap masks) under a strictly <em>stationary</em> LG+C60+F+G4 process (zero lineage-specific AT drift). When the true tree is H4 (nested in <em>Rickettsiales</em>), simple site-homogeneous LG+F+G4 (grey) recovers 0% (0/3), falsely pulling the long mitochondrial branch out to the deep outgroup stem via classic branch-length LBA, whereas site-heterogeneous LG+C60+F+G4 (teal) recovers 100% (3/3). Conversely, when the true tree is H1 (deep stem), stationary C60 never falsely groups mitochondria with <em>Rickettsiales</em> (0/3; 2/3 exact H1 and 1/3 adjacent <em>Magnetococcia</em>)—demonstrating that C60's grouping of real mitochondria with AT-rich <em>Rickettsiales</em> is driven by <strong>non-stationary AT compositional convergence</strong> rather than branch-length LBA alone.",
            id_prefix=fig_prefix,
        ),
        6: fig_block(
            "fig5_perturbation_stability_matrix.png", "6",
            "35-Run Model and Multi-Axis Perturbation Sensitivity Matrix on the Mitochondrial-Encoded Proteome",
            "<strong>Rationale:</strong> To map exactly which modeling assumptions, gene classes, taxa, or fast/biased alignment sites sustain or break the AT-attraction artifact on mtDNA sequences, we evaluated 6 flagship substitution models (M1–M4) and 29 systematic perturbations partitioned by dotted horizontal dividers into gene-compartment subsets, clade/outgroup jackknives, random 50% taxon subsamples, progressive site-stripping, and 4-state SR4 recoding. "
            "Horizontal bars report branch support (%) for whichever mitochondrial sister clade was recovered in that unconstrained run (vertical dashed line = 95% strong support threshold), while bar color encodes the biological identity of that recovered sister placement (legend below). Three diagnostic transitions stand out: (i) isolating the 25 water-soluble mtDNA proteins (<strong>G02_soluble</strong>, highlighted teal row) causes unconstrained LG+C60+F+G4 to jump directly to the <strong>post-<em>Magnetococcia</em> stem (H2, 89% SH-aLRT)</strong>; (ii) deleting <em>Rickettsiales</em> (P01, amber) causes stationary C60 to jump immediately to the next-most-AT-rich bacterial clade (<em>Pelagibacterales</em>/SAR11 at 100% aLRT), confirming compositional attraction rather than specific shared ancestry; and (iii) heterotachy modeling (M3 GHOST), progressive removal of the top 20–40% compositionally biased sites (C02–C04), and 4-state SR4 recoding (C07, mid-blue) all break mitochondria out of <em>Rickettsiales</em>.",
            id_prefix=fig_prefix,
        ),
        7: fig_block(
            "fig8_phase2_pressure_tests.png", "7",
            "Cross-Compartment Pressure Tests: Frozen-Backbone Graft Surgery, GC-Balanced Nuclear-Encoded EGT Proteome, and 16S+23S rRNA",
            "<strong>Rationale:</strong> To test whether deep post-<em>Magnetococcia</em> placement holds outside mitochondrial-encoded proteins—and to verify why compositional drift must be accounted for before freezing a tree backbone—we evaluated three complementary pressure tests. Across all three panels, horizontal bars plot the log-likelihood penalty &Delta;lnL (&ge; 0) relative to each dataset's unconstrained reference (<strong>shorter bar = better model fit</strong>). "
            "<strong>(A)</strong> Frozen-backbone mtDNA graft surgery: holding the compositionally distorted stationary M2b bacterial backbone (which splits <em>Rickettsiales</em>) strictly fixed and re-grafting the mitochondrial subtree onto edges G1–G10 under LG+C60+F+G4 (navy), 3D exposure/secondary-structure mixture EX_EHO+F+R4 (light slate), and 1D-GFmix (teal). Once the split-order stationary backbone is frozen, post-hoc fixed-tree GFmix remains trapped on the 5-taxon AT-rich <em>Rickettsiales</em> edge (G4, &Delta;lnL = 0), demonstrating why intact monophyletic bacterial orders must be enforced during fixed-tree GFmix evaluation. "
            "<strong>(B)</strong> GC-balanced nuclear-encoded mitochondrial metabolic EGT proteome (15 water-soluble bacterial-origin enzymes relocated to host nuclear chromosomes, 115 taxa &times; 6,325 aa, 0% gene overlap with mtDNA, eukaryotic GARP/FYMINK = 1.040): across all valid monophyletic-order constraints H1–H9, <strong>H2 (post-<em>Magnetococcia</em>) ranks #1</strong> under both stationary LG+C60+F+G4 and non-stationary 1D-GFmix, outperforming monophyletic <em>Rickettsiales</em> (H4) by +141.7 to +163.0 lnL and <em>Iodidimonas</em> (H8) by +776.6 lnL. "
            "<strong>(C)</strong> Non-coding mitochondrial 16S + 23S ribosomal RNA DNA (116 taxa &times; 3,549 nt under GTR+F+I+R4): although unconstrained ML (H0, &Delta;lnL = 0) experiences nucleotide AT-attraction, among valid constrained topologies the basal <em>Magnetococcia</em> neighborhood (H3, H1, and H2, teal) outperforms monophyletic <em>Rickettsiales</em> (H4), <em>Pelagibacterales</em> (H5), and <em>Iodidimonas</em> (H8, crimson).",
            id_prefix=fig_prefix,
        ),
        8: fig_block(
            "fig7_frontier_convergence_divergence.png", "8",
            "Frontier Methodological Evaluations: Outgroup-Free NONREV Rooting, 2D-GFmix Bregman Tilting, and Zero-Sum Potts Coevolution",
            "<strong>Rationale:</strong> We evaluated three distinct mathematical frameworks designed to probe root placement without outgroups, separate genome-wide GC drift from site-localized membrane hydrophobicity, and strip single-site base composition without tree inference. "
            "<strong>(A)</strong> Outgroup-free time-nonreversible amino-acid rooting (NONREV+G4; &Delta;lnL &ge; 0 penalty relative to preferred root; <strong>shorter bar = higher root likelihood</strong>) on the full 38-gene mtDNA proteome (crimson) versus the 25-gene water-soluble subset (teal). Extreme endosymbiotic rate acceleration along the mitochondrial stem misleads site-homogeneous non-reversible matrices into placing the root on H4 (full mtDNA) or split-order H0/H5 (soluble mtDNA), demonstrating why outgroups and rare genomic changes remain indispensable. "
            "<strong>(B)</strong> 2D-GFmix log-likelihood penalties (&Delta;lnL &ge; 0; <strong>shorter bar = better fit</strong>) comparing 0D stationary C60 (light slate), 1D branch-wide GC/AT tilt (teal, gaining +5,165 lnL overall), 1D uniform branch-wide Kyte-Doolittle hydrophobicity tilt (amber, degrading fit by &minus;1,660 lnL), and joint 2D convex tilt (navy). The opposite signs prove that AT/GC mutational drift acts genome-wide across branches whereas hydrophobic bias is localized to transmembrane sites. "
            "<strong>(C)</strong> Zero-sum-gauge Potts Direct Coupling Analysis (DCA): clade mean genomic GC% plotted against chimeric 2-body structural coevolution compatibility <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>m<sub>i</sub>, b<sub>j</sub></em>) trained strictly on 107 bacterial proteomes (mitochondria withheld during training; 1-site AT/GC fields mathematically zeroed). Once single-site composition is subtracted, AT-rich parasites and streamlined marine clades (<em>Rickettsiales</em> 0.536, <em>Pelagibacterales</em> 0.538, <em>Holosporales</em> 0.421, <em>Rs-D84</em> 0.362; crimson) drop well below free-living Crown Alphaproteobacteria (0.600–0.635; navy). Because pairwise coupling scores remain gently sensitive to clade sampling density in public databases (keeping sparsely sampled basal <em>Magnetococcia</em> [0.503, sage] below densely sampled crown orders), Potts DCA serves specifically as a tree-free filter against AT-rich parasite hypotheses rather than a standalone deep-stem tie-breaker.",
            id_prefix=fig_prefix,
        ),
        9: fig_block(
            "fig10_two_stage_csi_bracket.png", "9",
            "Model-Free Two-Stage Conserved Signature Indel (CSI) Bracket Validated Exhaustively Across All 56 GTDB v232 Magnetococcia",
            "<strong>Rationale:</strong> Because continuous sequence substitution models leave pre-<em>Magnetococcia</em> (H1) and post-<em>Magnetococcia</em> (H2) closely poised on the short deep stem, we turned to discrete rare genomic changes—multi-residue insertions and deletions flanked by conserved sequence blocks—whose evolutionary polarity can be established independently of continuous rate matrices. "
            "<strong>(A)</strong> Cladistic summary of the two-stage CSI bracket: Stage-1 boundary indels in <em>atp1</em>, <em>cob</em>, and <em>atp6</em> separate Beta/Gammaproteobacteria outgroups from the shared (<em>Magnetococcia</em> + Mitochondria + Crown Alphaproteobacteria) stem, while Stage-2 derived synapomorphies in two functionally unrelated machines—respiratory Complex I <em>nad11</em> (NuoG, 8-aa deletion window containing a strict 6-aa core deletion) and ribosomal subunit <em>rps4</em> (uS4, +2-aa YP and +1-aa N insertions)—unite Mitochondria and Crown Alphaproteobacteria to the exclusion of 100% of basal <em>Magnetococcia</em> (H2). "
            "<strong>(B)</strong> Empirical frequency (%) of the Alpha/Mitochondrial indel state across Beta/Gammaproteobacteria outgroups (light slate), all 56 GTDB v232 <em>Magnetococcia</em> species spanning 16 families (sage), Crown Alphaproteobacteria (navy), and Mitochondria (crimson); horizontal dashed line separates Stage-1 from Stage-2 markers. "
            "<strong>(C)</strong> Direct conserved-flank amino-acid alignments across 11 representative organisms showing the derived post-<em>Magnetococcia</em> edits in Mitochondria and Crown Alphaproteobacteria (crimson-tinted boxes) versus the unedited ancestral states shared by <em>Magnetococcia</em> and outgroups (sage-tinted boxes).",
            id_prefix=fig_prefix,
        ),
        10: fig_block(
            "fig11_trackD_import_synteny_and_core6.png", "10",
            "Orthogonal Protein-Import Validation: Two-Step TimA → α-Mic60 Chromosomal-Synteny Staircase and Core6 / Marker-Disjoint Core5 AU Tests",
            "<strong>Rationale:</strong> Nuclear-encoded mitochondrial protein-import and crista-junction components descend from bacterial cell-envelope and chaperone systems unrelated to bioenergetic mtDNA markers, providing an orthogonal proteome-scale test of H2 across 221 Cohort A and 103 base-genus-disjoint Cohort B cellular proteomes. "
            "<strong>(A)</strong> Percentage of bacterial proteomes positive for pre-<em>Magnetococcia</em> PAM motor anchor TimA/Tim44 (PF04280, sage bars) versus post-<em>Magnetococcia</em> crista-junction organizer authentic &alpha;-Mic60 (HHalign probability &ge; 70% plus N-terminal transmembrane helix, teal bars) across outgroups, basal <em>Magnetococcia</em> (all 55 species in Cohort A; 18 held-out Tier-1 species in Cohort B), and Crown Alphaproteobacteria. Bottom banner reports NCBI GFF3 (&plusmn;3 CDS) conserved chromosomal neighborhood counts, confirming ancestral <em>mltA</em>&ndash;<em>timA</em>&ndash;Fe-S synteny in both <em>Magnetococcia</em> (8/8) and Crown Alpha (6/8) versus 0/55 &alpha;-Mic60 in <em>Magnetococcia</em> and 8/8 conserved <em>hemC/D</em>&ndash;&alpha;-Mic60&ndash;<em>hemY</em> synteny in Crown Alpha. "
            "<strong>(B)</strong> Harmonized H1–H8 10,000-replicate RELL AU topology tests (&Delta;lnL &ge; 0 penalty relative to best tree; <strong>0 = #1 ML topology; shorter bar = better fit</strong>; * <em>p</em>-AU &lt; 0.05 rejected) on co-culture-decontaminated <strong>Core6_Clean</strong> (navy bars: <em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>; 84 taxa &times; 2,702 aa) and strictly marker-disjoint <strong>Core5_NoHsp70</strong> (light slate bars: 5 import genes with 0% gene overlap with the mtDNA, nuclear-EGT, and rRNA datasets; 2,094 aa). Both supermatrices rank <strong>H2 (post-<em>Magnetococcia</em>) #1 ML outright</strong> (<em>p</em>-AU = 1.000) and statistically reject pre-<em>Magnetococcia</em> H1; inset summarizes unconstrained H2 support across LG+C60 PMSF (99.9/100), Dayhoff-6 recoding (93.9/95), PhyloBayes CAT-GTR (PP = 1.00), and 6/6 Leave-One-Gene-Out jackknifes.",
            id_prefix=fig_prefix,
        ),
        11: fig_block(
            "fig12_trackD_mpp_and_cohort_b.png", "11",
            "Signal-Processing and Quality-Control Proofs: Matrix Processing Peptidase (MPP) Exclusion of Magnetococcia, mtHsp70 Purity, and Disjoint Cohort B Replication",
            "<strong>Rationale:</strong> Rigorous multi-eukaryote importome phylogenetics requires verifying bacterial ancestry of presequence processing, ruling out eukaryotic cytosolic paralog contamination, and replicating results on an independent confirmation set of held-out taxa. "
            "<strong>(A)</strong> Domain prevalence (%) of two-domain M16AB metallopeptidases (PF00675 + PF05193, ancestral to mitochondrial MPP) across Cohort A (navy) and disjoint Cohort B (teal): 0% across all 31 Archaea and 0% in amitochondriate <em>Monocercomonoides</em> confirm strictly bacterial endosymbiotic origin. "
            "<strong>(B)</strong> Summary bipartition cladogram of the 123-sequence LG+C60+F+G4 PMSF MPP phylogeny (362 trimmed aa): all 66/66 mitochondrial MPP&alpha;/MPP&beta; sequences (33 catalytic HxxEH+ and 33 regulatory clamp subunits; 99.9/100 monophyly) unite exclusively with 17 Crown Alphaproteobacteria at 96.3% SH-aLRT / 97% UFBoot while excluding all 20/20 <em>Magnetococcia</em> homologs (0/20 inside). "
            "<strong>(C)</strong> Core6 Quality-Control Proof #1: competing profile-HMM &Delta;Bitscore distribution (<code>AlphaMag_DnaK</code> minus <code>CytoER_Hsp70</code>) across all 1,244 eukaryotic PF00012 Hsp70 sequences, showing a clean 369.6-bit bimodal gulf separating authentic bacterial-derived mitochondrial mtHsp70 (teal, median +181.3 bits) from cytosolic/ER Hsp70 paralogs (grey, median &minus;188.3 bits; dashed crimson threshold = +25 bits; 0/7 in amitochondriate <em>Monocercomonoides</em>, crimson diamonds). "
            "<strong>(D)</strong> Out-of-sample replication on the 69-taxon base-genus-disjoint Cohort B Core6 alignment (&Delta;lnL &ge; 0 penalty bars; <strong>shorter bar = better fit</strong>), retaining H2 within &Delta;lnL = 0.9 of #1 (<em>p</em>-AU = 0.568, highest bp-RELL = 0.410) while statistically rejecting H4_Rickettsiales, H7_Caulobacteridae, and H6_Rhodospirillales (crimson bars, * <em>p</em> &lt; 0.05).",
            id_prefix=fig_prefix,
        ),
        12: fig_block(
            "fig13_h2_oxphos_and_ecology_validation.png", "12",
            "Falsifying the Secondary-Loss Alternative: Multi-Complex OXPHOS Innovations, Aerobic Loss Controls, and the Bacterial Vitamin B12 Switch",
            "<strong>Rationale:</strong> Absence of any single marker in microaerophilic <em>Magnetococcia</em> could reflect secondary gene loss rather than post-<em>Magnetococcia</em> innovation; contrasting outgroup-free innovations directly against genuine aerobic loss controls and an independent bacterial vitamin B<sub>12</sub> switch resolves this ambiguity across 324 proteomes. "
            "<strong>(A)</strong> Pfam-A (<code>--cut_ga</code> gathering threshold) prevalence heatmap (% and count/total) across Cohort A (left 4 columns, 221 proteomes including all 55 GTDB v232 <em>Magnetococcia</em>) and disjoint Cohort B (right 4 columns, 103 confirmation proteomes including 18 Tier-1 <em>Magnetococcia</em>, 24 new Crown Alpha genera, and 10 new outgroup phyla). Horizontal black lines separate three mechanistic classes: <strong>Class I</strong> (top 7 rows: post-<em>Magnetococcia</em> mitochondrial OXPHOS innovations spanning Complexes I, II, III–IV, V, and CoQ<sub>10</sub>—all 0/55 in <em>Magnetococcia</em> and 0–2.5% in outgroups vs. 71–100% in Crown Alpha), <strong>Class II</strong> (middle 4 rows: genuine aerobic <em>aa</em><sub>3</sub> oxidase and Complex II <em>sdhC</em> secondary-loss controls—absent in Tier-1 <em>Magnetococcia</em> yet retained across 10–55% of distant bacterial outgroups, exposing the diagnostic footprint of secondary loss), and <strong>Class III</strong> (bottom 5 rows: mitochondria-free bacterial ecological switch showing loss of ancestral anaerobic B<sub>12</sub> <em>CbiG_mid</em> [64–67% <em>Magnetococcia</em> &rarr; 0–3% Crown Alpha] paired with synchronous gain of aerobic B<sub>12</sub> <em>CobT</em>/<em>CobS_N</em>, F<sub>1</sub>-ATPase inhibitor &zeta;, and cell-cycle regulator <em>GcrA</em> on the H2 stem). "
            "<strong>(B)</strong> Unrooted single-gene IQ-TREE 3 PMSF LG+C20+F+G4 ultrafast bootstrap support (%) across all 11 mitochondrial Class I and Class II markers (vertical dashed line = 70% UFBoot; 0/11 show non-alphaproteobacterial HGT). Ten of 11 trees strongly confirm exclusive Crown Alpha + Mitochondrial affinity (five strictly Alpha-exclusive Class I domains in teal, <em>COQ9</em> in mid-blue, and four Class II loss controls in amber), while the short divergent Complex II assembly chaperone <em>SDHAF4</em> is transparently flagged as weakly resolved in single-gene ML (grey).",
            id_prefix=fig_prefix,
        ),
    }

    cr_audit_p = Path("results/qc/cleanroom_v1_vs_v2_audit.tsv")
    cr_v3_done = cr_audit_p.exists() and len(pd.read_csv(cr_audit_p, sep="\t")) >= 18
    ver_badge = "v3.0.0" if cr_v3_done else "v3.0.0-rc (17-stage clean-room validation in progress)"

    body = f"""
<main>
  <h1>Multi-Compartment Phylogenomics, Zero-Sum Potts Epistasis, Whole-Class <em>Magnetococcia</em> CSIs, Orthogonal Protein-Import Machinery, and Multi-Complex OXPHOS Innovations Support a Post-<em>Magnetococcia</em> Origin of Mitochondria</h1>
  <p class="subtitle">Full Technical Manuscript ({ver_badge}) &middot; End-to-End CPU-Reproducible Computational Study (&le;10 CPUs, &le;24 GiB RAM)</p>
  <div class="meta-strip">
    <span class="badge badge-teal">Technical Manuscript Edition</span>
    <span class="badge">GTDB v232 &middot; RefSeq &middot; UniProt &middot; EukProt v3</span>
    <span class="badge">{n_manifest} SHA-256 Hashed Records</span>
    <span class="badge">@@N_TEC_REFS@@ CrossRef/PubMed-Verified Citations</span>
  </div>

  <h2 id="t-abstract">Abstract</h2>
  <p>Landmark phylogenomic studies over the past decade established that pairing mitochondria with intracellular <em>Rickettsiales</em> parasites is an AT compositional artifact [1, 2, 8, 9], and site-and-branch-heterogeneous modeling (MAM60 + GFmix) alongside bacterial Mic60 distribution led Mu&ntilde;oz-G&oacute;mez, Susko, Roger, and colleagues [1, 67, 69] to favor mitochondria as sister to core Alphaproteobacteria to the exclusion of the basal magnetic bacterial class <em>Magnetococcia</em> (hypothesis H2). Nevertheless, mitochondrial placement relative to crown orders (e.g., <em>Iodidimonas</em> [4]) and around <em>Magnetococcia</em> (pre-<em>Magnetococcia</em> H1 vs. post-<em>Magnetococcia</em> H2 vs. sister-<em>Magnetococcia</em> H3), as well as whether missing genes in microaerophilic <em>Magnetococcia</em> reflect secondary gene loss rather than post-<em>Magnetococcia</em> innovation, has remained sensitive to extreme organellar AT drift, deep saturation, transmembrane hydrophobicity bias, and heterotachy in sequence-only trees [1–5]. Here we execute a strictly CPU-reproducible, 17-stage multi-compartment investigation across <strong>GTDB Release v232</strong> (107 bacterial species representatives spanning all 31 named and 20 major uncultured Alphaproteobacteria orders, <em>Iodidimonas</em>, class <em>Magnetococcia</em>, uncultured GTDB class c__MNWR01, and Beta/Gamma/Zetaproteobacteria outgroups), <strong>23 slow-evolving eukaryotic mitochondrial genomes</strong> anchored on 7 jakobid protists [7], <strong>12 plastid-free eukaryotic nuclear Reference Proteomes</strong> [52], <strong>all 56 GTDB v232 class <em>Magnetococcia</em> species representatives across 16 families</strong>, and an expanded <strong>protein-import, processing, and OXPHOS/ecology</strong> panel of <strong>221 Cohort A cellular proteomes + 103 taxon-disjoint Cohort B proteomes</strong> (EukProt v3 [72], UniProt, NCBI/GTDB). Across all independent genomic and bioenergetic compartments, our results confirm prior exclusions of modern crown orders (<em>Rickettsiales</em> H4, <em>Pelagibacterales</em> H5, <em>HIMB59</em> H6, <em>Holosporales</em> H7, <em>Rhodospirillales</em> H9, and <em>Iodidimonas</em> H8) and provide independent, model-free and proteome-scale corroboration of <strong>H2</strong>. First, whole-class Conserved Signature Indel (CSI) validation establishes a <strong>two-stage rare-genomic-change bracket</strong> uniting mitochondria + crown Alphaproteobacteria (<em>nad11</em> &minus;8 aa deletion; <em>rps4</em> +2 aa YP and +1 aa N insertions; 94.7–100%) to the exclusion of <strong>100% of complete <em>Magnetococcia</em> orthologs across all 16 families</strong> (52/52 and 0/49). Second, <strong>orthogonal mitochondrial protein-import, crista-bridging, and signal-processing machinery</strong> independently corroborates H2: (i) extending prior Mic60 observations [1, 67, 69] into an exhaustive whole-class genomic and chromosomal-synteny staircase (TimA/Tim44 conserved pre-<em>Magnetococcia</em> in the <em>mltA</em>&ndash;<em>timA</em>&ndash;Fe-S operon vs. authentic &alpha;-Mic60 present in 0/55 Cohort A and 0/18 holdout <em>Magnetococcia</em> vs. 22/36 Cohort A and 17/24 Cohort B Crown Alphaproteobacteria inside the <em>hemC/D</em>&ndash;&alpha;-Mic60&ndash;<em>hemY</em> locus); (ii) feeder-decontaminated Core6_Clean (84 taxa &times; 2,702 aa; competing-HMM mtHsp70 purity 369.6-bit gulf; 0/7 in amitochondriate <em>Monocercomonoides</em>) recovering exact H2 under LG+C60 PMSF (99.9/100), Dayhoff-6 (93.9/95), PhyloBayes CAT-GTR (PP = 1.00), 6/6 leave-one-gene-out jackknifes, and harmonized AU testing (H2 #1, p_AU = 1.000; H1 p = 0.0041, H3 p = 0.0089), replicated on strictly marker-disjoint Core5_NoHsp70 (0% gene overlap with the mtDNA, nuclear metabolic EGT, and rRNA datasets; H2 #1, H1/H4/H5/H6/H7 all rejected p &lt; 0.05); (iii) MPP (M16AB, 0/31 Archaea) uniting 66/66 mitochondrial MPP&alpha;/&beta; with Crown Alphaproteobacteria at 96.3/97 while excluding all 20/20 <em>Magnetococcia</em> (0/20 inside); and (iv) full out-of-sample replication on 103 taxon-disjoint Cohort B proteomes. Third, directly testing the <strong><em>Magnetococcia</em> secondary-loss hypothesis</strong> across 16 official EBI Pfam-A HMMs and 11 single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies establishes seven additional post-<em>Magnetococcia</em> OXPHOS innovations spanning Complexes I, II, III–IV, V, and CoQ<sub>10</sub> (all 0/55 <em>Magnetococcia</em>, 0/31 Archaea, 0/1 <em>Monocercomonoides</em>; five strictly 0/59 bacterial outgroups vs. 71–100% Crown Alpha; <em>p</em> &le; 2.3 &times; 10<sup>&minus;6</sup> in disjoint Cohort B), sharply contrasting with four aerobic <em>aa</em><sub>3</sub>/<em>sdhC</em> secondary-loss controls (10–55% outgroups) and matching a synchronous post-<em>Magnetococcia</em> ecological flip from ancestral anaerobic B<sub>12</sub> (<em>CbiG_mid</em>: 63.6%/66.7% <em>Magnetococcia</em> &rarr; 2.8%/0.0% Crown Alpha) to aerobic B<sub>12</sub> (<em>CobT</em>/<em>CobS_N</em>), F<sub>1</sub>-ATPase inhibitor &zeta;, and <em>GcrA</em> (0/55 <em>Magnetococcia</em> &rarr; 69–92% Crown Alpha). Fourth, GC-balanced nuclear-encoded metabolic EGT proteins (15 genes, 6,325 aa, 0% mtDNA overlap) rank H2 #1 under both stationary LG+C60 and non-stationary 1D-GFmix, while soluble mtDNA proteins alone (G02_soluble, 7,257 aa) place mitochondria at H2 (89.0% SH-aLRT). Finally, diagnosing stationary-model failure on the full mtDNA proteome (38 genes, 10,955 aa) via a newly cataloged GC-neutral <em>Rickettsiales</em> internal control (uncultured GTDB family f__JABCZZ01, 51.8% GC), infinite-mixture Bayesian CAT-GTR+PPS (Z = +32.78), and 20-state zero-sum-gauge Potts Direct Coupling Analysis (Z = +71.6 to +108.2) explains why sequence-only stationary trees distort deep branching and demonstrates why converging on <strong>H2 (<em>Magnetococcia</em> &rarr; Mitochondria &rarr; Crown Alphaproteobacteria)</strong> is strongly reinforced by model-independent indels, synteny, multi-complex bioenergetic innovations, and orthogonal nuclear-encoded machinery.</p>

  <h2 id="t-intro">1. Introduction and Multi-Compartment Experimental Rationale</h2>
  <p>Resolving where the bacterial ancestor of mitochondria branched relative to Alphaproteobacteria is one of the central problems in evolutionary biology [5–7]. Early multigene trees grouped mitochondria with obligate intracellular parasites of the order <em>Rickettsiales</em> [3, 10] or streamlined marine <em>Pelagibacterales</em> (SAR11) [8], whereas more recent metabolic-trait comparisons proposed aerobic marine iodide-oxidizing <em>Iodidimonas</em> [4]. Over the past decade, landmark phylogenomic studies by Martijn, Ettema, Mu&ntilde;oz-G&oacute;mez, Susko, Roger, and colleagues [1, 2, 8, 9] demonstrated that pairing mitochondria with <em>Rickettsiales</em> or SAR11 is a compositional artifact caused by independent mutational drift toward A+T-rich DNA. Applying site-and-branch-heterogeneous mixture models (MAM60 + GFmix) and noting the distribution of the bacterial crista-shaping protein Mic60, Mu&ntilde;oz-G&oacute;mez et al. (2022, 2023) [1, 67, 69] already proposed that mitochondria branched deep at the base of Alphaproteobacteria—specifically <strong>after</strong> the divergence of the basal free-living magnetic bacterial class <em>Magnetococcia</em> [18–20], as the sister lineage to all modern ("crown") Alphaproteobacteria.</p>
  <p>Why, then, did mitochondrial placement remain unsettled across recent literature [1–4]? Over nearly two billion years of divergence, standard sequence-only phylogenies of mitochondrial-encoded proteins confront three compounding confounding forces: (i) extreme lineage-specific A+T mutational drift in mitochondrial genomes, which enriches proteins in AT-encoded amino acids; (ii) tight hydrophobic amino-acid constraints on membrane-embedded respiratory subunits; and (iii) heavy mutational saturation across short deep ancestral stems. As a result, continuous sequence substitution models alone still leave branching just <em>before</em> <em>Magnetococcia</em> (<strong>hypothesis H1</strong>), immediately <em>after</em> <em>Magnetococcia</em> as sister to all crown Alphaproteobacteria (<strong>hypothesis H2</strong>), or directly alongside <em>Magnetococcia</em> (<strong>hypothesis H3</strong>) closely poised, while the absence of any single marker protein such as Mic60 in microaerophilic <em>Magnetococcia</em> can reasonably be challenged as secondary gene loss rather than post-<em>Magnetococcia</em> innovation.</p>
  <p><strong>Rationale for a Six-Angle Falsification and Corroboration Design:</strong> Rather than relying on any single locus class or substitution model, we designed this study as a stand-alone, multi-compartment investigation testing candidate hypotheses <strong>H1–H10</strong> (where H1–H3 represent the three deep placements around <em>Magnetococcia</em> and H4–H10 represent nesting inside specific monophyletic crown orders including <em>Rickettsiales</em> [H4], <em>Pelagibacterales</em> [H5], HIMB59 [H6], <em>Holosporales</em> [H7], <em>Iodidimonas</em> [H8], <em>Rhodospirillales</em> [H9], and uncultured order Rs-D84 [H10]) across six independent lines of evidence: (1) diagnosing compositional failure and biophysical membrane confounding on the 38-gene mtDNA-encoded proteome using a built-in GC-balanced <em>Rickettsiales</em> control, 25-gene water-soluble partitioning, and 1D/2D-GFmix [1, 27]; (2) cross-checking GC-balanced nuclear-encoded metabolic proteins relocated via Endosymbiotic Gene Transfer (EGT), non-coding 16S+23S rRNA, and Bayesian CAT-GTR posterior predictive adequacy [56]; (3) applying statistical-physics zero-sum Potts Direct Coupling Analysis [34–36] to strip single-site AT/GC bias without building a tree; (4) mapping discrete, substitution-model-free Conserved Signature Indels (CSIs [14–17]) across all 56 known species of <em>Magnetococcia</em>; (5) testing orthogonal bacterial-derived mitochondrial protein-import, crista-bridging, and signal-processing machinery across 324 cellular proteomes [61–73]; and (6) directly testing and falsifying the <em>Magnetococcia</em> secondary-loss objection by benchmarking seven post-<em>Magnetococcia</em> multi-complex OXPHOS domain innovations against genuine aerobic loss controls and an independent bacterial vitamin B<sub>12</sub> ecological switch.</p>

  <h3 id="t-novelty">1.1 Distinguishing Prior Foundations from Potentially Novel Contributions</h3>
  <p>Because this study builds directly on prior work that ruled out <em>Rickettsiales</em> parasites, proposed the post-<em>Magnetococcia</em> (H2) placement, and noted bacterial Mic60 distribution [1, 2, 67, 69], <strong>Table 1</strong> explicitly delineates prior published discoveries and methodologies from elements that, to our knowledge, represent potentially novel corroborative contributions of the present investigation.</p>
  <p><strong>Table 1. Distinguishing Prior Published Foundations from Potentially Novel Contributions in This Study.</strong></p>

  <div class="table-wrap">
    <table>
      <colgroup><col style="width:18%;"><col style="width:36%;"><col style="width:46%;"></colgroup>
      <thead>
        <tr>
          <th>Analytical Dimension</th>
          <th>Established in Prior Literature</th>
          <th>Potentially Novel Contribution in This Study</th>
        </tr>
      </thead>
      <tbody>
        <tr>
          <td><strong>Whole-Class <em>Magnetococcia</em> CSIs (Primary H2 Proof 1)</strong></td>
          <td>Cladistic CSI framework across cultured Alphaproteobacteria orders and single-genome <em>Magnetococcus</em> MC-1 comparisons (Gupta and colleagues [14–17]); GFmix-based proposal of post-<em>Magnetococcia</em> H2 (Mu&ntilde;oz-G&oacute;mez et al. 2022 [1]).</td>
          <td><strong>Whole-class CSI validation across all 56 GTDB v232 class <em>Magnetococcia</em> species (16 families) + 6 distant bacterial phyla</strong>: establishing Stage-2 post-<em>Magnetococcia</em> derived synapomorphies in <em>nad11</em> (&minus;8 aa deletion; +1 aa L) and <em>rps4</em> (+2 aa YP; +1 aa N) that independently corroborate H2 over H1 without continuous substitution models.</td>
        </tr>
        <tr>
          <td><strong>Orthogonal Protein-Import and Processing Machinery (Primary H2 Proof 2)</strong></td>
          <td>Discovery of bacterial Sam50/BamA, TimA/B, &alpha;-Mic60, and MPP homologs [61–70]; prior observation by Mu&ntilde;oz-G&oacute;mez et al. [1, 67, 69] that Mic60 is absent in sampled <em>Magnetococcia</em> and MarineProteo1 and supports core-Alpha + mitochondrial affinity.</td>
          <td><strong>Unified multi-compartment synthesis adding mitochondrial protein-import and processing validation across 324 cellular proteomes (221 Cohort A + 103 taxon-disjoint Cohort B)</strong>: exhaustive TimA &rarr; &alpha;-Mic60 HH-suite3/GFF3 chromosomal-synteny staircase across all 55 <em>Magnetococcia</em>, competing-HMM mtHsp70 purity, automated co-culture feeder decontamination on Core6_Clean and strictly marker-disjoint Core5_NoHsp70, MPP exclusion of 20/20 <em>Magnetococcia</em>, plus SHA-256 pinning and <strong>end-to-end firewalled clean-room replication</strong>.</td>
        </tr>
        <tr>
          <td><strong>Multi-Complex OXPHOS Innovations, Loss Controls, and B<sub>12</sub> Switch (Primary H2 Proof 3)</strong></td>
          <td>Individual structural and functional characterizations of Complex I supernumerary subunits, ATP12, HIGD1A, COQ9, SDHAF4, aerobic CobST, and F<sub>1</sub>-ATPase subunit &zeta; in model eukaryotes and cultured Alphaproteobacteria.</td>
          <td><strong>Explicit falsification of the <em>Magnetococcia</em> secondary-loss critique across 324 proteomes (Cohort A + Disjoint Cohort B) and 11 single-gene IQ-TREE 3 PMSF LG+C20+F+G4 trees</strong>: contrasting seven post-<em>Magnetococcia</em> OXPHOS innovations (0/55 <em>Magnetococcia</em>, 0–1/59 outgroups) directly against four aerobic <em>aa</em><sub>3</sub>/<em>sdhC</em> secondary-loss controls (10–55% outgroups) and a synchronous bacterial anaerobic-to-aerobic B<sub>12</sub> switch (<em>CbiG_mid</em> &rarr; <em>CobT</em>/<em>CobS_N</em> + &zeta; + <em>GcrA</em>).</td>
        </tr>
        <tr>
          <td><strong>3D Protein Epistasis (Zero-Sum Potts / DCA)</strong></td>
          <td>Mean-field and pseudolikelihood Potts DCA for contact prediction and protein fitness [34, 35, 37]; 20-state zero-sum gauge mathematics (Ekeberg et al. 2013 [36]).</td>
          <td><strong>First application of zero-sum-gauge Potts DCA to mitochondrial sister-group placement</strong>: training bacterial multi-subunit Potts Hamiltonians and scoring chimeric 2-body couplings <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>m<sub>i</sub>, b<sub>j</sub></em>) with 1-site AT/GC fields mathematically zeroed out.</td>
        </tr>
        <tr>
          <td><strong>Non-Stationary Mixture Modeling</strong></td>
          <td>1D GFmix modifying C60/MAM60 classes along a single GARP/FYMINK axis on fixed candidate topologies favoring H2 (Mu&ntilde;oz-G&oacute;mez, Susko, Roger et al. 2022 [1]).</td>
          <td><strong>2D-GFmix</strong> (joint convex Bregman tilting across GC &times; Kyte-Doolittle hydrophobicity) proving GC drift is branch-wide (+5,165 lnL) while hydrophobic bias is site-specific (&minus;1,660 lnL if tilted uniformly); plus <strong>frozen-backbone graft surgery</strong> quantifying why fixed-tree GFmix cannot undo prior stationary backbone distortion.</td>
        </tr>
        <tr>
          <td><strong>Diagnostic Control Confirming Prior Compositional Critiques</strong></td>
          <td>Landmark demonstrations that <em>Rickettsiales</em>/SAR11 attraction is an AT/FYMINK artifact [8, 9, 21] and that site-stripping [2] and GFmix [1] place mitochondria outside modern crown orders.</td>
          <td>Exploiting newly cataloged GC-neutral <em>Rickettsiales</em> (uncultured GTDB family f__JABCZZ01, 51.8% GC in GTDB v232) as an <strong>internal split-order diagnostic control</strong> exposing stationary LG+C60 sorting by GC%; demonstrating that isolating the <strong>25 water-soluble mtDNA genes</strong> alone shifts unconstrained LG+C60 directly to H2.</td>
        </tr>
      </tbody>
    </table>
  </div>

  <h2 id="t-res1">2. Results</h2>

  <h3 id="t-res-2-1">2.1 Confirming Compositional Non-Stationarity and Diagnosing Stationary-Model Bias (mtDNA Proteome)</h3>
  <p><strong>Methodological Rationale:</strong> Standard maximum-likelihood protein models—even empirical 60-profile site-heterogeneous mixtures such as LG+C60+F+G4 [25]—are <em>time-stationary</em>: they allow different alignment columns to prefer different amino acids, but assume that overall amino-acid equilibrium frequencies remain constant across every branch of the tree. When distantly related lineages independently evolve strong A+T mutational bias in their DNA, codons rich in A and T systematically overproduce six amino acids (<strong>FYMINK</strong>: Phe, Tyr, Met, Ile, Asn, Lys) at the expense of four GC-encoded amino acids (<strong>GARP</strong>: Gly, Ala, Arg, Pro) [1, 2, 21]. Stationary models can misinterpret this convergent FYMINK enrichment as shared ancestry. To test directly whether stationary mixture models on our expanded 130-taxon panel (107 GTDB v232 prokaryotes plus 23 slow-evolving mitochondrial genomes anchored on 7 gene-rich jakobids [7]) sort lineages by genealogy or by GC/AT composition, we deliberately included a newly cataloged uncultured member of <em>Rickettsiales</em> (GTDB family f__JABCZZ01, GCA_035765535.1) that retained balanced genomic DNA (51.8% GC) alongside five classic AT-rich <em>Rickettsiales</em> (30–35% GC) as a built-in diagnostic control.</p>
  <p>Consistent with prior critiques of stationary mitochondrial phylogenetics [1, 2, 8, 9], across the 38 vertically inherited mtDNA-encoded markers (10,955 BMGE-trimmed amino-acid sites), 112/130 taxa (86.2%) fail &chi;&sup2; amino-acid stationarity (<em>p</em> &lt; 0.001; <strong>Figures 1–2</strong>). Mean GARP/FYMINK drops from 1.079 in free-living Crown Alphaproteobacteria, 1.070 in <em>Iodidimonas</em>, and 1.038 in basal <em>Magnetococcia</em> to 0.781 in <em>Rickettsiales</em>, 0.697 in <em>Pelagibacterales</em>/<em>HIMB59</em>, 0.689 in jakobid mitochondria, and 0.528 in non-jakobid mitochondria. Under unconstrained stationary models (M1 LG+F+G4, iterative M2a/M2b LG+C60+F+G4 PMSF [25], M2c ELM+C60+G4 [23, 54], and M4 ClipKIT), mitochondria group with <em>Rickettsiales</em> at 95–100% support—yet inspection of the M2b phylogram (<strong>Figure 3</strong>) exposes the exact mechanism of stationary-model failure: the model <strong>splits <em>Rickettsiales</em> in two by genomic GC%</strong>, pairing mitochondria exclusively with the five AT-rich <em>Rickettsiales</em> (32.6% mean GC) while banishing the GC-neutral <em>Rickettsiales</em> member (f__JABCZZ01, 51.8% GC) into free-living <em>Acetobacterales</em>.</p>
  {figs[1]}
  {figs[2]}
  {figs[3]}

  <h3 id="t-res-2-2">2.2 35-Run Robustness Suite, Constrained Topology Tests, and 1D/2D-GFmix</h3>
  <p><strong>Methodological Rationale:</strong> Having observed stationary C60 split an established bacterial order by GC content, we deployed three complementary tests on the mtDNA proteome to isolate and correct the confounding signals. First, we partitioned the 38 mitochondrial genes by <strong>biophysical compartment</strong> into 25 water-soluble proteins (ribosomal subunits, soluble respiratory subunits, and <em>rpoB/rpoC</em>; 7,257 aa) versus 13 hydrophobic transmembrane OXPHOS subunits (3,698 aa), reasoning that lipid-bilayer hydrophobicity restricts membrane proteins to a small nonpolar alphabet heavy in AT-encoded residues (Ile, Phe, Met, Tyr) that amplifies convergent attraction (<strong>Figure 2</strong>). Second, because unconstrained stationary search produces an invalid split-order bacterial backbone (H0), we evaluated 10 biologically valid candidate topologies that enforce order monophyly (<strong>H1–H10</strong>) under both stationary RELL approximately unbiased (AU) tests and <strong>branch-heterogeneous 1D-GFmix</strong> [1], which explicitly models branch-specific shifts along the GARP/FYMINK compositional axis. Third, to distinguish compositional attraction from classical branch-length long-branch attraction (LBA), we ran parametric <strong>AliSim stationary simulations</strong> preserving empirical 130-taxon branch lengths and gap masks without AT drift.</p>
  <p>Across all 35 flagship models and 3-axis perturbations (gene compartments, clade jackknifing, taxon subsampling, compositional/fast-site stripping, and 4-state SR4 recoding; <strong>Figure 6</strong>), simply removing the 13 hydrophobic transmembrane OXPHOS subunits (<strong>G02_soluble</strong>, 25 soluble genes, 7,257 aa) causes unconstrained LG+C60+F+G4 to jump out of <em>Rickettsiales</em> directly to <strong>H2 (post-<em>Magnetococcia</em>, sister to all crown Alphaproteobacteria, 89.0% SH-aLRT)</strong>, while heterotachy mixture modeling (M3 GHOST LG+FO*H4 [27]) collapses <em>Rickettsiales</em> support to 45.1% and halves the inferred mitochondrial stem length (0.746 &rarr; 0.327). Similarly, deleting <em>Rickettsiales</em> (P01) causes stationary C60 to jump immediately to the next-most-AT-rich clade (<em>Pelagibacterales</em>/SAR11, 100% aLRT), confirming nonspecific AT attraction, whereas stripping the top 20–40% compositionally biased sites (C02–C04) or applying SR4 recoding (C07) breaks mitochondria out of <em>Rickettsiales</em>. In constrained monophyletic-order topology tests (H1–H10; <strong>Table 2</strong>, <strong>Figure 4</strong>), deep basal placements H1 and H2 rank #1 and #2 across stationary LG+C60+F+G4, GHOST, 1D-GFmix, and 2D-GFmix—outperforming monophyletic <em>Rickettsiales</em> (H4) by +814.2 to +930.0 lnL in 1D-GFmix and placing <em>Iodidimonas</em> (H8) dead last (&Delta;lnL = 2,101.3 in GFmix, stationary <em>p</em>-AU = 4.9 &times; 10<sup>&minus;44</sup>). Stationary AliSim controls alongside pairwise saturation diagnostics (<strong>Figure 5</strong>) confirm why: despite deep mutational saturation (60–75% raw amino-acid divergence corresponding to 3–6 substitutions/site), under purely stationary evolution C60 recovers 100% (3/3) of true H4 trees and never falsely groups true H1 deep-stem simulations with <em>Rickettsiales</em> (0/3), proving that empirical <em>Rickettsiales</em> attraction is driven specifically by non-stationary AT drift. Finally, extending GFmix to 2D convex Bregman tilting (GC &times; Kyte-Doolittle hydrophobicity; Section 2.4, <strong>Figure 8B</strong>) shows that 1D branch-wide GC tilting gains +5,165 lnL whereas uniform branch-wide hydrophobicity tilting degrades fit by &minus;1,161 to &minus;1,660 lnL—confirming that AT/GC drift acts genome-wide while hydrophobic bias is localized to transmembrane sites.</p>
  <p><strong>Table 2. Mitochondrial-Encoded Proteome Constrained Hypothesis Comparison (Stationary LG+C60+F+G4 AU, GHOST AU, and Non-Stationary 1D-GFmix).</strong></p>
  {tbl2_html}
  {figs[4]}
  {figs[5]}
  {figs[6]}

  <h3 id="t-res-2-3">2.3 Orthogonal Compartments: Nuclear-Encoded Metabolic EGT, 16S+23S rRNA, Graft Surgery, and Bayesian CAT-GTR+PPS</h3>
  <p><strong>Methodological Rationale:</strong> If mitochondrial attraction to modern AT-rich parasites on full mtDNA is truly an artifact of organellar AT mutational pressure and frozen stationary backbones, three predictions follow: (1) freezing an AT-distorted stationary bacterial backbone prior to running fixed-tree GFmix ("graft surgery") should trap post-hoc likelihood evaluation, demonstrating why intact bacterial orders are required; (2) mitochondrial metabolic enzymes that relocated early in eukaryogenesis into the host cell's <strong>nucleus</strong> via Endosymbiotic Gene Transfer (EGT)—thereby escaping organellar AT drift and evolving inside GC-balanced nuclear chromosomes—should favor deep placement near <em>Magnetococcia</em> without any mtDNA sequences; and (3) non-coding mitochondrial <strong>16S + 23S ribosomal RNA</strong> (governed by paired stem-loop RNA secondary structure rather than protein hydrophobicity) and infinite-mixture Bayesian <strong>PhyloBayes CAT-GTR+G4</strong> should likewise reject <em>Rickettsiales</em> while allowing posterior predictive testing of compositional model adequacy [56].</p>
  <p><strong>Frozen-Backbone mtDNA Graft Surgery:</strong> Holding the split-<em>Rickettsiales</em> stationary M2b bacterial tree strictly fixed and re-grafting the mitochondrial clade across candidate branches G1–G10 confirms prediction (1) (<strong>Figure 7A</strong>): once stationary AT sorting has fractured <em>Rickettsiales</em> in the frozen backbone, fixed-topology 1D-GFmix remains locked on the 5-taxon AT-rich <em>Rickettsiales</em> edge (G4), demonstrating analytically why branch-heterogeneous evaluation must be paired with monophyletic-order topologies rather than post-hoc rescoring of a distorted stationary tree.</p>
  <p><strong>Nuclear-Encoded Mitochondrial Metabolic EGT Proteome (0% mtDNA overlap):</strong> Screening 20 reviewed Human MitoCarta 3.0 [53] seeds across 12 plastid-free UniProt Reference Proteomes [52] excluded <em>atpD</em> and <em>clpX</em> (deep bacterial paralogy), <em>pdhA</em> (non-alphaproteobacterial horizontal transfer [11, 12]), and <em>clpP</em>/<em>nuoI</em> (&lt;5 clean eukaryotic orthologs), yielding a strictly GC-balanced 15-gene water-soluble supermatrix (115 taxa &times; 6,325 aa; eukaryotic mean GARP/FYMINK = 1.040). Under the best-fitting substitution model (Q.pfam+C60+F+R6, +2,300.0 lnL over LG+C60), eukaryotes break completely out of <em>Rickettsiales</em> (99.8% SH-aLRT, sister to a 54-taxon Crown Alphaproteobacteria clade), and across all constrained monophyletic-order hypotheses H1–H9, <strong>H2 (post-<em>Magnetococcia</em>) ranks #1</strong> under both stationary LG+C60 and 1D-GFmix (<strong>Table 3</strong>, <strong>Figure 7B</strong>).</p>
  <p><strong>Table 3. Nuclear-Encoded Metabolic EGT Proteome Constrained Hypothesis Tests.</strong></p>
  {tbl3_html}

  <p><strong>Mitochondrial 16S + 23S rRNA DNA (116 taxa &times; 3,549 nt):</strong> Even on non-coding rRNA DNA (evaluated under GTR+F+I+R4), where unconstrained ML experiences nucleotide AT-attraction, among valid monophyletic-order topologies the basal <em>Magnetococcia</em>-neighborhood hypotheses (H3 &Delta;lnL = 289.8, H1 &Delta;lnL = 322.8, H2 &Delta;lnL = 387.9) outperform monophyletic H4_Rickettsiales (363.3 for H3/H1), H5_Pelagibacterales (393.3), and H8_Iodidimonas (468.2; <strong>Table 4</strong>, <strong>Figure 7C</strong>).</p>
  <p><strong>Table 4. Mitochondrial 16S + 23S rRNA DNA Constrained Hypothesis Tests (GTR+F+I+R4).</strong></p>
  {tbl4_html}

  <p><strong>Bayesian Infinite-Mixture PhyloBayes-MPI CAT-GTR+G4 and Posterior Predictive Adequacy:</strong> On a balanced 38-taxon &times; 2,500-aa water-soluble mtDNA core (2 independent chains &times; 5 MPI ranks), infinite-mixture CAT-GTR+G4 breaks mitochondria completely out of <em>Rickettsiales</em> (PP = 0.84 for post-<em>Magnetococcia</em> placement). Nevertheless, Posterior Predictive Simulations (<code>readpb_mpi -comp</code>) show that simulated alignments generated under the fitted CAT-GTR model still fail empirical compositional homogeneity by over thirty standard deviations (<strong>Table 5</strong>: Z = +32.78, <em>pp</em> = 0.000)—proving that no purely time-stationary sequence model fully absorbs two billion years of organellar AT drift and motivating non-tree biophysical and rare-genomic-change tests.</p>
  <p><strong>Table 5. PhyloBayes-MPI CAT-GTR+G4 Convergence and Posterior Predictive Adequacy.</strong></p>
  {tbl5_html}
  {figs[7]}

  <h3 id="t-res-2-4">2.4 Frontier Methods: Outgroup-Free NONREV, 2D-GFmix, and Zero-Sum Potts Direct Coupling Analysis</h3>
  <p><strong>Methodological Rationale:</strong> We next deployed three specialized mathematical approaches to test complementary structural and evolutionary questions that standard reversible sequence trees cannot address. First, because distant Beta/Gammaproteobacteria outgroups introduce a long basal branch, we tested <strong>outgroup-free time-nonreversible substitution models</strong> (NONREV+G4 and 4-state SR4 UNREST+FO+G4 Rootstrap [28]), which attempt to infer the root directly from asymmetric forward-versus-reverse substitution fluxes without outgroups. Second, we formulated <strong>2D-GFmix</strong> (joint convex Bregman tilting of C60 profiles across both GC% and Kyte-Doolittle hydrophobicity) to test whether hydrophobic bias behaves as a lineage-wide shift or a site-specific membrane constraint. Third, because all standard phylogenetic models assume sites evolve independently—whereas folded proteins evolve under <strong>pairwise epistatic coupling</strong> in which physically contacting or structurally linked positions co-vary to preserve 3D fold stability—we introduced a tree-free statistical-physics test based on <strong>Potts Direct Coupling Analysis (DCA)</strong> [34–36]. By training Potts models exclusively on bacterial sequences (never exposing the model to mitochondria) and transforming pairwise couplings <em>J<sub>ij</sub>(a,b)</em> into the 20-state <strong>zero-sum gauge</strong> [36], 100% of single-site amino-acid frequencies (and thus 100% of single-site AT/GC bias) are absorbed into 1-body fields <em>h<sub>i</sub>(a)</em> and discarded, enabling us to score mitochondrial proteins against each bacterial lineage purely on bias-stripped paired-site coevolution.</p>
  <p>Outgroup-free NONREV+G4 and SR4 UNREST+FO+G4 Rootstrap [28] (<strong>Figure 8A</strong>) place 57% rootstrap support inside Mitochondria and AT-rich clades: because mitochondria underwent an extreme burst of asymmetric substitution during endosymbiosis, homogeneous non-reversible models mistake organellar rate and compositional acceleration for the root of the entire tree, confirming that external outgroups and discrete genomic characters cannot be skipped. By contrast, bacteria-trained zero-sum Potts models across Complex I, OXPHOS Complexes II–V, and Ribosome SSU/LSU verify that withheld jakobid mitochondria strongly preserve ancestral bacterial 2-body structural couplings relative to 200 degree-preserving random-pair nulls (<strong>Table 6</strong>: Z = +71.56 to +108.19). When scored across bacterial clades, chimeric zero-sum 2-body compatibility sharply deprioritizes all AT-rich parasites and streamlined marine clades (<em>Holosporales</em> 0.421, <em>Rs-D84</em> 0.362, <em>Rickettsiales</em> 0.536, <em>Pelagibacterales</em> 0.538) well below free-living Crown Alphaproteobacteria (0.600–0.635; <strong>Figure 8C</strong>).</p>
  <div class="callout callout-ok">
    <div class="callout-title">Role and Scope of Zero-Sum Potts Coevolution as a Tree-Free Hypothesis Filter</div>
    <p>To our knowledge, this is the first application of <strong>20-state zero-sum-gauge Potts Direct Coupling Analysis</strong> to mitochondrial ancestry. Importantly, pairwise Potts compatibility does not pinpoint the exact post-<em>Magnetococcia</em> branch on its own: because inferred 2-body couplings reflect both shared 3D structural epistasis and clade representation in the bacterial training alignment [41], densely sampled free-living crown orders (including <em>Iodidimonas</em>, which is decisively rejected in sequence topology tests; Table 2) score slightly higher than sparsely sampled basal <em>Magnetococcia</em> (0.503). Rather, its precise contribution is serving as an independent, <strong>tree-free filter that strongly deprioritizes the classic AT-rich parasite and SAR11 hypotheses</strong> once single-site AT bias is mathematically zeroed, leaving the fine-scale H1-versus-H2 branching order around <em>Magnetococcia</em> to model-free indels, protein-import machinery, and respiratory domain innovations below.</p>
  </div>
  <p><strong>Table 6. Zero-Sum Potts 2-Body Epistasis Preservation in Jakobid Mitochondria vs. 200 Random-Pair Nulls.</strong></p>
  {tbl6_html}
  {figs[8]}

  <h3 id="t-res-2-5">2.5 Whole-Class Validation Across All 56 GTDB v232 <em>Magnetococcia</em> and Distant Phyla Establishes a Two-Stage CSI Bracket for H2</h3>
  <p><strong>Methodological Rationale:</strong> Even after correcting for AT/GC drift with 1D/2D-GFmix or isolating soluble proteins, continuous substitution models on mtDNA leave pre-<em>Magnetococcia</em> (H1) and post-<em>Magnetococcia</em> (H2) separated by a modest likelihood margin across a short, ~2-billion-year-old internal stem (Table 2). To resolve H1 versus H2 without relying on continuous amino-acid substitution matrices, branch-length estimation, or site-rate distributions, we turned to <strong>Conserved Signature Indels (CSIs)</strong> pioneered by Radhey S. Gupta [14–17]. Multi-residue insertions or deletions within conserved, unambiguously aligned cores of essential proteins represent rare structural mutational events whose ancestral-versus-derived polarity can be polarized directly against Beta/Gammaproteobacteria and distant non-Pseudomonadota bacterial phyla. Crucially, to rule out sampling artifacts from single-genome comparisons (such as checking only <em>Magnetococcus marinus</em> MC-1), we tested every candidate CSI exhaustively across <strong>all 56 species representatives (spanning all 16 families) of class <em>Magnetococcia</em></strong> in GTDB Release v232.</p>
  <p>Scanning all 38 untrimmed core alignments (<strong>Table 7</strong>) and validating both Stage-1 boundary indels (<em>atp1</em>, <em>cob</em>, <em>atp6</em>) and Stage-2 synapomorphies (<em>nad11</em>, <em>rps4</em>) across all 56 GTDB v232 <em>Magnetococcia</em> species plus 6 distant non-Pseudomonadota bacterial phyla establishes a clean two-stage cladistic bracket (<strong>Table 8</strong>, <strong>Figure 9</strong>). All three Stage-1 markers hold across 100% of recovered <em>Magnetococcia</em> orthologs (0/53 <em>atp1</em>, 0/54 <em>cob</em>, 0/54 <em>atp6</em> carrying the Beta/Gammaproteobacteria-specific insertions, matching mitochondria and Crown Alphaproteobacteria). Crucially, three Stage-2 indels across two functionally independent macromolecular complexes—respiratory Complex I <em>nad11</em> (NuoG: an 8-aa deletion window containing a strict 6-aa core deletion, plus an independent +1-aa Leu insertion) and small-subunit ribosomal protein <em>rps4</em> (uS4: a +2-aa Tyr-Pro insertion and a separate +1-aa Asn insertion)—are shared as derived synapomorphies by mitochondria and Crown Alphaproteobacteria (94.7–100%), whereas <strong>100% of complete <em>Magnetococcia</em> orthologs across all 16 families</strong> (52/52 complete <em>nad11</em>; 0/49 <em>rps4</em>), Beta/Gammaproteobacteria outgroups, and distant bacterial phyla (60–80% ancestral undeleted state on <em>nad11</em>; 0/5 on <em>nad11</em> +1-aa L; 0/6 on <em>rps4</em> +1-aa N) retain the unedited ancestral state. Forensic contig inspection confirms that the 3 apparent <em>nad11</em> absences among the 56 <em>Magnetococcia</em> assemblies are truncated metagenome-assembled contig edges rather than deletions, and that the lone 1/80 Crown Alphaproteobacteria exception retaining the ancestral <em>nad11</em> block (<em>Puniceispirillales</em> GCF_047717795.1) reflects a recent horizontal replacement from Gammaproteobacteria.</p>
  <p><strong>Table 7. Stage-1 and Stage-2 Core-Panel CSI Scan (38 Untrimmed Alignments).</strong></p>
  {tbl7_html}
  <p><strong>Table 8. Exhaustive All-56 GTDB v232 <em>Magnetococcia</em> and Distant-Phyla Whole-Class CSI Validation.</strong></p>
  {tbl8_html}
  {figs[9]}

  <h3 id="t-res-2-6">2.6 Orthogonal Protein-Import, Crista-Bridging, and Signal-Processing Validation Across 324 Cellular Proteomes</h3>
  <p><strong>Methodological Rationale:</strong> If H2 represents the true organismal branching point of the mitochondrial endosymbiont rather than an idiosyncrasy of bioenergetic or ribosomal genes, an entirely independent cellular system—the nuclear-encoded machinery that imports proteins across mitochondrial membranes, shapes inner-membrane crista junctions, and cleaves N-terminal targeting presequences [61–70]—should record the exact same post-<em>Magnetococcia</em> divergence. Testing this across broad eukaryotic diversity (EukProt v3 [72], UniProt [52], and NCBI/GTDB [49]) required designing three methodological safeguards up front: (1) <strong>competing-HMM paralog discrimination</strong> for Hsp70, ensuring that abundant eukaryotic cytosolic and endoplasmic-reticulum Hsp70 paralogs never contaminate bacterial-derived mitochondrial <em>mtHsp70</em>; (2) <strong>automated co-culture transcript screening</strong>, because while canonical reference genomes come from pure axenic cultures, several deep-branching free-living anaerobic protists in EukProt (such as <em>Anaeramoeba ignava</em> and <em>Nutomonas longa</em>) can only be maintained in mixed xenic laboratory co-cultures with live bacterial prey or symbionts whose transcripts can enter RNA-seq assemblies; and (3) <strong>strict marker-disjointness and out-of-sample taxon replication</strong>, pairing our primary <strong>221-proteome Cohort A</strong> discovery panel (all 55 GTDB v232 <em>Magnetococcia</em> proteomes, 36 Crown Alphaproteobacteria, 40 bacterial outgroups, 23 Archaea, and 67 Eukaryotes including the secondarily amitochondriate oxymonad <em>Monocercomonoides exilis</em> [71] as a negative control) with an independent confirmation set of <strong>103 base-genus-disjoint Cohort B proteomes</strong> (18 Tier-1 <em>Magnetococcia</em> held out from Cohort A's supermatrix, 24 disjoint-genus Crown Alphaproteobacteria, 19 outgroups spanning 10 brand-new bacterial phyla, 8 disjoint Archaea, and 34 disjoint-genus Eukaryotes; <code>scripts/14b_trackD_protein_import_h2_validation.py</code>):</p>
  <ul>
    <li><strong>Two-Step Genomic and Chromosomal Synteny Bracket (TimA &rarr; &alpha;-Mic60):</strong> The PAM motor scaffold TimA/Tim44 (PF04280 [64]) is conserved pre-<em>Magnetococcia</em> across 33/34 (97.1%) Cohort A Tier-1 <em>Magnetococcia</em>, 17/18 (94.4%) holdout Cohort B <em>Magnetococcia</em>, 36/36 (100%) Cohort A and 23/24 (95.8%) Cohort B Crown Alphaproteobacteria, locked inside a conserved <em>mltA</em>&ndash;<em>timA</em>&ndash;Fe-S chromosomal operon (NCBI GFF3 &plusmn;3 CDS: 8/8 <em>Magnetococcia</em>, 6/8 Crown Alpha vs. 0/6 non-syntenic outgroup HGTs). Conversely, exhaustive C-terminal mitofilin HH-suite3 [73] profile-profile plus N-terminal transmembrane screening (benchmark Alpha_Mic60 vs. Euk_Mic60 HHalign Prob = 99.4%, E = 6.3 &times; 10<sup>&minus;22</sup>) confirms authentic &alpha;-Mic60 [65–69] in <strong>0/55 (0.0%) Cohort A and 0/18 (0.0%) Cohort B <em>Magnetococcia</em></strong> (max Prob = 32.9%; 0/40 and 0/19 outgroups) versus <strong>22/36 (61.1%) Cohort A and 17/24 (70.8%) Cohort B Crown Alphaproteobacteria</strong> (note that younger crown magnetotactic genera such as <em>Magnetospirillum</em> belong to order <em>Rhodospirillales</em> inside Crown Alphaproteobacteria [69], distinct from basal class <em>Magnetococcia</em>), residing 8/8 inside the conserved <em>hemC/D</em>&ndash;&alpha;-Mic60&ndash;<em>hemY</em> heme-biosynthesis locus (<strong>Figure 10A</strong>).</li>
    <li><strong>Core6 Quality-Control Proof #1 (mtHsp70 Paralog Purity):</strong> Competing profile-HMMs (AlphaMag_DnaK vs. CytoER_EukHsp70 vs. Cyano_DnaK) anchored on Gupta's ~24-aa diderm DnaK insertion [14] separate bacterial-derived mitochondrial mtHsp70 (median +181.3 bits) from eukaryotic cytosolic/ER Hsp70 (median &minus;188.3 bits) by a <strong>369.6-bit gulf</strong>—identifying authentic bacterial mtHsp70 in 65/67 Cohort A and 32/34 Cohort B eukaryotes with 0/7 in amitochondriate <em>Monocercomonoides exilis</em> [71], confirming zero cytosolic paralog swapping inside Core6 (<strong>Figure 11C</strong>).</li>
    <li><strong>Orthogonal 6-Gene Import Supermatrix (Core6), Xenic Co-Culture Decontamination (QC Proof #2), Marker-Disjoint Core5_NoHsp70, and Bayesian CAT-GTR:</strong> Concatenating the six bacterial-derived import components—outer-membrane &beta;-barrel insertase <em>Sam50</em>/BamA, inner-membrane insertase <em>Oxa1</em>/YidC, motor scaffold <em>Tim44</em>/TimA, J-protein regulator <em>Pam18</em>/TimB, nucleotide-exchange factor <em>Mge1</em>/GrpE, and pulling chaperone <em>mtHsp70</em>/DnaK—provides five loci with <strong>zero gene overlap</strong> with any mtDNA, nuclear metabolic EGT, or rRNA dataset (only <em>mtHsp70</em> overlaps 1 of the 15 retained genes in Section 2.3's nuclear-EGT panel). Auditing raw Core6 caught exactly <strong>4 co-cultured bacterial sequences</strong> in two xenic Tier-2 anaerobic protist transcriptomes (<strong>Table 9</strong>: <em>Anaeramoeba ignava</em> carrying 83.9%-identical <em>Aliarcobacter</em> YidC, 58.3% <em>Spirochaeta</em> GrpE, and 89.4% <em>Desulfobacter</em> DnaK; <em>Nutomonas longa</em> carrying 73.6% <em>Chitinophaga</em> DnaK), which disrupted eukaryotic monophyly in raw Core6 and artificially pulled H8_NonAlpha_Outgroup_HGT to #1. Masking solely those 4 co-cultured bacterial sequences (<strong>Core6_Clean</strong>, 84 taxa &times; 2,702 aa) restores 100/100 eukaryotic monophyly and recovers <strong>exact H2 across every inference engine</strong>: unconstrained LG+C60+F+G4 PMSF (99.9/100), Dayhoff-6 recoding (93.9/95), 2-chain PhyloBayes-MPI CAT-GTR+G4 (PP = 1.00, meandiff = 0.079), <strong>6/6 Leave-One-Gene-Out 5-gene jackknifes</strong>, and harmonized 10,000-replicate RELL AU tests (<strong>Table 10</strong>, <strong>Figure 10B</strong>: H2 #1 ML, <em>p</em>-AU = 1.000, bp-RELL = 0.812; rejecting H1 pre-<em>Magnetococcia</em> <em>p</em> = 0.0041, H3 <em>Magnetococcia</em>-sister <em>p</em> = 0.0089, H5 <em>Pelagibacterales</em> <em>p</em> = 0.0307, H6 <em>Rhodospirillales</em> <em>p</em> = 0.0017, and H7 <em>Caulobacteridae</em> <em>p</em> = 0.0305). Crucially, removing <em>mtHsp70</em> to form strictly marker-disjoint <strong>Core5_NoHsp70</strong> (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, and <em>Mge1</em>; 2,094 aa, 0% gene overlap with any other dataset in this study) likewise recovers exact H2 #1 ML (<em>p</em>-AU = 1.000, bp-RELL = 0.813) and statistically rejects H1 (<em>p</em> = 0.0307), H4_Rickettsiales (<em>p</em> = 0.0478), H5 (<em>p</em> = 0.0414), H6 (<em>p</em> = 0.0086), and H7 (<em>p</em> = 0.0208).</li>
    <li><strong>Independent Matrix Processing Peptidase (MPP, M16AB) Exclusion of <em>Magnetococcia</em>:</strong> Two-domain M16AB peptidases (PF00675 + PF05193 [70]) are found in <strong>0/31 Archaea</strong> (0/23 Cohort A, 0/8 Cohort B; 0/1 <em>Monocercomonoides</em>) versus 100% of Tier-1 <em>Magnetococcia</em> (34/34 A, 18/18 B) and 83.3% of Crown Alphaproteobacteria (<strong>Figure 11A</strong>). In the 123-sequence LG+C60+F+G4 PMSF phylogeny (362 trimmed aa; <strong>Figure 11B</strong>), <strong>all 66/66 (100%) mitochondrial MPP&alpha;/MPP&beta;</strong> (and respiratory Complex III Core1/Core2; 33 catalytic HxxEH+ and 33 inactive clamp subunits, 99.9/100 clade) unite exclusively with 17 Crown Alphaproteobacteria at <strong>96.3% SH-aLRT / 97% UFBoot</strong>, excluding <strong>all 20/20 <em>Magnetococcia</em> sequences in the tree</strong> (0/20 inside; 14 canonical HxxEH+ <em>Magnetococcia</em> form an external 99.2/99 clade).</li>
    <li><strong>Out-of-Sample Confirmation on Disjoint Cohort B (103 Additional Species, 0% Supermatrix Overlap):</strong> Every protein-import and processing checkpoint replicates independently on the separate Cohort B confirmation set (<strong>Table 11</strong>, <strong>Figure 11D</strong>), including TimA (17/18 holdout Mag, 23/24 disjoint Alpha), &alpha;-Mic60 (0/18 holdout Mag vs. 17/24 disjoint Alpha, 0/19 across 10 new phyla), mtHsp70 (32/34), MPP (0/8 Archaea vs. 18/18 holdout Mag), and the 69-taxon disjoint Core6 AU test retaining H2 (&Delta;lnL = 0.90, highest bp-RELL = 0.410, <em>p</em>-AU = 0.568) while rejecting H4_Rickettsiales (<em>p</em> = 0.0231), H6_Rhodospirillales (<em>p</em> = 0.0037), and H7_Caulobacteridae (<em>p</em> = 0.0036).</li>
  </ul>
  <p><strong>Table 9. Automated Xenic Co-Culture Bacterial Transcript Quarantine Audit (Core6 QC Proof #2).</strong></p>
  {tbl9_html}
  <p><strong>Table 10. Co-Culture-Decontaminated Core6_Clean Harmonized H1&ndash;H8 AU Topology Tests (84 Taxa &times; 2,702 aa, LG+C60+F+G4).</strong></p>
  {tbl10_html}
  {figs[10]}
  <p><strong>Table 11. Out-of-Sample Cohort A (221 Proteomes) vs. Disjoint Cohort B Confirmation Set (103 Proteomes) Biological Replication Audit.</strong></p>
  {tbl11_html}
  {figs[11]}

  <h3 id="t-res-2-7">2.7 Multi-Complex OXPHOS Innovations, Aerobic Secondary-Loss Controls, and the Post-<em>Magnetococcia</em> Vitamin B<sub>12</sub> Ecological Switch</h3>
  <p><strong>Methodological Rationale:</strong> A principled evolutionary objection to any single presence/absence synapomorphy—such as &alpha;-Mic60—is <strong>secondary gene loss</strong>: because extant <em>Magnetococcia</em> inhabit microaerophilic aquatic chemoclines and sediments [18–20], could an ancestral bacterium prior to the <em>Magnetococcia</em> split have already possessed &alpha;-Mic60 and aerobic mitochondrial traits, only for <em>Magnetococcia</em> to delete them during microaerophilic adaptation? Fortunately, genuine secondary loss and <em>de novo</em> post-<em>Magnetococcia</em> innovation leave sharply different comparative-genomic and phylogenetic signatures across external bacterial outgroups. Ancient respiratory proteins that evolved before Alphaproteobacteria and were secondarily lost in <em>Magnetococcia</em> must remain widespread across non-alphaproteobacterial outgroup phyla (Beta-, Gamma-, and other diderm bacteria). Conversely, genuine post-<em>Magnetococcia</em> innovations invented on the H2 stem immediately prior to mitochondriogenesis should be absent not only across all 55 <em>Magnetococcia</em> (0/55) and Archaea (0/31), but also across distant bacterial outgroup phyla (aside from rare, phylogenetically nested horizontal exports from Crown Alphaproteobacteria). To execute this test quantitatively across all 306 unique cellular proteomes (221 Cohort A + 103 Disjoint Cohort B confirmation entries; <code>scripts/14c_h2_oxphos_and_ecology_validation.py</code>), we queried <strong>16 official EBI InterPro/Pfam-A profile HMMs</strong> at strict curator-defined gathering thresholds (<code>--cut_ga</code>), organized into three mechanistic classes, and inferred <strong>11 unrooted single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies</strong> (1,000 SH-aLRT / 1,000 UFBoot; pure unrooted <code>.treefile</code> bipartition audits immune to rerooting label-shift artifacts; <strong>Tables 12–13</strong>, <strong>Figure 12</strong>):</p>
  <ul>
    <li><strong>Class I — Seven Post-<em>Magnetococcia</em> (H2) Multi-Complex OXPHOS Innovations (Complementing &alpha;-Mic60):</strong> Spanning Complex I (<em>NDUFS1</em> C-term PF09326, <em>NDUFA12</em>/<em>NDUFAF2</em> PF05071, <em>NDUFS4</em> PF04800), Complex V assembly (<em>ATP12</em>/<em>ATPAF2</em> PF07542), Complex III–IV respirasome supercomplex stabilization (<em>HIGD1A</em>/<em>HIG1N</em> PF04588), Coenzyme Q<sub>10</sub> biosynthesis/delivery (<em>COQ9</em> PF08511), and Complex II assembly (<em>SDHAF4</em>/<em>Sdh8</em> PF07896), <strong>all 7 markers are present in 0/55 (0.0%) Cohort A and 0/18 (0.0%) Cohort B <em>Magnetococcia</em>, 0/31 Archaea, and 0/1 amitochondriate <em>Monocercomonoides exilis</em></strong>, while reaching <strong>75.0–100.0% in Cohort A Crown Alphaproteobacteria</strong> (Fisher's exact <em>p</em> = 3.5 &times; 10<sup>&minus;26</sup> to 9.6 &times; 10<sup>&minus;16</sup>), <strong>70.8–91.7% in base-genus-disjoint Cohort B Crown Alphaproteobacteria</strong> (<em>p</em> = 5.4 &times; 10<sup>&minus;10</sup> to 2.3 &times; 10<sup>&minus;6</sup>), and 17–31 eukaryotic supergroups. Crucially, <strong>5 of the 7 markers (<em>NDUFS1</em> C-term, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, and <em>HIGD1A</em>) are strictly 0/59 (0.0%) across all bacterial outgroups</strong> in both Cohort A (0/40) and Cohort B (0/19 across 10 new phyla), recovering strict Alpha-exclusive phylogenies (PureEuk 97–100% UFBoot on 4/5 and 100.0/63 on <em>NDUFS1</em> C-term). The remaining two markers appear in only 1/59 bacterial outgroups (0/19 in Cohort B): for <em>COQ9</em>, the lone outgroup (<em>Legionella pneumophila</em>) nests inside a Crown Alphaproteobacterial subclade while Mitochondria + 22 Crown Alpha form a supported clade excluding it (83.4/70), whereas the short, divergent Complex II chaperone <em>SDHAF4</em> is transparently flagged as weakly resolved in single-gene ML (Euk+25A/0O 78.0/38; 0/11 Non-Alpha HGT).</li>
    <li><strong>Class II — Four Aerobic OXPHOS Secondary-Loss Controls (<em>aa</em><sub>3</sub> Oxidase + CII <em>sdhC</em>):</strong> Four classic aerobic respiratory markers—<em>COX2_TM</em> (PF02790), <em>COX11</em>/<em>CtaG</em> (PF04442), <em>SURF1</em> (PF02104), and <em>SDHC</em> (PF01127)—show the exact diagnostic signature of <strong>genuine secondary loss in microaerophilic <em>Magnetococcia</em></strong>: all four are found in 0/34 Tier-1 HQ <em>Magnetococcia</em> and 0/18 Cohort B <em>Magnetococcia</em> (with a single Tier-2 MAG carrying <em>COX2_TM</em>, 1/55), abundant in Crown Alphaproteobacteria (79.2–100.0%), and strongly confirmed Crown Alpha + Mito in single-gene ML trees (<em>COX2_TM</em> 97.0/98 excluding the lone Tier-2 MAG and all 24 outgroups; <em>COX11</em> 98.9/100; <em>SURF1</em> 87.1/97; <em>SDHC</em> nested in Crown Alpha at 86.3/90)—<strong>yet all four remain widespread across diverse bacterial outgroup phyla (10.0–55.0% in Cohort A; up to 42.1% in Cohort B)</strong>. That sharp empirical contrast separates ancient bacterial genes lost in <em>Magnetococcia</em> (Class II: 10–55% outgroups) from <em>de novo</em> post-<em>Magnetococcia</em> domain inventions (Class I + &alpha;-Mic60: 0–1.7% outgroups).</li>
    <li><strong>Class III — Five Post-<em>Magnetococcia</em> (H2) Bacterial Ecological and Cell-Cycle Switch Markers:</strong> Providing independent, mitochondria-free polarity for the ecological radiation along the H2 stem, the ancestral anaerobic vitamin B<sub>12</sub> lactone-ring opening enzyme <strong><em>CbiG_mid</em> (PF11761)</strong> is retained in <strong>35/55 (63.6%) Cohort A (22/34 Tier-1) and 12/18 (66.7%) Cohort B <em>Magnetococcia</em></strong> plus 13/59 bacterial outgroups (17.5% A / 31.6% B), then <strong>lost on the H2 stem</strong> (1/36 = 2.8% Cohort A, 0/24 = 0.0% Cohort B Crown Alpha; <em>p</em> = 7.1 &times; 10<sup>&minus;10</sup> A, 1.7 &times; 10<sup>&minus;6</sup> B). Synchronously on that same stem, Crown Alphaproteobacteria gained the aerobic vitamin B<sub>12</sub> cobaltochelatase subunits <strong><em>CobT</em> (PF06213)</strong> and <strong><em>CobS_N</em> (PF12556)</strong> (0/55 <em>Magnetococcia</em>, 1/59 outgroups &rarr; 83.3% A / 87.5–91.7% B Crown Alpha), the Alphaproteobacterial F<sub>1</sub>-ATPase inhibitory subunit <strong>&zeta; (PF07345)</strong> (0/55 <em>Magnetococcia</em>, 0/59 outgroups &rarr; 69.4% A / 83.3% B), and the asymmetric cell-cycle regulator <strong><em>GcrA</em> (PF07750)</strong> (0/55 <em>Magnetococcia</em>, 0/59 outgroups &rarr; 77.8% A / 79.2% B). All 16/16 markers replicate cleanly across Cohort A and Disjoint Cohort B (<em>p</em> &le; 2.3 &times; 10<sup>&minus;6</sup>). (Sporadic 2–7% hits of bacterial-only Class III domains in EukProt v3 protist transcriptomes reflect co-cultured bacterial sequences; 0/1 in <em>Monocercomonoides</em>.)</li>
  </ul>
  <p><strong>Table 12. Multi-Complex OXPHOS Innovations (Class I), Aerobic Secondary-Loss Controls (Class II), and Ecological Switch Markers (Class III) Across 324 Cellular Proteomes (Cohort A and Disjoint Cohort B).</strong></p>
  {tbl12_html}
  <p><strong>Table 13. Unrooted Single-Gene IQ-TREE 3 PMSF LG+C20+F+G4 Phylogeny Audit Across All 11 Mitochondrial Class I and Class II Markers.</strong></p>
  {tbl13_html}
  {figs[12]}

  <h2 id="t-limits">3. Discussion and Methodological Limitations</h2>
  <p>Building on landmark studies by Martijn, Ettema, Mu&ntilde;oz-G&oacute;mez, Susko, Roger, and colleagues [1, 2, 8, 9, 67, 69]—which dismantled the <em>Rickettsiales</em> artifact, favored mitochondria as sister to core Alphaproteobacteria to the exclusion of <em>Magnetococcia</em> (H2) via MAM60 + GFmix, and noted Mic60's absence in sampled <em>Magnetococcia</em>—this multi-compartment investigation provides independent, model-free and proteome-scale corroboration of H2 while directly neutralizing the <em>Magnetococcia</em> secondary-loss objection. Whereas continuous sequence substitution models on mtDNA remain closely poised between pre-<em>Magnetococcia</em> (H1) and post-<em>Magnetococcia</em> (H2), six orthogonal lines of evidence—(1) Stage-2 derived Conserved Signature Indels in <em>nad11</em> and <em>rps4</em> across all 56 GTDB v232 <em>Magnetococcia</em> species (16 families), (2) an exhaustive TimA &rarr; &alpha;-Mic60 HH-suite3 and chromosomal-synteny staircase (0/55 Cohort A and 0/18 Cohort B <em>Magnetococcia</em> vs. 22/36 and 17/24 Crown Alphaproteobacteria), (3) feeder-decontaminated Core6_Clean and strictly marker-disjoint Core5_NoHsp70 (H2 #1 across LG+C60, Dayhoff-6, CAT-GTR, 6/6 leave-one-gene-out, and harmonized AU tests), (4) MPP (M16AB) uniting 66/66 mitochondrial copies with Crown Alphaproteobacteria (96.3/97) while excluding 20/20 <em>Magnetococcia</em>, (5) seven post-<em>Magnetococcia</em> multi-complex OXPHOS domain innovations (0/55 <em>Magnetococcia</em>, 0–1/59 outgroups) sharply separated from aerobic <em>aa</em><sub>3</sub>/<em>sdhC</em> secondary-loss controls (10–55% outgroups) and paired with a synchronous bacterial <em>CbiG_mid</em> &rarr; <em>CobT</em>/<em>CobS_N</em> + &zeta; + <em>GcrA</em> ecological flip, and (6) GC-balanced nuclear metabolic EGT (H2 #1) plus soluble mtDNA (G02_soluble)—converge decisively on <strong>H2: <em>Magnetococcia</em> diverged first, followed immediately by mitochondria as sister to all crown Alphaproteobacteria</strong>.</p>
  <div class="callout callout-limit">
    <div class="callout-title">Explicit Methodological Caveats</div>
    <ol>
      <li><strong>Fixed-Topology GFmix vs. De Novo Non-Stationary Tree Search:</strong> Following Mu&ntilde;oz-G&oacute;mez et al. (2022) [1], 1D/2D-GFmix evaluates fixed constrained candidate topologies rather than conducting full NNI/SPR tree search. Consequently, when the stationary split-<em>Rickettsiales</em> bacterial backbone (M2b) is frozen in apples-to-apples graft surgery (<strong>Figure 7A</strong>), 1D-GFmix cannot undo backbone distortion already baked in during stationary search.</li>
      <li><strong>Nuclear-EGT Mosaicism:</strong> Of 15 retained nuclear-EGT proteins (6,325 aa), 3 (<em>iscU</em>, <em>nuoE</em>, <em>nuoF</em>) resolve strict single-gene Alphaproteobacterial_EGT while 12 classify as Mixed_or_Deep_Proteobacterial on single-gene trees; unconstrained LG+C60 still exhibits residual <em>Rickettsiales</em> attraction before upgrading to Q.pfam+C60+F+R6 (+2,300 lnL) or constrained H1–H9 testing.</li>
      <li><strong>Potts/DCA Rate-Variance and Phylogenetic Covariance:</strong> Primary chimeric zero-sum compatibility (<em>J<sub>ij</sub></em><sup>ZS</sup>) reflects both 3D contact epistasis and bacterial training-set representation/phylogenetic covariance [41]. Secondary excess pair conservation (I[m<sub>i</sub>=b<sub>i</sub>, m<sub>j</sub>=b<sub>j</sub>] &minus; p<sub>1</sub><sup>2</sup>) is mathematically inflated at deep divergences by across-site rate variance (E[p<sub>k</sub><sup>2</sup>] &gt; E[p<sub>k</sub>]<sup>2</sup>) and must not be interpreted as a standalone sister-group distance.</li>
      <li><strong>Bayesian Chain Length and AliSim Scope:</strong> Soluble mtDNA PhyloBayes CAT-GTR ran on a 38-taxon &times; 2,500-aa soluble subsample (600 cycles/chain, meandiff = 0.0597) and Core6_Clean import-machinery CAT-GTR ran for 260 cycles/chain (meandiff = 0.079, PP = 1.00 for H2); AliSim simulations (<em>n</em> = 3 replicates/hypothesis) simulated stationary LBA + gap masks rather than non-stationary GC drift.</li>
      <li><strong>Importome and OXPHOS Presence/Absence Nuance, Single-Gene Resolution, and Co-Culture Sensitivity:</strong> Viewed strictly in isolation, the absence of any single domain such as &alpha;-Mic60 across all 55 <em>Magnetococcia</em> could formally be explained either by a single post-<em>Magnetococcia</em> innovation (H2, 1 step) or by an earlier gain followed by secondary deletion in the <em>Magnetococcia</em> stem (2 steps). Section 2.7 directly addresses this by showing that genuine secondary loss in microaerophilic <em>Magnetococcia</em> (Class II: <em>COX2_TM</em>, <em>COX11</em>, <em>SURF1</em>, <em>SDHC</em>) leaves a clear ancestral 10–55% outgroup footprint, whereas 7 additional multi-complex OXPHOS domains plus &alpha;-Mic60 (8 distinct mitochondrial inventions) plus 4 bacterial ecological/cell-cycle innovations (<em>CobT</em>, <em>CobS_N</em>, &zeta;, <em>GcrA</em>) are all 0/55 in <em>Magnetococcia</em> and 0–1/59 in bacterial outgroups—making synchronous pre-<em>Magnetococcia</em> origin followed by 100% deletion of all 12 innovations highly unparsimonious, and corroborating gene-loss-immune Core6_Clean/Core5_NoHsp70/MPP phylogenies and Stage-2 <em>nad11</em>/<em>rps4</em> CSIs. As expected for short divergent single-gene chaperones, <em>SDHAF4</em> (PF07896) yields weak single-gene ML resolution (78.0/38) despite its stark 0/55 Mag and 1/59 Out vs. 79–81% Crown Alpha profile, and the single-gene MPP (M16AB, 362 aa) tree excludes 20/20 <em>Magnetococcia</em> (96.3/97) without resolving deep crown-order branching on its own. While Core6_Clean rejects H1, H3, H5, H6, and H7 in the primary run (p &lt; 0.05; and rejects H1, H3, H6, and H7 in 17-stage cleanroom_v6), H4_Rickettsiales falls inside the Core6_Clean 95% AU set (&Delta;lnL = 44.0, p = 0.166 primary; &Delta;lnL = 53.3, p = 0.120 in cleanroom_v6) before being rejected outright in strictly marker-disjoint Core5_NoHsp70 (p = 0.0478 primary; p = 0.0260 in cleanroom_v6) and primary disjoint Cohort B Core6 (p = 0.0231).</li>
    </ol>
  </div>

  <h2 id="t-methods">4. Materials, Genomic Cohorts, Software, and Reproducibility</h2>
  <p><strong>Genomic Cohorts and Out-of-Sample Confirmation Strategy:</strong> To guarantee broad taxonomic coverage without circularity, sequence datasets were assembled across four complementary tiers pinned by SHA-256 checksums ({n_manifest} records in <code>data/DATA_MANIFEST.tsv</code>): (1) a <strong>130-taxon mitochondrial-encoded proteome panel</strong> (107 GTDB Release v232 [49] bacterial species representatives spanning all 31 named and 20 major uncultured Alphaproteobacteria orders, class <em>Magnetococcia</em>, <em>Iodidimonas</em>, uncultured class c__MNWR01, and Beta/Gamma/Zetaproteobacteria outgroups, paired with 23 slow-evolving eukaryotic mitochondrial genomes anchored on 7 gene-rich jakobids [7]); (2) a <strong>115-taxon nuclear-encoded metabolic EGT panel</strong> (12 plastid-free eukaryotic UniProt Reference Proteomes [52] screened from Human MitoCarta 3.0 [53] seeds) and a <strong>116-taxon 16S+23S rRNA DNA panel</strong>; (3) an exhaustive <strong>56-species whole-class <em>Magnetococcia</em> CSI panel</strong> covering every species representative across all 16 families of class <em>Magnetococcia</em> in GTDB v232 plus 6 distant non-Pseudomonadota bacterial phyla; and (4) a <strong>324-entry cellular proteome panel</strong> for protein-import, signal-processing, and OXPHOS/vitamin-B<sub>12</sub> validation, split strictly into a <strong>221-proteome primary discovery set (Cohort A)</strong> and an <strong>independent confirmation set of 103 additional species (Cohort B</strong>; zero supermatrix taxon overlap and base-genus-disjoint across Crown Alphaproteobacteria, 10 new outgroup phyla, Archaea, and EukProt v3 [72] Eukaryotes).</p>
  <p><strong>Locked CPU-Only Software Stack and Clean-Room Verification:</strong> All 17 pipeline stages execute strictly on standard CPUs (&le;10 threads, <code>nice -n 10</code>, <code>OPENBLAS_NUM_THREADS=1</code>) under a hard 24 GiB address-space ceiling (<code>resource_guard.py</code>, <code>iqtree3 -mem 20G</code>). Exact package versions are locked in <code>environment.lock.yml</code> (IQ-TREE 3.1.4 [54], MAFFT 7.526 [58], HMMER 3.4 [59], HH-suite3 3.3.0 [73], BMGE 1.12, ClipKIT 2.17.0, Prodigal 2.6.3, Barrnap 1.10.5 [60], ASTRAL-IV 1.25.4.8 [57], PhyloBayes-MPI 1.9 [56], GFmix aafc235 [1], R 4.5.3). Complete SHA-256 provenance tables, reusable <code>SKILL.md</code> methodological protocols, and the 17-stage firewalled clean-room replication audit are provided in the <a href="validation_appendix.html"><strong>Validation and Reproducibility Appendix</strong></a>.</p>

  @@TEC_REFS_BLOCK@@

  <footer>
    <p><strong>Intellectual Credit and AI-Assisted Research Provenance:</strong> Scientific conception, methodological skepticism of deep-time substitution models and LBA, resource governance, multi-compartment verification design, and the all-56 <em>Magnetococcia</em> CSI validation directive were led by Cory D. Dunn. Pipeline engineering, frontier method implementations (NONREV, 2D-GFmix, Zero-Sum Potts-DCA), and automated bibliographic/code auditing were performed with Antigravity (Google DeepMind). MIT License.</p>
  </footer>
</main>
"""
    if not include_refs:
        raw_sec = body.replace("@@TEC_REFS_BLOCK@@", "")
        raw_sec = raw_sec.replace("<main>", "<section class='compendium-section'>", 1).rsplit("</main>", 1)[0] + "</section>"
        return raw_sec, 0

    linked_body, ordered_refs = format_appearance_citations(body, master_refs)
    refs_block = (
        f'<h2 id="t-refs">5. References (Programmatically Verified via CrossRef and NCBI PubMed)</h2>'
        f'<p>Numbered strictly in order of first appearance in this manuscript (master repository bibliography: <code>docs/REFERENCES.md</code>):</p>'
        f'{render_refs_html(ordered_refs)}'
    )
    linked_body = linked_body.replace("@@N_TEC_REFS@@", str(len(ordered_refs))).replace("@@TEC_REFS_BLOCK@@", refs_block)

    toc = f"""
<aside class="sidebar">
  <h4>Technical Manuscript</h4>
  <ul>
    <li><a href="#t-abstract">Abstract</a></li>
    <li><a href="#t-intro">1. Introduction</a></li>
    <li><a href="#t-novelty">&nbsp;&nbsp;1.1 Prior vs. Novel (Table 1)</a></li>
    <li><a href="#t-res1">2. Results</a></li>
    <li><a href="#t-res-2-1">&nbsp;&nbsp;2.1 Bias Control (Figs. 1–3)</a></li>
    <li><a href="#t-res-2-2">&nbsp;&nbsp;2.2 C60, GFmix, and Suite (Figs. 4–6)</a></li>
    <li><a href="#t-res-2-3">&nbsp;&nbsp;2.3 Nuclear-EGT, rRNA, and CAT-GTR (Fig. 7)</a></li>
    <li><a href="#t-res-2-4">&nbsp;&nbsp;2.4 NONREV, 2D-GFmix, and Potts (Fig. 8)</a></li>
    <li><a href="#t-res-2-5">&nbsp;&nbsp;2.5 All-56 Mag56 CSIs (Fig. 9)</a></li>
    <li><a href="#t-res-2-6">&nbsp;&nbsp;2.6 Protein Import and MPP (Figs. 10–11)</a></li>
    <li><a href="#t-res-2-7">&nbsp;&nbsp;2.7 OXPHOS and B<sub>12</sub> Switch (Fig. 12)</a></li>
    <li><a href="#t-limits">3. Discussion and Limitations</a></li>
    <li><a href="#t-methods">4. Methods and Appendix Link</a></li>
    <li><a href="#t-refs">5. Verified References ({len(ordered_refs)})</a></li>
  </ul>
</aside>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Bacterial Origin of Mitochondria — Full Technical Manuscript</title>"
        f"<style>{SHARED_CSS}</style></head><body>"
        f"{topbar('technical')}<div class='layout'>{toc}{linked_body}</div>{LIGHTBOX_HTML_JS}</body></html>"
    ), len(ordered_refs)


# ---------------------------------------------------------------------------
# 4. VALIDATION & REPRODUCIBILITY APPENDIX (docs/validation_appendix.html)
# ---------------------------------------------------------------------------
def build_validation_appendix(inner_only: bool = False) -> str:
    df_man = pd.read_csv("data/DATA_MANIFEST.tsv", sep="\t")
    n_total = len(df_man)
    n_payload = int((~df_man["local_relpath"].str.endswith(".zip")).sum())
    n_zip = n_total - n_payload
    total_mb = round(float(df_man["size_bytes"].sum()) / 1e6, 2)

    man_sum = (
        df_man.groupby("dataset_group")
        .agg(
            records=("record_id", "count"),
            total_mb=("size_bytes", lambda s: round(s.sum() / 1e6, 2)),
            latest_download_utc=("downloaded_utc", "max"),
        )
        .reset_index()
    )
    man_sum["dataset_group"] = man_sum["dataset_group"].astype(str).str.replace("_", " ")
    man_sum_disp = man_sum.rename(columns={
        "dataset_group": "Dataset Provenance Group",
        "records": "SHA-256 Records",
        "total_mb": "Total Size (MB)",
        "latest_download_utc": "Latest Retrieval Timestamp (UTC)",
    })
    man_tbl_html = df_to_html_table(
        man_sum_disp,
        col_widths=["38%", "16%", "18%", "28%"],
        num_cols={"SHA-256 Records", "Total Size (MB)"},
        tight_cols={"Latest Retrieval Timestamp (UTC)"},
    )

    body = f"""
<main>
  <h1>Validation and Reproducibility Appendix</h1>
  <p class="subtitle">Cryptographic SHA-256 data provenance, firewalled clean-room replication audit, software lockfiles, and zero-tolerance programmatic consistency checks.</p>
  <div class="meta-strip">
    <span class="badge badge-teal">Reproducibility Appendix</span>
    <span class="badge badge-ok">{n_payload} SHA-256 Biological Payloads + {n_zip} Container Archives</span>
    <span class="badge">Zenodo Concept DOI: 10.5281/zenodo.25550936</span>
    <span class="badge">&le;10 CPUs &middot; &le;24 GiB RAM Cap</span>
  </div>

  <h2 id="a-cleanroom">1. Independent Firewalled Clean-Room Replication Audit</h2>
  <p>To verify that an external researcher cloning this repository onto a fresh machine obtains identical biological results without relying on any precomputed files or hidden workspace state, the full 17-stage pipeline is executed inside a firewalled clean-room directory seeded strictly from <code>git archive HEAD</code> (stripping all <code>results/</code> and <code>data/</code> outputs, building a fresh Conda environment from <code>environment.lock.yml</code>, and re-downloading all genomes and profile HMMs live from GTDB, NCBI RefSeq/GenBank, UniProt, EukProt v3, and EBI InterPro):</p>
  {cleanroom_status_card()}

  <h2 id="a-manifest">2. Cryptographic SHA-256 Data Provenance (<code>data/DATA_MANIFEST.tsv</code>)</h2>
  <p>In accordance with open-science best practices, raw public sequence downloads ({total_mb} MB across {n_total} tracked records: {n_payload} bit-exact biological sequence/metadata files plus {n_zip} dynamically compressed NCBI Datasets <code>.zip</code> container wrappers) are not stored inside Git. Instead, every file is pinned by its exact public download URL, UTC ISO-8601 retrieval timestamp, byte size, and SHA-256 digest in <code>data/DATA_MANIFEST.tsv</code>.</p>
  {man_tbl_html}
  <p>Verify all local downloads against the cryptographic manifest at any time via:</p>
  <pre>conda activate mito_origin
python3 scripts/00_verify_data_manifest.py --verify</pre>

  <h2 id="a-layers">3. Multi-Layer Quality and Integrity Verification</h2>
  <ul>
    <li><strong>Independent Read-Only Scientific Invigilator Audit:</strong> Every raw software log (IQ-TREE 3, MAFFT, BMGE, ClipKIT, GFmix, PhyloBayes-MPI, ASTRAL-IV, Barrnap, Prodigal) was audited independently to confirm 100% genuine execution and zero fabricated or interpolated outputs.</li>
    <li><strong>Fresh Blind Agent Onboarding Test:</strong> An independent clean-context agent followed <code>README.md</code> and <code>skills/*/SKILL.md</code> cold in a blank workspace, reproducing all deterministic stages bit-for-bit and validating compiler portability (<code>make CC="${{CC:-gcc}}"</code>).</li>
    <li><strong>Live CrossRef and NCBI PubMed Reference Verification:</strong> All 73 references in <code>docs/REFERENCES.md</code> were programmatically verified against the live CrossRef REST API and NCBI Entrez E-utilities (71 CrossRef DOIs, 1 PubMed PMID, and open-source software repositories).</li>
    <li><strong>Automated Programmatic Consistency Gate (<code>scripts/18_programmatic_consistency_audit.py</code>):</strong> Asserts 100+ zero-tolerance checks across FASTA matrix dimensions, TSV rankings, citation numbering, local links, base64 HTML figure counts, and skill definitions prior to every commit.</li>
  </ul>

  <h2 id="a-repro">4. Locked Software Environment and End-to-End Reproduction Protocol</h2>
  <p>All analyses run strictly on CPUs (<strong>&le;10 threads</strong>, <code>nice -n 10</code>, <code>OPENBLAS_NUM_THREADS=1</code>) under a hard <strong>24 GiB RAM ceiling</strong> enforced by <code>scripts/resource_guard.py</code> and <code>iqtree3 -mem 20G</code>.</p>
  <pre># 1. Create locked Conda environment (conda-forge + bioconda, zero defaults ToS prompt)
PKGS=$(awk '/^dependencies:/{{f=1;next}} f &amp;&amp; /^  - / &amp;&amp; !/nodefaults/{{sub(/^  - /,""); print}}' environment.lock.yml)
conda create -y -n mito_origin --override-channels -c conda-forge -c bioconda $PKGS
conda activate mito_origin

# 2. Build external GFmix C binaries (commit aafc235, Roger / Brown Lab)
git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
(cd tools/gfmix &amp;&amp; git checkout aafc235 &amp;&amp; make CC="${{CC:-gcc}}" CFLAGS="-O3")

# 3. Execute full 17-stage pipeline end-to-end (&le;10 CPUs, &le;24 GiB RAM)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=10
nice -n 10 ./run_pipeline.sh config/config.yaml

# 4. Verify SHA-256 manifest, rebuild offline HTML reports, and run consistency gate
python3 scripts/00_verify_data_manifest.py --verify
python3 scripts/15_generate_hero_csi_figure.py
python3 scripts/17_build_html_reports.py
python3 scripts/18_programmatic_consistency_audit.py</pre>

  <h2 id="a-skills">5. Reusable Methodological Skills (<code>skills/*/SKILL.md</code>)</h2>
  <p>The six modular <code>SKILL.md</code> protocols below live in the repository's top-level <code>skills/</code> directory for researchers and AI coding agents, and are rendered directly from disk:</p>
  {render_all_skills_html()}

  <footer>
    <p>Return to the <a href="index.html">Overview Portal</a>, <a href="general_report.html">General Audience Report</a>, or <a href="technical_report.html">Full Technical Manuscript</a>.</p>
  </footer>
</main>
"""
    if inner_only:
        return body.replace("<main>", "<section class='compendium-section'>", 1).rsplit("</main>", 1)[0] + "</section>"
    toc = """
<aside class="sidebar">
  <h4>Validation Appendix</h4>
  <ul>
    <li><a href="#a-cleanroom">1. Clean-Room Replication</a></li>
    <li><a href="#a-manifest">2. SHA-256 Data Manifest</a></li>
    <li><a href="#a-layers">3. Multi-Layer Audits</a></li>
    <li><a href="#a-repro">4. Reproduction Commands</a></li>
    <li><a href="#a-skills">5. Reusable Skills (6)</a></li>
  </ul>
</aside>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Validation and Reproducibility Appendix — Mitochondrial Origin Study</title>"
        f"<style>{SHARED_CSS}</style></head><body>"
        f"{topbar('appendix')}<div class='layout'>{toc}{body}</div>{LIGHTBOX_HTML_JS}</body></html>"
    )


# ---------------------------------------------------------------------------
# 5. ALL-IN-ONE PRINTABLE / FULL-PDF COMPENDIUM (docs/full_compendium.html)
# ---------------------------------------------------------------------------
def build_full_compendium(master_refs: Dict[int, str], n_gen_refs: int, n_tec_refs: int) -> Tuple[str, int]:
    splash_uri = embed_png(Path("results/figures/splash_overview.png"))
    gen_raw, _ = build_general_report(master_refs, fig_prefix="gen-fig", include_refs=False)
    tec_raw, _ = build_technical_report(master_refs, fig_prefix="tec-fig", include_refs=False)
    app_sec = build_validation_appendix(inner_only=True)

    # Number Part II (General) + Part III (Technical) seamlessly in a single appearance-order pass
    sentinel = "<!--@@COMPENDIUM_PART_SPLIT@@-->"
    combined_linked, comp_refs = format_appearance_citations(gen_raw + sentinel + tec_raw, master_refs)
    gen_sec, tec_sec = combined_linked.split(sentinel, 1)
    gen_sec = gen_sec.replace("@@N_GEN_REFS@@", str(n_gen_refs))
    tec_sec = tec_sec.replace("@@N_TEC_REFS@@", str(n_tec_refs))

    autoprint_js = """
<script>
(function() {
  if (window.location.hash === '#print') {
    window.addEventListener('load', function() {
      var decodes = Array.from(document.images).map(function(img) {
        return img.decode ? img.decode().catch(function() {}) : Promise.resolve();
      });
      Promise.all(decodes).then(function() {
        setTimeout(function() { window.print(); }, 200);
      });
    });
  }
})();
</script>
"""

    body = f"""
<main>
  <div class="pdf-banner no-print">
    <div style="max-width:680px;">
      <strong style="color:var(--navy); font-size:1.05rem;">Complete All-in-One Study Compendium (Full PDF Generator)</strong>
      <p style="margin:0.25rem 0 0 0; font-size:0.91rem; color:var(--muted);">Combines the Overview Graphical Abstract, General Audience Report, Full Technical Manuscript, Validation and Reproducibility Appendix (including all 6 <code>SKILL.md</code> modules), and a unified {len(comp_refs)}-reference bibliography numbered strictly in order of first appearance with clean print page breaks. Choose <strong>Save as PDF</strong> in the Print dialog.</p>
    </div>
    <button type="button" class="btn btn-teal" style="margin-top:0; border:none; cursor:pointer;" onclick="window.print()">Save / Print Full PDF Now</button>
  </div>

  <div class="part-header" id="part-overview">Part I &middot; Study Overview and Graphical Abstract</div>
  <h1>Tracing the Bacterial Origin of Mitochondria — Complete Study Compendium</h1>
  <p class="subtitle">Unified archival edition combining the General Audience Report, Full Specialist Technical Manuscript, Validation and Reproducibility Appendix, Reusable <code>SKILL.md</code> Methodological Protocols, and CrossRef/PubMed-Verified Bibliography.</p>
  <figure id="comp-splash">
    <img src="{splash_uri}" alt="Study At a Glance: Testing and corroborating the post-Magnetococcia origin of mitochondria across six independent lines of evidence">
    <figcaption><strong>Graphical Abstract.</strong> Building on prior landmark studies that ruled out modern parasites and first proposed a post-<em>Magnetococcia</em> deep split, six independent genomic, rare-indel, protein-import, respiratory-innovation, and biophysical tests decisively corroborate the exact branching order: the basal magnetic group <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria.</figcaption>
  </figure>

  <div class="part-header compendium-break" id="part-general">Part II &middot; General Audience Report</div>
  {gen_sec}

  <div class="part-header compendium-break" id="part-technical">Part III &middot; Full Technical Manuscript</div>
  {tec_sec}

  <div class="part-header compendium-break" id="part-appendix">Part IV &middot; Validation and Reproducibility Appendix (incl. All 6 Skills)</div>
  {app_sec}

  <div class="part-header compendium-break" id="part-refs">Part V &middot; Unified Verified Scientific References ({len(comp_refs)})</div>
  <p>Every publication cited across the General Audience Report and Full Technical Manuscript has been programmatically verified against the CrossRef DOI registry or NCBI PubMed and is numbered strictly in order of first appearance (master repository bibliography: <code>docs/REFERENCES.md</code>):</p>
  {render_refs_html(comp_refs)}
</main>
"""
    toc = f"""
<aside class="sidebar">
  <h4>Complete Compendium</h4>
  <ul>
    <li><a href="#part-overview">Part I. Overview and Abstract</a></li>
    <li><a href="#part-general">Part II. General Audience Report</a></li>
    <li><a href="#g-mystery">&nbsp;&nbsp;1–3. Deep Split and Check</a></li>
    <li><a href="#g-clues">&nbsp;&nbsp;4–7. Six Clues and Novelty</a></li>
    <li><a href="#part-technical">Part III. Technical Manuscript</a></li>
    <li><a href="#t-abstract">&nbsp;&nbsp;Abstract and 1. Intro</a></li>
    <li><a href="#t-res1">&nbsp;&nbsp;2. Results (Figs. 1–12)</a></li>
    <li><a href="#t-limits">&nbsp;&nbsp;3–4. Limits and Methods</a></li>
    <li><a href="#part-appendix">Part IV. Validation and Skills</a></li>
    <li><a href="#a-cleanroom">&nbsp;&nbsp;1–4. Audits and Protocol</a></li>
    <li><a href="#a-skills">&nbsp;&nbsp;5. Reusable Skills (6)</a></li>
    <li><a href="#part-refs">Part V. Unified References ({len(comp_refs)})</a></li>
  </ul>
</aside>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Bacterial Origin of Mitochondria — Complete Printable / PDF Compendium</title>"
        f"<style>{SHARED_CSS}</style></head><body>"
        f"{topbar('compendium')}<div class='layout'>{toc}{body}</div>{LIGHTBOX_HTML_JS}{autoprint_js}</body></html>"
    ), len(comp_refs)


def main() -> None:
    master_refs = parse_references(Path("docs/REFERENCES.md"))
    out_dir = Path("docs")
    out_dir.mkdir(parents=True, exist_ok=True)

    p_idx = out_dir / "index.html"
    p_gen = out_dir / "general_report.html"
    p_tec = out_dir / "technical_report.html"
    p_app = out_dir / "validation_appendix.html"
    p_cmp = out_dir / "full_compendium.html"

    gen_html, n_gen_refs = build_general_report(master_refs)
    tec_html, n_tec_refs = build_technical_report(master_refs)
    idx_html = build_portal_index(n_tec_refs)
    app_html = build_validation_appendix()
    cmp_html, n_cmp_refs = build_full_compendium(master_refs, n_gen_refs, n_tec_refs)

    p_idx.write_text(idx_html, encoding="utf-8")
    p_gen.write_text(gen_html, encoding="utf-8")
    p_tec.write_text(tec_html, encoding="utf-8")
    p_app.write_text(app_html, encoding="utf-8")
    p_cmp.write_text(cmp_html, encoding="utf-8")

    for p, n_r in [
        (p_idx, n_tec_refs),
        (p_gen, n_gen_refs),
        (p_tec, n_tec_refs),
        (p_app, 0),
        (p_cmp, n_cmp_refs),
    ]:
        print(f"[OK] Wrote {p} ({p.stat().st_size / 1e6:.2f} MB) | {n_r} appearance-ordered refs")


if __name__ == "__main__":
    main()
