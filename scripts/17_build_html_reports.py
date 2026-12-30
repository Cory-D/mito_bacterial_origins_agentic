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
                                     cards, and configurable CPU execution protocol).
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
main h4 {
  font-family: var(--font-sans);
  font-weight: 650;
  color: var(--navy);
  font-size: 1.01rem;
  margin: 1.25rem 0 0.35rem 0;
}
.rom { font-style: normal; }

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
                .str.replace("5-Model Graft Surgery on frozen backbone", "Frozen-Backbone Graft Surgery (3 completed models;", regex=False)
                .str.replace("(10 grafts, GFmix)", "10 grafts, GFmix)", regex=False)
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
                "Fixed-topology <code>Zero-Sum Potts DCA</code> (<code>r = 1.000000, max|diff| = 0.0000</code>), <code>Frozen-Backbone Graft Surgery</code> (3 completed models; <code>1D-GFmix r = 1.000000, max|diff| = 0.127 lnL</code>), all <code>35/35</code> perturbation placements (including <code>G02_soluble &rarr; H2</code> under <code>LG+C20+F+G4</code>), nuclear-EGT constrained <code>H2 #1</code>, all <code>3/3</code> primary Stage-2 <em>Magnetococcia</em> CSIs (<code>52/52</code> complete <em>nad11</em>, <code>0/49</code> <em>rps4</em> ancestral), independent Bayesian <code>PhyloBayes-MPI CAT-GTR+G4</code> (directly recovering exact <code>H2</code> on 38-gene mtDNA in <code>cleanroom_v6</code> at <code>PP = 0.52, maxdiff = 0.39</code> [vs. primary <code>Non-Rickettsiales PP = 0.84</code>] and on importome <code>Core6_Clean</code> at <code>PP = 1.00, meandiff = 0.079</code>), every orthogonal protein-import/processing checkpoint (<code>TimA &rarr; &alpha;-Mic60</code> <code>0/55</code> A and <code>0/18</code> B Mag vs. <code>22/36</code> and <code>17/24</code> Crown Alpha, <code>8/8</code> <em>hemC/D</em> synteny; <code>Core6_Clean</code> <code>H2 #1 ML</code> and <code>100/100</code> C60 in <code>cleanroom_v6</code> [<code>99.9/100</code> primary]; marker-disjoint <code>Core5_NoHsp70</code> unconstrained exact <code>H2</code> at <code>99.5/67</code> in <code>cleanroom_v6</code> [<code>69/48</code> primary] and AU retaining <code>H2</code> at <code>p = 0.304</code> [<code>1.000</code> primary] while rejecting <code>H1</code> [<code>p = 0.0025</code>] and <code>H4</code> [<code>p = 0.0260</code>]; <code>MPP</code> uniting <code>66/66</code> mitochondrial copies with Crown Alpha at <code>96.5/91</code> in <code>cleanroom_v6</code> [<code>96.3/97</code> primary] excluding <code>0/20</code> Mag; disjoint <code>Cohort B</code> retaining <code>H2</code> at <code>p = 0.356</code> in <code>cleanroom_v6</code> [<code>0.568</code> primary]), "
                "and all Stage 16 multi-complex OXPHOS, aerobic secondary-loss control, and vitamin B<sub>12</sub> switch endpoints (<code>16/16</code> 100% exact Cohort A and B prevalence tables; <code>10/11</code> single-gene <code>IQ-TREE 3</code> PMSF <code>LG+C20+F+G4</code> trees confirmed Crown Alpha + Mito including <code>7/7</code> Class I innovations in <code>cleanroom_v6</code>—with <em>SDHAF4</em> rising to <code>67.5/74</code>—and <code>3/4</code> Class II loss controls, <code>0/11</code> Non-Alpha HGT) replicated cleanly from scratch.</p>"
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
    s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
    replacements = [
        (r"\mathbb{I}", "I"),
        (r"\mathbb{E}", "E"),
        (r"\bar{J}", "J&#772;"),
        (r"\frac{1}{2}", "&frac12;"),
        (r"\exp", "exp"),
        (r"\max", "max"),
        (r"\min", "min"),
        (r"\propto", "&prop;"),
        (r"\sum", "&Sigma;"),
        (r"\dots", "&hellip;"),
        (r"\cdot", "&middot;"),
        (r"\times", "&times;"),
        (r"\in", "&isin;"),
        (r"\ge", "&ge;"),
        (r"\le", "&le;"),
        (r"\gg", "&#8811;"),
        (r"\land", "&and;"),
        (r"\chi^2", "&chi;&sup2;"),
        (r"\sigma", "&sigma;"),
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
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", s)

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

  <div class="callout callout-limit">
    <div class="callout-title">Agentic Research and Human-Verification Disclosure</div>
    <p style="margin:0;">Inspired by <a href="https://www.anthropic.com/conjectures" target="_blank" rel="noopener noreferrer">Claude Conjectures</a>, this study is an exploratory, non-peer-reviewed proof-of-principle testing agentic scientific workflows. While evolutionary framing, methodological skepticism, and iterative study direction were guided by Cory D. Dunn, software parameterization, pipeline scripting, literature curation, and analytical execution were performed agentically with Antigravity (Google DeepMind). Not every script, model deployment choice, workflow step, or intermediate outcome was manually inspected by human eyes; verification relied primarily on automated consistency gates, firewalled clean-room re-execution, and independent read-only AI review subagents (<a href="validation_appendix.html">Validation and Reproducibility Appendix</a>).</p>
  </div>

  <div class="portal-grid">
    <div class="portal-card teal-top">
      <div>
        <h2>General Audience Report</h2>
        <p>For readers with a college background and an interest in biology and evolution. Explains in plain English how six independent clues—led by rare genetic scars across all 56 species of the basal magnetic group <em>Magnetococcia</em>, mitochondrial protein-import machinery, and seven derived respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> lifestyle flip—independently corroborate that mitochondria branched immediately after <em>Magnetococcia</em>.</p>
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
    <figcaption><strong>Study At a Glance.</strong> Building on prior landmark studies that ruled out modern parasites and first proposed a post-<em>Magnetococcia</em> deep split, six independent genomic, rare-indel, protein-import, respiratory-innovation, and biophysical tests independently corroborate the branching order: the basal magnetic group <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria. <span class="zoom-hint">[Click figure to enlarge]</span></figcaption>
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
        "At the deep base of the Alphaproteobacteria family tree, the basal magnetic class <em>Magnetococcia</em> branched off first. Six independent genomic, bioenergetic, and biophysical analyses—anchored by three rare multi-letter genetic scars, a two-step protein-import staircase, and seven derived post-<em>Magnetococcia</em> respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> switch—place the ancestor of mitochondria immediately <em>after</em> <em>Magnetococcia</em> split off, and <em>before</em> all modern crown groups diversified.",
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
        "<strong>(A)</strong> A second independent genomic staircase built from bacterial organelle-shaping and protein-import tools across 324 cellular proteomes: the import-motor anchor (<em>TimA</em>) evolved before the basal magnetic class <em>Magnetococcia</em> split off (93% across all 55 annotated <em>Magnetococcia</em> species [97% of high-quality genomes] and 98% of modern Alphaproteobacteria), whereas the internal-membrane organizer (<em>Mic60</em>) is present in <strong>0 of all 55 annotated <em>Magnetococcia</em></strong> yet widespread across crown Alphaproteobacteria (61–71%) and inherited by mitochondria. "
        "<strong>(B)</strong> A six-gene family tree of bacterial-derived protein-import machines (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>) ranks branching right after <em>Magnetococcia</em> #1 after removing four co-cultured bacterial sequences from mixed anaerobic protist transcriptomes, while the signal-trimming scissors enzyme (<em>MPP</em>) independently unites all 66 mitochondrial copies with crown Alphaproteobacteria and excludes all 20 <em>Magnetococcia</em> tested.",
        id_prefix=fig_prefix,
    )
    gf5 = fig_block(
        "gen_fig3_breaking_the_illusion.png", "5",
        "Clues 4 and 5: Drift-Aware Sequence Models and Paired-Site Protein Coevolution (Potts Model)",
        "<strong>(A)</strong> Keeping bacterial families intact and accounting for DNA letter drift over time confirms that deep origins adjacent to <em>Magnetococcia</em> strongly outperform all modern bacterial orders (longer bar = better match to the genetic data). "
        "<strong>(B)</strong> A statistical-physics Potts model that mathematically subtracts all single-letter A+T bias and evaluates only direct paired-site structural coevolution serves as a non-tree filter: it strongly deprioritizes A+T-rich parasites and streamlined marine bacteria (<em>Rickettsiales</em>, <em>Holosporales</em>, and SAR11) below the median and upper tier of free-living crown Alphaproteobacteria. Because pairwise compatibility scores still favor densely sampled crown clades over sparsely sampled deep groups like <em>Magnetococcia</em>, this test is used to deprioritize A+T-rich parasite hypotheses rather than to pinpoint the exact branching order on its own.",
        id_prefix=fig_prefix,
    )
    gf6 = fig_block(
        "gen_fig6_oxphos_and_b12_switch.png", "6",
        "Clue 6: Testing Against Gene Loss via Five Strictly Outgroup-Free Power-Plant Upgrades (of Seven Tested) and an Oxygen-Driven Vitamin B12 Switch",
        "<strong>(A)</strong> Side-by-side comparison of genuine secondary gene loss vs. derived post-<em>Magnetococcia</em> respiratory upgrades across 59 distant outside bacteria, all 55 basal <em>Magnetococcia</em>, and 60 crown Alphaproteobacteria. Classic oxygen-respiration proteins that <em>Magnetococcia</em> genuinely lost (<em>COX2</em>, <em>SDHC</em>, <em>SURF1</em>, left) are common in distant outside bacteria (17–51%). By contrast, five mitochondrial respiration upgrades inherited by human cells (<em>NDUFS1</em> tail, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, <em>HIGD1A</em>, right) are found in <strong>0% of outside bacteria and 0% of all 55 <em>Magnetococcia</em></strong>, yet present in 77–95% of crown Alphaproteobacteria. "
        "<strong>(B)</strong> Independent bacterial lifestyle flip: basal <em>Magnetococcia</em> keep the ancestral oxygen-free vitamin B<sub>12</sub> enzyme (<em>CbiG</em>, 64%), whereas crown Alphaproteobacteria abandoned it (2%) and switched to oxygen-using vitamin B<sub>12</sub> machinery (<em>CobT</em>, <em>CobS</em> [86, 87]) alongside an alphaproteobacterial ATP-synthase brake (subunit &zeta; [88, 89]) and cell-division switch (<em>GcrA</em> [90, 91]) on the same post-<em>Magnetococcia</em> branch.",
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

  <div class="callout callout-limit">
    <div class="callout-title">Agentic Research and Human-Verification Disclosure</div>
    <p style="margin:0;">This report presents an exploratory, non-peer-reviewed proof-of-principle study inspired by <a href="https://www.anthropic.com/conjectures" target="_blank" rel="noopener noreferrer">Claude Conjectures</a> to test agentic scientific research. While the biological questions, evolutionary skepticism, and study design were guided by Cory D. Dunn, computer scripting, software deployment, literature searches, and workflow execution were performed agentically with Antigravity (Google DeepMind). Not every script, model setting, workflow step, or intermediate result was manually inspected by human eyes; quality checks relied primarily on automated consistency audits, independent clean-room computer re-runs, and read-only AI review subagents.</p>
  </div>

  <h2 id="g-mystery">1. Testing a Deep Branching Order at the Base of Alphaproteobacteria</h2>
  <p>Look inside almost any complex living cell—whether in a human brain, an oak leaf, a mushroom, or a pond amoeba—and you will find microscopic power plants called <strong>mitochondria</strong>. Nearly two billion years ago, the ancestor of mitochondria was a free-standing bacterium belonging to the class <strong>Alphaproteobacteria</strong> that entered into a permanent partnership inside an archaeal host cell [5–7].</p>
  <p>For years, early computer trees grouped mitochondria with intracellular parasites such as typhus-causing <em>Rickettsiales</em> [3, 9, 10]. However, landmark studies over the past decade—including work by Joran Martijn, Thijs Ettema, Sergio Mu&ntilde;oz-G&oacute;mez, Andrew Roger, Edward Susko, and colleagues [1, 2]—dismantled that parasite pairing as an artifact of shared A+T-rich DNA drift. Using advanced drift-aware sequence models and noting the distribution of the bacterial membrane-shaping protein Mic60 [1, 67, 69], Mu&ntilde;oz-G&oacute;mez, Roger, and colleagues already proposed that mitochondria branched deep at the base of Alphaproteobacteria, specifically <strong>after</strong> a deeply basal class of free-living aquatic magnetic swimmers called <strong><em>Magnetococcia</em></strong> [18–20] (distinct from younger crown magnetic bacteria such as <em>Magnetospirillum</em>, which belong to the modern order <em>Rhodospirillales</em> and branched off <em>after</em> mitochondria).</p>
  <p>Yet this deep placement remained actively debated: other studies continued placing mitochondria <em>inside</em> modern Alphaproteobacteria (such as marine iodide-oxidizing <em>Iodidimonas</em> [4]), standard sequence models alone often struggle to separate branching <em>before</em> versus immediately <em>after</em> <em>Magnetococcia</em>, and a sharp skeptic could still ask whether missing proteins in <em>Magnetococcia</em> simply reflect secondary gene loss. Here we asked: <strong>can completely independent, non-sequence genetic scars, whole-class protein-import machinery, multi-complex power-plant innovations paired with gene-loss controls, and bias-stripped 3D folding physics rigorously test and corroborate whether <em>Magnetococcia</em> branched first, followed immediately by mitochondria?</strong></p>

  <h2 id="g-answer">2. What We Found: Six Independent Lines of Evidence Corroborate the Post-Magnetococcia Split</h2>
  <p>Testing hundreds of bacterial, archaeal, and complex-cell genomes across six independent lines of evidence strongly corroborates the sequence of early splits proposed by Mu&ntilde;oz-G&oacute;mez, Roger, and colleagues [1] (<strong>Figure 1</strong>):</p>
  <ul>
    <li><strong>Basal <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria.</strong> Rare multi-letter genetic scars checked across all 56 known species of <em>Magnetococcia</em>, mitochondrial protein-import and signal-processing machinery, and seven derived respiratory power-plant upgrades paired with an oxygen-driven vitamin B<sub>12</sub> lifestyle flip all place mitochondria squarely <em>after</em> <em>Magnetococcia</em> diverged, as the sister lineage to all modern crown Alphaproteobacteria.</li>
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
  <p>While single amino acids mutate back and forth constantly over two billion years, cleanly deleting or inserting an entire multi-letter block inside a vital enzyme—without destroying the enzyme—is a rare historical accident that almost never repeats identically by chance. Extending Radhey Gupta's conserved signature insertion/deletion ("scar") framework [14–17], we checked <strong>all 56 known species of <em>Magnetococcia</em></strong> (spanning all 16 families in the global genome catalog [49]) alongside distant outside bacteria, crown Alphaproteobacteria, and mitochondria. Three clear genetic scars emerged across two completely unrelated cellular machines (<strong>Figure 3</strong>):</p>
  <ol>
    <li><strong>A multi-letter block deletion</strong> inside a core respiratory energy protein (<em>nad11</em>), shared by 100% of mitochondria and 99% of crown Alphaproteobacteria—but present in <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
    <li><strong>A 2-amino-acid addition</strong> inside a protein-building ribosome subunit (<em>rps4</em>), shared by 95% of mitochondria and 100% of crown Alphaproteobacteria—but <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
    <li><strong>A 1-amino-acid addition</strong> nearby in the same ribosome subunit, shared by 100% of mitochondria and 99% of crown Alphaproteobacteria—but <strong>0% of all 56 <em>Magnetococcia</em></strong>.</li>
  </ol>
  <p>Because <em>Magnetococcia</em> retain the older, unedited ancestral versions of both genes (matching distant outside bacteria), while mitochondria and crown Alphaproteobacteria share all three new edits, the mitochondrial ancestor must have branched off <strong>after <em>Magnetococcia</em> diverged, and before modern crown Alphaproteobacteria diversified</strong>.</p>
  {gf3}

  <h3>Clue 2: Independent Verification from Mitochondrial Protein-Import and Processing Machinery</h3>
  <p>Because complex cells relocated most mitochondrial genes into the cell nucleus, they evolved molecular gates, pulling motors, and signal-trimming scissors to import over a thousand proteins back into mitochondria [61–64, 70, 78]. Several core parts of this import toolkit were repurposed directly from the bacterial ancestor, providing a completely independent test across 324 cellular genomes—including 103 additional species kept completely separate as an independent confirmation set:</p>
  <ol>
    <li><strong>A second two-step genomic staircase (TimA &rarr; Mic60):</strong> An inner-membrane motor anchor (TimA [64]) was already present <em>before</em> the basal magnetic class <em>Magnetococcia</em> split off (found in 93% of all 55 <em>Magnetococcia</em> species with available annotated proteomes—out of the 56 genome-catalog species clusters, where one unannotated genome was additionally gene-called directly from DNA in Clue 1—including 97% of high-quality <em>Magnetococcia</em> and 98% of crown Alphaproteobacteria inside the exact same chromosomal gene neighborhood). By contrast, the internal-membrane organizer protein Mic60 [65–69] is present in <strong>0 of all 55 annotated species of basal <em>Magnetococcia</em></strong>—yet appears in 61–71% of crown Alphaproteobacteria locked inside their heme-making gene cluster, and was inherited directly by mitochondria (<strong>Figure 4A</strong>).</li>
    <li><strong>A six-gene protein-import family tree (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>):</strong> Combining these six bacterial-derived import genes—spanning the outer-membrane barrel pore (<em>Sam50</em> [61, 62]), inner-membrane protein inserter (<em>Oxa1</em> [78]), motor anchor (<em>Tim44</em> [64]), motor activator (<em>Pam18</em> [64]), nucleotide-exchange helper (<em>Mge1</em>), and ATP-driven pulling chaperone (<em>mtHsp70</em> [63])—confirms that complex cells kept genuine bacterial mitochondrial chaperones without swapping in cytosolic copies (zero bacterial copies appear in the mitochondria-free protist <em>Monocercomonoides</em> [71]). While canonical reference genomes come from pure single-species cultures, a few free-living anaerobic protists included for deep evolutionary breadth (<em>Anaeramoeba ignava</em> and <em>Nutomonas longa</em>) cannot be grown alone and are cultured alongside live bacterial prey or symbionts; once four co-cultured bacterial sequences from those mixed RNA-seq transcriptomes were caught and removed, the six-gene import tree ranked branching <strong>immediately after <em>Magnetococcia</em> as #1</strong>. Because one of those six genes (<em>mtHsp70</em>) is also part of the 15-gene nuclear-DNA test described in Clue 3 below, we repeated the analysis using only the five completely non-overlapping import genes (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, and <em>Mge1</em>)—and it still gave the exact same #1 winner right after <em>Magnetococcia</em> (<strong>Figure 4B</strong>).</li>
    <li><strong>Signal-trimming scissors (MPP) exclude all <em>Magnetococcia</em>:</strong> The enzyme that snips delivery tags off incoming mitochondrial proteins [70] is found in 0 of 31 Archaea, confirming its bacterial origin. On its own family tree, all 66 mitochondrial copies unite exclusively with crown Alphaproteobacteria while excluding all 20 <em>Magnetococcia</em> tested.</li>
  </ol>
  {gf4}

  <h3>Clue 3: Mitochondrial Genes Preserved Safely in the Cell's Nucleus</h3>
  <p>Early in the history of complex cells, hundreds of bacterial genes moved out of the mitochondrion into the host cell's <strong>nucleus</strong> [11, 53]. Because nuclear DNA kept a balanced mix of A, T, G, and C letters, those relocated mitochondrial proteins escaped mitochondrial A+T drift. When we screened 12 diverse plastid-free complex organisms (retaining 10 species—including humans, fungi, amoebae, and single-celled protists—with broad coverage across 15 relocated water-soluble proteins, using <em>zero</em> mitochondrial DNA), branching <strong>immediately after <em>Magnetococcia</em> ranked #1</strong> among all candidate origins.</p>

  <h3>Clue 4: Water-Soluble Mitochondrial Proteins and Drift-Aware Models</h3>
  <p>Returning to mitochondrial DNA itself, we found a sharp physical divide between two classes of genes. Thirteen genes build <strong>oily membrane proteins</strong> embedded inside fatty membranes, severely restricting which amino acids they can use, whereas 25 genes build ordinary <strong>water-soluble proteins</strong>. Simply setting aside the 13 oily membrane proteins and building an unconstrained tree from the 25 water-soluble proteins alone caused mitochondria to jump directly to the branch <strong>immediately after <em>Magnetococcia</em></strong>. Likewise, keeping bacterial families intact and using branch-drift models developed by Andrew Roger and colleagues [1, 77] confirmed that deep placements around <em>Magnetococcia</em> strongly beat every modern bacterial order (<strong>Figure 5A</strong>).</p>

  <h3>Clue 5: Paired-Site Protein Coevolution (The Potts Model)</h3>
  <p>Standard evolutionary software compares proteins one position at a time, treating each amino acid as if it evolved independently—so when mitochondria and parasitic bacteria independently drift toward A+T-rich DNA, single-site models can be pulled into grouping them together. In reality, proteins evolve as folded 3D structures in which physically coupled amino-acid positions are evolutionarily linked: a change at one site creates selective pressure for a compensating change at its partner site so the structure keeps working.</p>
  <div class="callout callout-ok">
    <div class="callout-title">A Non-Tree Filter That Deprioritizes Competing A+T-Rich Hypotheses</div>
    <p>A <strong>Potts model</strong> from statistical physics [34–36] is currently one of the strongest mathematical frameworks for separating true direct pairwise structural couplings from single-site letter frequencies. We estimated these direct bacterial couplings strictly from bacterial proteins (without showing the model mitochondria during training) and applied a transformation that <strong>mathematically subtracts 100% of single-letter A+T bias</strong>. When mitochondria were scored against each bacterial group using only these bias-stripped paired-site couplings, <strong>all three A+T-rich candidate groups—<em>Rickettsiales</em> parasites, <em>Holosporales</em> amoeba symbionts, and SAR11 marine bacteria—dropped well below free-living Alphaproteobacteria</strong> (<strong>Figure 5B</strong>). Importantly, this Potts analysis does not pinpoint the exact post-<em>Magnetococcia</em> branch on its own—because pairwise coupling scores still favor densely sampled modern crown groups over sparsely sampled basal lineages like <em>Magnetococcia</em>—but it provides an independent, tree-free filter that helps deprioritize the classic A+T-rich parasite hypotheses.</p>
  </div>
  {gf5}

  <h3>Clue 6: Testing Against Gene Loss — Seven Post-<em>Magnetococcia</em> Power-Plant Upgrades and an Oxygen-Driven Vitamin B<sub>12</sub> Flip</h3>
  <p>Whenever a protein like Mic60 is missing from basal <em>Magnetococcia</em> yet shared by mitochondria and crown Alphaproteobacteria, a careful skeptic should ask: <em>could Magnetococcia simply have lost that gene after adapting to low-oxygen sediments?</em> To test this head-on across all 324 cellular genomes, we paired classic oxygen-respiration proteins that <em>Magnetococcia</em> genuinely lost against seven derived mitochondrial respiratory upgrades [79–85] and an independent bacterial vitamin B<sub>12</sub> lifestyle switch [86–91] (<strong>Figure 6</strong>):</p>
  <ol>
    <li><strong>What genuine gene loss looks like (the control group):</strong> Four classical oxygen-respiration components (<em>COX2</em>, <em>COX11</em>, <em>SURF1</em>, and <em>SDHC</em>) are absent in high-quality <em>Magnetococcia</em> (0 of 34 high-quality species) yet abundant in crown Alphaproteobacteria (79–100%) and inherited by mitochondria. Crucially, however, these genes are <strong>widely present across distant outside bacteria (10–55%)</strong>—showing they are ancient bacterial genes that low-oxygen <em>Magnetococcia</em> genuinely lost.</li>
    <li><strong>What derived post-<em>Magnetococcia</em> upgrades look like:</strong> By sharp contrast, <strong>seven additional mitochondrial respiration and assembly upgrades</strong> spanning Complexes I, II, III–IV, V, and coenzyme Q<sub>10</sub> (<em>NDUFS1</em> tail, <em>NDUFA12</em>, <em>NDUFS4</em> [79, 80], <em>ATP12</em> [81], <em>HIGD1A</em> [82, 83], <em>COQ9</em> [84], and <em>SDHAF4</em> [85]) are present in <strong>0 of all 55 <em>Magnetococcia</em></strong>, <strong>0 of 31 Archaea</strong>, and <strong>0 of 1 mitochondria-free protist</strong> (<em>Monocercomonoides</em>)—and five of the seven are completely absent from <strong>all 59 distant outside bacteria (0/59)</strong> (with the other two appearing in just 1 of 59 via bacterial gene transfer), yet present in 71–100% of crown Alphaproteobacteria and 17–31 major eukaryotic phyla and supergroup lineages. Explaining all seven upgrades plus Mic60 via secondary loss would require evolving an entire suite of eight new proteins right before <em>Magnetococcia</em> split off and synchronously deleting 100% of them in the <em>Magnetococcia</em> ancestor without leaving a single trace in 55 genomes.</li>
    <li><strong>An independent oxygen-driven vitamin B<sub>12</sub> lifestyle flip:</strong> Even without looking at mitochondria at all, bacterial vitamin B<sub>12</sub> metabolism shows the exact direction of the evolutionary transition [86, 87]. Basal <em>Magnetococcia</em> retain the ancient, <strong>oxygen-free vitamin B<sub>12</sub> enzyme</strong> (<em>CbiG</em>: 64% of <em>Magnetococcia</em> and 22% of outside bacteria), whereas crown Alphaproteobacteria abandoned it (2%) and simultaneously switched to <strong>oxygen-using vitamin B<sub>12</sub> enzymes</strong> (<em>CobT</em> and <em>CobS</em> [86, 87]: 0 of 55 <em>Magnetococcia</em> vs. 83–92% of crown Alphaproteobacteria) while gaining an alphaproteobacterial ATP-synthase brake (subunit &zeta; [88, 89]) and cell-division switch (<em>GcrA</em> [90, 91]).</li>
  </ol>
  {gf6}

  <h2 id="g-ecology">5. What Was This Ancestor Like?</h2>
  <p>Pinpointing the mitochondrial ancestor between basal <em>Magnetococcia</em> and crown Alphaproteobacteria—right after the oxygen-driven switch from low-oxygen vitamin B<sub>12</sub> synthesis to full aerobic respiration and multi-complex power-plant upgrades—offers a remarkably vivid picture of its lifestyle. Living <em>Magnetococcia</em> are free-living aquatic microbes thriving along low-oxygen boundaries [18–20], whereas obligate intracellular parasitism evolved later inside specialized modern branches. Together with the ancestral crista-shaping, protein-import, and upgraded oxygen-respiration toolkit shared with crown Alphaproteobacteria, this branching order supports a <strong>free-living, oxygen-adapted aquatic bacterium</strong> that had already upgraded its respiratory chain for oxic waters before entering the partnership that gave rise to complex cells.</p>

  <h2 id="g-novelty">6. Standing on Shoulders: What Was Known Before vs. What Is New Here</h2>
  <p>Science builds cumulatively: earlier teams not only ruled out modern parasites, characterized individual alphaproteobacterial respiratory and cell-cycle proteins, and discovered bacterial Mic60, but already proposed the post-<em>Magnetococcia</em> placement. To keep intellectual credit crystal clear, here is how prior discoveries compare with the new independent lines of evidence contributed here:</p>

  <div class="compare-grid">
    <div class="compare-box prior">
      <h3>Established by Prior Researchers</h3>
      <ul>
        <li><strong>Ruling out <em>Rickettsiales</em> and proposing the post-<em>Magnetococcia</em> split:</strong> Joran Martijn, Thijs Ettema, and colleagues [2] showed that <em>Rickettsiales</em> attraction is an A+T drift artifact and placed mitochondria outside all sampled crown Alphaproteobacteria (without <em>Magnetococcia</em> sampled as an ingroup), and Sergio Mu&ntilde;oz-G&oacute;mez, Edward Susko, Andrew Roger, and colleagues [1, 77] developed drift-aware MAM60 + GFmix models across mitochondrial and nuclear marker sets that already favored mitochondria as sister to core Alphaproteobacteria to the exclusion of <em>Magnetococcia</em>.</li>
        <li><strong>Bacterial Mic60, import precursors, and respiratory/cobalamin biochemistry:</strong> Sergio Mu&ntilde;oz-G&oacute;mez, Hassan Hashimi, Martijn Huynen, Trevor Lithgow, Pavel Dolezal, and colleagues characterized bacterial Sam50, Oxa1/YidC, TimA/TimB, Mic60, MPP, and Complex I supernumerary subunits [61–70, 78–80] (with Mu&ntilde;oz-G&oacute;mez et al. [1, 67, 69] already noting Mic60's absence in sampled <em>Magnetococcia</em>), alongside prior biochemical discoveries of ATP12, Rcf1/HIGD1A, COQ9, SDHAF4, aerobic CobNST vs. anaerobic CbiG vitamin B<sub>12</sub> synthesis, alphaproteobacterial ATP-synthase inhibitor &zeta;, and cell-cycle regulator GcrA [81–91].</li>
        <li><strong>Foundational genomes and toolkits:</strong> Franz Lang and colleagues identified gene-rich jakobid mitochondria [7]; Radhey Gupta pioneered conserved insertion/deletion ("scar") mapping in bacteria [14–17]; and Martin Weigt, Faruck Morcos, and Magnus Ekeberg developed 3D pairwise protein-coevolution physics [34–36].</li>
      </ul>
    </div>
    <div class="compare-box novel">
      <h3>Potentially Novel in This Study</h3>
      <ul>
        <li><strong>Model-free rare genetic scars across all 56 <em>Magnetococcia</em>:</strong> Discovering and validating three post-<em>Magnetococcia</em> multi-letter genetic scars (<em>nad11</em> and <em>rps4</em>) across <em>every</em> known species of basal <em>Magnetococcia</em> (56 genomes, 16 families) and distant phyla, independently resolving the post-<em>Magnetococcia</em> split without relying on sequence substitution models.</li>
        <li><strong>Exhaustive 324-genome protein-import and MPP corroboration:</strong> Auditing all 55 annotated species of basal <em>Magnetococcia</em> with sensitive profile-profile searches and chromosomal gene-neighborhood synteny (confirming 0/55 carry Mic60), showing MPP signal-peptidase exclusion of all 20 <em>Magnetococcia</em> tested, catching and removing co-cultured bacterial sequences from mixed anaerobic protist transcriptomes in the six-gene import tree, and replicating every checkpoint on 103 held-out species.</li>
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
      <li><strong>Letter-by-letter mitochondrial DNA trees alone still leave a close race around <em>Magnetococcia</em>:</strong> On standard mitochondrial DNA alignments alone, drift-aware sequence models still score branching just before <em>Magnetococcia</em> and immediately after <em>Magnetococcia</em> relatively close together—which is why the three all-56 <em>Magnetococcia</em> genetic scars, the independent protein-import machinery (TimA &rarr; Mic60, six-gene import tree, and MPP), and the seven multi-complex respiratory upgrades paired with gene-loss controls and the vitamin B<sub>12</sub> lifestyle flip are crucial for resolving the branching order.</li>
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
    <p><strong>Credits, Open Science, and Agentic Caveat:</strong> Scientific direction, evolutionary skepticism, multi-compartment verification design, and the whole-class <em>Magnetococcia</em> validation directive were led by Cory D. Dunn. Computational pipeline engineering, statistical-physics implementations, and programmatic verification were executed agentically with Antigravity (Google DeepMind). Because this is an exploratory proof-of-principle study, not every script, software parameter choice, workflow step, or intermediate outcome was manually verified by human eyes, and the work has not undergone formal peer review. Released under the MIT License.</p>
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
    df_f2 = pd.read_csv("results/frontier/frontier2_2d_gfmix_comparison.tsv", sep="\t")
    df_potts_clade = pd.read_csv("results/frontier/frontier3_potts_epistasis_by_clade.tsv", sep="\t")
    df_sat_pairs = pd.read_csv("results/diagnostics/saturation_pairs.tsv.gz", sep="\t")
    df_man = pd.read_csv("data/DATA_MANIFEST.tsv", sep="\t")
    n_manifest = len(df_man)

    # Programmatically derive exact prose & caption quantities directly from TSVs (zero memory drift)
    _hyp_ix = df_hyp.set_index("hypothesis")
    ta_h4_c60_dl = f"{float(_hyp_ix.loc['H4_Sister_Rickettsiales', 'deltaL']):,.1f}"
    ta_h8_c60_dl = f"{float(_hyp_ix.loc['H8_Sister_Iodidimonas', 'deltaL']):,.1f}"
    ta_h8_gf_dl = f"{float(_hyp_ix.loc['H8_Sister_Iodidimonas', 'gfmix_deltaL']):,.1f}"

    _tb_ix = df_tb_hyp.set_index("hypothesis")
    tb_h4_h2_gf = f"{float(_tb_ix.loc['H4_Sister_Rickettsiales', 'gfmix_deltaL']) - float(_tb_ix.loc['H2_Post_Magnetococcia', 'gfmix_deltaL']):+.1f}"
    tb_h4_h2_c60 = f"{float(_tb_ix.loc['H4_Sister_Rickettsiales', 'deltaL']) - float(_tb_ix.loc['H2_Post_Magnetococcia', 'deltaL']):+.1f}"
    tb_h8_h2_c60 = f"{float(_tb_ix.loc['H8_Sister_Iodidimonas', 'deltaL']) - float(_tb_ix.loc['H2_Post_Magnetococcia', 'deltaL']):+.1f}"
    tb_h8_h2_gf = f"{float(_tb_ix.loc['H8_Sister_Iodidimonas', 'gfmix_deltaL']) - float(_tb_ix.loc['H2_Post_Magnetococcia', 'gfmix_deltaL']):+.1f}"

    _tc_ix = df_tc_hyp.set_index("hypothesis")
    tc_h3_dl = f"{float(_tc_ix.loc['H3_Sister_Magnetococcia', 'deltaL']):.1f}"
    tc_h1_dl = f"{float(_tc_ix.loc['H1_Sister_All_Alpha_incl_Mag', 'deltaL']):.1f}"
    tc_h4_dl = f"{float(_tc_ix.loc['H4_Sister_Rickettsiales', 'deltaL']):.1f}"
    tc_h2_dl = f"{float(_tc_ix.loc['H2_Post_Magnetococcia', 'deltaL']):.1f}"
    tc_h5_dl = f"{float(_tc_ix.loc['H5_Sister_Pelagibacterales', 'deltaL']):.1f}"
    tc_h8_dl = f"{float(_tc_ix.loc['H8_Sister_Iodidimonas', 'deltaL']):.1f}"

    _hyd_vs_0d = df_f2["1D_Hydro_Tilt"] - df_f2["0D_Stationary"]
    _gc_vs_0d = df_f2["1D_GC_Tilt"] - df_f2["0D_Stationary"]
    f2_gc_gain_min = f"{abs(float(_gc_vs_0d.min())):,.0f}"
    f2_gc_gain_max = f"{abs(float(_gc_vs_0d.max())):,.0f}"
    f2_hyd_pen_min = f"{abs(float(_hyd_vs_0d.max())):,.0f}"
    f2_hyd_pen_max = f"{abs(float(_hyd_vs_0d.min())):,.0f}"

    _potts_ix = df_potts_clade.set_index("clade")
    potts_mag_score = f"{float(_potts_ix.loc['Magnetococcia', 'mean_chimeric_potts_compatibility']):.3f}"
    n_sat_pairs = len(df_sat_pairs)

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

    def _fmt_s1_pattern(row: pd.Series) -> str:
        pm = float(row["pres_mito"])
        pmag = float(row["pres_magneto"])
        pout = float(row["pres_outgroup"])
        if abs(pmag - pout) < abs(pmag - pm):
            return "Stage 2 (H2): Shared Mito + Crown Alpha vs (Magnetococcia + Outgroup)"
        return "Stage 1 (Pre-Mag): Shared (Mito + Crown Alpha + Magnetococcia) vs Outgroup"

    df_csi_s1_disp = pd.DataFrame({
        "Gene": df_csi_s1["marker"],
        "1-Idx Cols": [f"{int(a)}–{int(b)}" for a, b in zip(df_csi_s1["col_start"], df_csi_s1["col_end"])],
        "Len (aa)": df_csi_s1["indel_len_aa"].astype(int),
        "Mito": df_csi_s1["pres_mito"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Crown Alpha": df_csi_s1["pres_alpha"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Magneto.": df_csi_s1["pres_magneto"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Ricketts.": df_csi_s1["pres_rickettsiales"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Outgroup": df_csi_s1["pres_outgroup"].map(lambda x: f"{100.0*float(x):.1f}%"),
        "Cladistic Pattern": [
            _fmt_s1_pattern(r) for _, r in df_csi_s1.iterrows()
        ],
    })
    tbl7_html = df_to_html_table(
        df_csi_s1_disp,
        col_widths=["8%", "11%", "7%", "8%", "9%", "8%", "8%", "8%", "33%"],
        num_cols={"Len (aa)", "Mito", "Crown Alpha", "Magneto.", "Ricketts.", "Outgroup"},
        tight_cols={"Gene", "1-Idx Cols"},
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
        "D2_mtHsp70_Zero_Swapping": "mtHsp70 Paralog Purity",
        "D2_mtHsp70_Paralog_Purity": "mtHsp70 Paralog Purity",
        "D3_Core6_H2_AU_Topology": "Core6 Import AU Test",
        "D3_Core6_Topology_AU": "Core6 Import AU Test",
        "D4_MPP_M16AB_Bacterial_Origin": "MPP (M16AB) Bacterial Origin",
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
        "Class_III_H2_Ecological_Switch": "Class III (B12 / Ecol)",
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
        "WEAK_OR_UNRESOLVED": "Weak single-gene resolution",
        "WEAK_SINGLE_GENE_RESOLUTION": "Weak single-gene resolution",
    }
    df_ox_tree_disp = pd.DataFrame({
        "Pfam": df_ox_tree["pfam_acc"],
        "Marker": df_ox_tree["short_name"].astype(str).str.replace("_", " "),
        "Trim": df_ox_tree["trim_tool"],
        "Cols": df_ox_tree["aln_cols"].astype(int),
        "Tips": df_ox_tree["n_tips"].astype(int),
        "PureEuk (aLRT/UFB)": df_ox_tree["pure_euk_alrt_ufboot"],
        "Crown+Mito (aLRT/UFB)": [
            "100% (0 Out)" if pd.isna(v) else str(v)
            for v in df_ox_tree["alpha_mito_union_alrt_ufboot"]
        ],
        "Unrooted Bipartition Evidence": df_ox_tree["key_tree_evidence"],
        "Verdict": df_ox_tree["tree_verdict"].map(lambda s: verdict_map.get(str(s), str(s).replace("_", " "))),
    })
    tbl13_html = df_to_html_table(
        df_ox_tree_disp,
        col_widths=["7%", "10.5%", "6.5%", "5%", "4.5%", "10.5%", "11%", "25.5%", "19.5%"],
        num_cols={"Cols", "Tips"},
        tight_cols={"Pfam", "Trim", "PureEuk (aLRT/UFB)", "Crown+Mito (aLRT/UFB)"},
    )

    # Strictly numbered 1..12 in exact sequential order of appearance in Results 2.1..2.7
    figs = {
        1: fig_block(
            "fig1_compositional_landscape.png", "1",
            "Compositional Non-Stationarity Across the 130-Taxon Mitochondrial and Bacterial Proteome Panel",
            "Evaluating whether lineage-specific AT/GC mutational drift violates the stationarity assumption of standard substitution models across 38 mitochondrial-encoded proteins (10,955 BMGE-trimmed amino-acid sites). "
            "<strong>(A)</strong> Principal component analysis (PCA) of 20-amino-acid frequencies across 130 taxa. PC1 captures 70.2% of compositional variance along the GC-to-AT codon-bias axis, separating GC-balanced free-living crown Alphaproteobacteria (navy) and basal <em>Magnetococcia</em> (sage squares) on the left from AT-rich mitochondria (crimson/rose diamonds) and AT-rich crown orders (<em>Rickettsiales</em>, <em>Pelagibacterales</em>/HIMB59, and <em>Holosporales</em>, amber circles) on the right. A newly cataloged GC-neutral <em>Rickettsiales</em> representative (uncultured GTDB family JABCZZ01, 51.8% genomic GC, circled in teal) clusters with free-living bacteria rather than with its own AT-rich order. "
            "<strong>(B)</strong> Clade-level distributions of the GARP/FYMINK ratio—the sum of residues encoded by GC-rich codons (Gly, Ala, Arg, Pro) divided by those encoded by AT-rich codons (Phe, Tyr, Met, Ile, Asn, Lys), where 1.0 (vertical dashed line) denotes balanced composition. Overall, 112 of 130 taxa (86.2%) fail a &chi;&sup2; test of compositional homogeneity (<em>p</em> &lt; 0.001), reflecting strong convergent AT/FYMINK enrichment between mitochondria (0.528–0.689) and AT-rich crown bacteria (0.697–0.781).",
            id_prefix=fig_prefix,
        ),
        2: fig_block(
            "fig2_gene_biophysics_and_qc.png", "2",
            "Biophysical Partitioning of the 38 Retained Mitochondrial-Encoded Markers Into Water-Soluble and Transmembrane Subunits",
            "Membrane-embedded respiratory subunits experience strong hydrophobic amino-acid restrictions in lipid bilayers that compound AT-driven convergence (Ile, Phe, Met, and Tyr are both hydrophobic and AT-encoded). "
            "<strong>(A)</strong> Per-gene GARP/FYMINK compositional shift (mean free-living crown Alphaproteobacteria ratio minus mean mitochondrial ratio; larger bars denote stronger AT-driven divergence in mitochondria) across all 38 retained loci, colored by biophysical class: water-soluble ribosomal subunits (navy), water-soluble respiratory subunits (teal), water-soluble RNA polymerase <em>rpoB/rpoC</em> (mid-blue), and hydrophobic transmembrane oxidative-phosphorylation subunits (crimson). "
            "<strong>(B)</strong> Trimmed alignment length (amino acids) plotted against mean mitochondrial GARP/FYMINK ratio per gene. Nearly all 13 hydrophobic transmembrane subunits (crimson circles, including <em>nad2</em>, <em>nad4</em>, <em>nad5</em>, <em>cob</em>, and <em>cox1</em>) cluster at low GARP/FYMINK values; analyzing the 25 water-soluble markers alone (7,257 amino acids; perturbation G02_soluble) removes this membrane confounding and shifts unconstrained LG+C20+F+G4 PMSF inference directly to the post-<em>Magnetococcia</em> stem (H2).",
            id_prefix=fig_prefix,
        ),
        3: fig_block(
            "fig6_best_phylogeny_cladogram.png", "3",
            "Compositional Sorting Failure of Unconstrained Stationary Profile-Mixture Phylogenetics (LG+C60+F+G4 PMSF)",
            "Including both AT-rich (30–35% GC) and GC-neutral (51.8% GC) members of <em>Rickettsiales</em> provides a direct internal diagnostic test of stationary site-heterogeneous substitution models. "
            "Collapsed-clade summary phylogram (schematic internal vertical backbone with collapsed clade tip extensions scaled to empirical root-to-tip mean patristic distances in substitutions per site) from the two-round iterative LG+C60+F+G4 PMSF maximum-likelihood tree (M2b), partitioning all 130 taxa cleanly into mutually exclusive clades annotated with taxon counts (<em>n</em>, summing to 130) and mean genomic GC% (or GARP/FYMINK for organellar proteomes). Rather than recovering <em>Rickettsiales</em> as a monophyletic order, stationary LG+C60 splits the order in two strictly by base composition—grouping AT-rich jakobid and non-jakobid mitochondria (crimson/rose) exclusively with the five AT-rich <em>Rickettsiales</em> (Split #2, amber, 32.6% mean GC, 98.9% SH-aLRT / 99% UFBoot) while placing the GC-neutral <em>Rickettsiales</em> lineage (Split #1, family JABCZZ01, teal circle, 51.8% GC) as sister to free-living <em>Acetobacterales</em> (47.4% mean GC; 53.2% pooled across <em>Acetobacterales</em> + <em>Rhodospirillales</em>).",
            id_prefix=fig_prefix,
        ),
        4: fig_block(
            "fig3_hypothesis_tests_stationary_vs_gfmix.png", "4",
            "Constrained Monophyletic-Order Topology Tests (H1–H10) Under Stationary LG+C60+F+G4 and Branch-Heterogeneous 1D-GFmix",
            "Candidate mitochondrial origins compared across topologies that enforce established bacterial order monophyly (H1–H10), plotting the log-likelihood penalty &Delta;lnL (&ge; 0) relative to the unconstrained split-order H0 tree (shorter bar indicates better model fit; &Delta;lnL = 0 at the left axis). "
            f"<strong>(A)</strong> Under stationary LG+C60+F+G4 (10,000-replicate RELL approximately unbiased [AU] test), monophyletic <em>Rickettsiales</em> sisterhood (H4, &Delta;lnL = {ta_h4_c60_dl}, <em>p</em>-AU = 5.7 &times; 10<sup>&minus;49</sup>) and <em>Iodidimonas</em> sisterhood (H8, &Delta;lnL = {ta_h8_c60_dl}, <em>p</em>-AU = 4.9 &times; 10<sup>&minus;44</sup>) are strongly rejected (crimson bars, * <em>p</em> &lt; 0.05), whereas deep placements adjacent to <em>Magnetococcia</em> (pre-<em>Magnetococcia</em> H1 and post-<em>Magnetococcia</em> H2, teal) incur the smallest log-likelihood penalties among all monophyletic-order topologies. "
            "<strong>(B)</strong> Under branch-heterogeneous C60+F+G4+GFmix (1D-GFmix, tilting C60 site profiles along each branch's empirical GARP/FYMINK shift), deep basal placements H1 (&Delta;lnL = 704.7) and H2 (&Delta;lnL = 820.5) outperform monophyletic <em>Rickettsiales</em> (H4) by +814.2 to +930.0 lnL and <em>Iodidimonas</em> (H8) by +1,280.8 to +1,396.6 lnL, leaving H1 and H2 closely poised on the short basal stem.",
            id_prefix=fig_prefix,
        ),
        5: fig_block(
            "fig4_saturation_and_simulations.png", "5",
            "Deep-Time Substitution Saturation Diagnostics and Stationary Parametric AliSim Benchmark",
            "Separating classic branch-length long-branch attraction (LBA) under mutational saturation from non-stationary AT compositional convergence across the 130-taxon panel. "
            f"<strong>(A)</strong> Uncorrected pairwise amino-acid <em>p</em>-distance (fraction of differing sites) plotted against model-corrected LG+C60+F+G4 patristic distance across all {n_sat_pairs:,} taxon pairs sharing &ge;500 non-gap sites. Whereas recent divergences track the 1:1 dashed line, mitochondria-to-bacteria comparisons (crimson and amber) plateau at 60–75% observed difference across true evolutionary distances of 3–6 substitutions per site. "
            "<strong>(B)</strong> Parametric AliSim benchmark simulating alignments (<em>n</em> = 3 replicates per topology for H1 and H4, preserving empirical 130-taxon branch lengths and gap masks) under a strictly stationary LG+C60+F+G4 process without lineage-specific AT drift. When the true topology is H4 (nested in <em>Rickettsiales</em>), site-homogeneous LG+F+G4 (grey) recovers 0% (0/3) due to classic branch-length LBA toward the outgroup stem, whereas site-heterogeneous LG+C60+F+G4 (teal) recovers 100% (3/3). Conversely, when the true topology is H1 (deep stem), stationary C60 never groups mitochondria with <em>Rickettsiales</em> (0/3; 2/3 exact H1 and 1/3 adjacent <em>Magnetococcia</em>), confirming that empirical <em>Rickettsiales</em> attraction arises from non-stationary AT drift rather than unequal branch lengths alone.",
            id_prefix=fig_prefix,
        ),
        6: fig_block(
            "fig5_perturbation_stability_matrix.png", "6",
            "Multi-Axis Model and Data-Perturbation Sensitivity Matrix Across the Mitochondrial-Encoded Proteome",
            "Branch support (%) and inferred mitochondrial sister clade across 6 flagship substitution models (M1–M4) and 29 systematic perturbations spanning biophysical compartments, clade/outgroup jackknifes, random 50% taxon subsamples, progressive site-stripping, and 4-state SR4 recoding (vertical dashed line marks 95% support; bar color indicates inferred sister placement). "
            "Isolating the 25 water-soluble mitochondrial proteins (row G02_soluble, teal) shifts unconstrained LG+C20+F+G4 PMSF directly to the post-<em>Magnetococcia</em> stem (H2, 89.0% SH-aLRT); removing <em>Rickettsiales</em> (P01, amber) causes stationary profile-mixture inference to jump immediately to the next-most-AT-rich bacterial lineage (<em>Pelagibacterales</em>/SAR11, 100% SH-aLRT); and heterotachy mixture modeling (M3 GHOST), removal of the top 20–40% compositionally biased sites (C02–C04), and 4-state SR4 recoding (C07, mid-blue) all disrupt <em>Rickettsiales</em> grouping.",
            id_prefix=fig_prefix,
        ),
        7: fig_block(
            "fig8_phase2_pressure_tests.png", "7",
            "Cross-Compartment Topology Tests Across Frozen-Backbone Graft Surgery, Nuclear-Relocated Metabolic Enzymes, and 16S+23S rRNA",
            "Evaluating candidate mitochondrial placements outside mitochondrial-encoded proteins and testing the dependence of post-hoc compositional rescoring on backbone topology (&Delta;lnL &ge; 0 log-likelihood penalty relative to each dataset's unconstrained reference; shorter bar indicates better model fit). "
            "<strong>(A)</strong> Frozen-backbone mtDNA graft surgery: holding the split-<em>Rickettsiales</em> stationary M2b bacterial backbone fixed and re-grafting the mitochondrial clade onto edges G1–G10 under LG+C60+F+G4 (navy), 3D structural exposure mixture EX_EHO+F+R4 (light slate), and 1D-GFmix (teal). Once the fractured stationary backbone is frozen, fixed-tree GFmix remains trapped on the 5-taxon AT-rich <em>Rickettsiales</em> branch (G4, &Delta;lnL = 0), showing why monophyletic bacterial orders must be maintained during fixed-topology evaluation. "
            f"<strong>(B)</strong> GC-balanced nuclear-encoded metabolic enzymes of endosymbiotic origin (15 water-soluble loci, 115 taxa [10 retained eukaryotes + 105 prokaryotes] &times; 6,325 amino acids, 0% gene overlap with mtDNA, eukaryotic GARP/FYMINK = 1.040): across all monophyletic-order hypotheses H1–H9, post-<em>Magnetococcia</em> placement (H2) ranks first under both stationary LG+C60+F+G4 and 1D-GFmix, outperforming monophyletic <em>Rickettsiales</em> (H4) by {tb_h4_h2_gf} to {tb_h4_h2_c60} lnL and <em>Iodidimonas</em> (H8) by {tb_h8_h2_c60} to {tb_h8_h2_gf} lnL. "
            f"<strong>(C)</strong> Concatenated mitochondrial 16S + 23S ribosomal RNA genes (116 taxa &times; 3,549 nucleotides under GTR+F+I+R4): although unconstrained nucleotide inference (H0, &Delta;lnL = 0) exhibits AT attraction, among monophyletic-order topologies the basal <em>Magnetococcia</em> stem hypotheses H3 (&Delta;lnL = {tc_h3_dl}) and H1 (&Delta;lnL = {tc_h1_dl}) outperform monophyletic <em>Rickettsiales</em> (H4, &Delta;lnL = {tc_h4_dl}), while H2 (&Delta;lnL = {tc_h2_dl}) ranks fourth ahead of <em>Pelagibacterales</em> (H5, &Delta;lnL = {tc_h5_dl}) and <em>Iodidimonas</em> (H8, &Delta;lnL = {tc_h8_dl}, crimson).",
            id_prefix=fig_prefix,
        ),
        8: fig_block(
            "fig7_frontier_convergence_divergence.png", "8",
            "Time-Nonreversible Rooting, Two-Dimensional Exponential Tilting (2D-GFmix), and Zero-Sum Potts Coevolution",
            "Complementary tests of outgroup-free root inference, genome-wide versus site-localized compositional bias, and tree-free pairwise structural epistasis. "
            "<strong>(A)</strong> Outgroup-free time-nonreversible amino-acid rooting (NONREV+G4; &Delta;lnL &ge; 0 penalty relative to best root; shorter bar indicates higher root likelihood) on the 38-gene mtDNA proteome (crimson) and 25-gene water-soluble subset (teal). Endosymbiotic rate and compositional acceleration along the mitochondrial stem draw homogeneous nonreversible models toward H4 or split-order H0/H5, illustrating why outgroups and discrete genomic characters remain essential. "
            f"<strong>(B)</strong> Log-likelihood penalties (&Delta;lnL &ge; 0; shorter bar indicates better fit) under 0D stationary C60 (light slate), 1D branch-wide GC/AT tilt (teal, improving fit by +{f2_gc_gain_min} to +{f2_gc_gain_max} lnL over 0D stationary), 1D uniform branch-wide Kyte–Doolittle hydrophobicity tilt (amber, degrading fit by &minus;{f2_hyd_pen_min} to &minus;{f2_hyd_pen_max} lnL relative to 0D stationary), and joint 2D convex tilt (navy), demonstrating that AT/GC drift acts across branches genome-wide whereas hydrophobic constraint is localized to membrane sites. "
            f"<strong>(C)</strong> Zero-sum-gauge Potts Direct Coupling Analysis (DCA): clade mean genomic GC% plotted against chimeric 2-body coevolution compatibility <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>m<sub>i</sub>, b<sub>j</sub></em>) inferred solely from 107 bacterial proteomes (mitochondria withheld; 1-site composition fields zeroed). Subtracting single-site bias drops AT-rich parasites and streamlined marine lineages (<em>Rickettsiales</em> 0.536, <em>Pelagibacterales</em> 0.538, <em>Holosporales</em> 0.421, <em>Rs-D84</em> 0.362; crimson) below the median and upper tier of free-living crown Alphaproteobacteria (median 0.602, upper tier 0.600–0.635; full free-living crown range 0.484–0.635; navy), while gentle sensitivity to training-set sampling density keeps sparsely represented <em>Magnetococcia</em> ({potts_mag_score}, sage) below densely sampled crown orders.",
            id_prefix=fig_prefix,
        ),
        9: fig_block(
            "fig10_two_stage_csi_bracket.png", "9",
            "Two-Stage Conserved Signature Indel (CSI) Bracket Validated Across All 56 GTDB v232 Magnetococcia Species",
            "Discrete, substitution-model-independent insertions and deletions within conserved protein cores resolve the short basal stem separating pre-<em>Magnetococcia</em> (H1) from post-<em>Magnetococcia</em> (H2). "
            "<strong>(A)</strong> Cladistic summary of the two-stage CSI bracket: Stage-1 boundary indels in <em>atp1</em>, <em>cob</em>, and <em>atp6</em> separate Beta/Gammaproteobacteria outgroups from the shared (<em>Magnetococcia</em> + Mitochondria + Crown Alphaproteobacteria) clade, whereas Stage-2 derived synapomorphies in respiratory Complex I <em>nad11</em> (NuoG, 8-aa deletion window containing a strict 6-aa core deletion) and ribosomal subunit <em>rps4</em> (uS4, +2-aa YP and +1-aa N insertions) unite Mitochondria and Crown Alphaproteobacteria to the exclusion of 100% of basal <em>Magnetococcia</em> (H2). "
            "<strong>(B)</strong> Empirical prevalence (%) of the derived alphaproteobacterial/mitochondrial indel state across Beta/Gammaproteobacteria outgroups (light slate), all 56 GTDB v232 <em>Magnetococcia</em> species across 16 families (sage), Crown Alphaproteobacteria (navy), and Mitochondria (crimson); dashed line divides Stage-1 from Stage-2 markers. "
            "<strong>(C)</strong> Conserved-flank amino-acid sequence alignments across 11 representative taxa contrasting derived post-<em>Magnetococcia</em> indels in Mitochondria and Crown Alphaproteobacteria (crimson-tinted boxes) against ancestral states retained by <em>Magnetococcia</em> and outgroups (sage-tinted boxes).",
            id_prefix=fig_prefix,
        ),
        10: fig_block(
            "fig11_trackD_import_synteny_and_core6.png", "10",
            "Mitochondrial Protein-Import Corroboration: TimA → α-Mic60 Chromosomal-Synteny Staircase and Six-/Five-Gene Import Topology Tests",
            "Orthogonal testing of H2 across 221 Cohort A discovery proteomes and 103 base-genus-disjoint Cohort B confirmation proteomes using nuclear-encoded mitochondrial protein-import and crista-junction machinery. "
            "<strong>(A)</strong> Prevalence (%) of bacterial proteomes encoding pre-<em>Magnetococcia</em> PAM motor scaffold TimA/Tim44 (PF04280, sage bars) versus post-<em>Magnetococcia</em> crista-junction organizer &alpha;-Mic60 (HHalign probability &ge; 70% plus N-terminal transmembrane helix, teal bars) across outgroups, basal <em>Magnetococcia</em> (55 species in Cohort A; 18 held-out Tier-1 species in Cohort B), and Crown Alphaproteobacteria. Bottom strip reports conserved chromosomal gene-neighborhood counts (NCBI GFF3 &plusmn;3 CDS), confirming ancestral <em>mltA</em>&ndash;<em>timA</em>&ndash;Fe-S synteny in <em>Magnetococcia</em> (8/8) and Crown Alpha (6/8) versus 0/55 &alpha;-Mic60 in <em>Magnetococcia</em> and 8/8 conserved <em>hemC/D</em>&ndash;&alpha;-Mic60&ndash;<em>hemY</em> synteny in Crown Alpha. "
            "<strong>(B)</strong> Harmonized H1–H8 10,000-replicate RELL AU topology tests (&Delta;lnL &ge; 0 penalty relative to maximum-likelihood tree; shorter bar indicates better fit; * <em>p</em>-AU &lt; 0.05 rejected) on the co-culture-decontaminated six-gene import supermatrix (navy bars, Core6_Clean: <em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, <em>Mge1</em>, and <em>mtHsp70</em>; 84 taxa &times; 2,702 aa) and strictly marker-disjoint five-gene matrix excluding <em>mtHsp70</em> (light slate bars, Core5_NoHsp70; 2,094 aa, 0% locus overlap with mtDNA, nuclear-EGT, or rRNA datasets). Both matrices rank post-<em>Magnetococcia</em> H2 first (<em>p</em>-AU = 1.000) and statistically reject pre-<em>Magnetococcia</em> H1; inset summarizes unconstrained H2 support under LG+C60 PMSF (99.9/100), Dayhoff-6 recoding (93.9/95), PhyloBayes CAT-GTR (PP = 1.00), and 6/6 leave-one-gene-out jackknifes.",
            id_prefix=fig_prefix,
        ),
        11: fig_block(
            "fig12_trackD_mpp_and_cohort_b.png", "11",
            "Matrix Processing Peptidase (MPP) Exclusion of Magnetococcia, mtHsp70 Paralog Discrimination, and Disjoint Cohort B Replication",
            "Presequence-peptidase phylogeny, paralog-purity audit, and out-of-sample replication on held-out genera. "
            "<strong>(A)</strong> Prevalence (%) of two-domain M16AB metallopeptidases (PF00675 + PF05193, ancestral to mitochondrial MPP) across Cohort A (navy) and disjoint Cohort B (teal); absence across all 31 Archaea (0%) and amitochondriate <em>Monocercomonoides</em> (0%) confirms bacterial endosymbiotic origin. "
            "<strong>(B)</strong> Summary bipartition cladogram of the 123-sequence LG+C60+F+G4 PMSF MPP phylogeny (362 trimmed aa): all 66/66 mitochondrial MPP&alpha;/MPP&beta; subunits (33 catalytic HxxEH+ and 33 regulatory clamp copies; 99.9/100 monophyly) group exclusively with 17 Crown Alphaproteobacteria (96.3% SH-aLRT / 97% UFBoot) while excluding all 20/20 <em>Magnetococcia</em> homologs (0/20 inside). "
            "<strong>(C)</strong> Competing profile-HMM &Delta;Bitscore distribution (AlphaMag_DnaK minus CytoER_Hsp70) across 1,244 non-plastid eukaryotic PF00012 Hsp70 sequences, revealing a 369.6-bit bimodal separation between bacterial-derived mitochondrial mtHsp70 (teal, median +181.3 bits) and cytosolic/ER Hsp70 paralogs (grey, median &minus;188.3 bits; dashed crimson threshold = +25 bits; 0/7 in amitochondriate <em>Monocercomonoides</em>, crimson diamonds). "
            "<strong>(D)</strong> Out-of-sample replication on the 69-taxon base-genus-disjoint Cohort B six-gene import alignment (&Delta;lnL &ge; 0 penalty bars; shorter bar indicates better fit), retaining H2 within &Delta;lnL = 0.9 of the maximum-likelihood tree (<em>p</em>-AU = 0.568, highest bp-RELL = 0.410) while statistically rejecting <em>Rickettsiales</em> (H4), <em>Caulobacteridae</em> (H7), and <em>Rhodospirillales</em> (H6) (crimson bars, * <em>p</em> &lt; 0.05).",
            id_prefix=fig_prefix,
        ),
        12: fig_block(
            "fig13_h2_oxphos_and_ecology_validation.png", "12",
            "Multi-Complex OXPHOS Innovations, Aerobic Secondary-Loss Controls, and the Bacterial Vitamin B12 Switch Across 324 Proteomes",
            "Distinguishing <em>de novo</em> post-<em>Magnetococcia</em> innovations from secondary gene loss in microaerophilic <em>Magnetococcia</em> across 221 Cohort A discovery proteomes and 103 disjoint Cohort B confirmation proteomes. "
            "<strong>(A)</strong> Pfam-A (curator-defined gathering threshold) prevalence heatmap (% and count/total) across Cohort A (left four columns, including all 55 GTDB v232 <em>Magnetococcia</em>) and disjoint Cohort B (right four columns, including 18 Tier-1 <em>Magnetococcia</em>, 24 new Crown Alpha genera, and 10 new outgroup phyla). Horizontal rules separate Class I (top seven rows: post-<em>Magnetococcia</em> mitochondrial OXPHOS innovations spanning Complexes I, II, III–IV, V, and CoQ<sub>10</sub>—all 0/55 in <em>Magnetococcia</em> and 0–2.5% in outgroups vs. 71–100% in Crown Alpha), Class II (middle four rows: genuine aerobic <em>aa</em><sub>3</sub> oxidase and Complex II <em>sdhC</em> secondary-loss controls—absent in Tier-1 <em>Magnetococcia</em> yet retained across 10–55% of distant bacterial outgroups), and Class III (bottom five rows: bacterial ecological transition from ancestral anaerobic B<sub>12</sub> <em>CbiG_mid</em> [64–67% <em>Magnetococcia</em> &rarr; 0–3% Crown Alpha] to aerobic B<sub>12</sub> <em>CobT</em>/<em>CobS_N</em>, F<sub>1</sub>-ATPase inhibitor &zeta;, and cell-cycle regulator <em>GcrA</em>). "
            "<strong>(B)</strong> Unrooted single-gene IQ-TREE 3 PMSF LG+C20+F+G4 ultrafast bootstrap support (%) across all 11 mitochondrial Class I and Class II markers (vertical dashed line marks 70% UFBoot; 0/11 exhibit non-alphaproteobacterial HGT). Ten of 11 phylogenies confirm exclusive Crown Alpha + Mitochondrial affinity (five strictly Alpha-exclusive Class I domains in teal, <em>COQ9</em> in mid-blue, and four Class II loss controls in amber), whereas the short divergent Complex II assembly chaperone <em>SDHAF4</em> is weakly resolved in single-gene maximum likelihood (grey).",
            id_prefix=fig_prefix,
        ),
    }

    cr_audit_p = Path("results/qc/cleanroom_v1_vs_v2_audit.tsv")
    cr_v3_done = cr_audit_p.exists() and len(pd.read_csv(cr_audit_p, sep="\t")) >= 18
    ver_badge = "v3.0.0" if cr_v3_done else "v3.0.0-rc (17-stage clean-room validation in progress)"

    body = f"""
<main>
  <h1>Rare Genomic Changes, Protein-Import Machinery, and Respiratory Innovations Corroborate a Post-<em>Magnetococcia</em> Origin of Mitochondria</h1>
  <p class="subtitle">Full Technical Manuscript ({ver_badge}) &middot; Open Reproducible Phylogenomic Study</p>
  <div class="meta-strip">
    <span class="badge badge-teal">Research Article</span>
    <span class="badge">GTDB v232 &middot; RefSeq &middot; UniProt &middot; EukProt v3</span>
    <span class="badge">{n_manifest} SHA-256 Data Records</span>
    <span class="badge">@@N_TEC_REFS@@ Verified Citations</span>
  </div>

  <div class="callout callout-limit">
    <div class="callout-title">Agentic Research and Human-Verification Disclosure</div>
    <p style="margin:0;">This manuscript documents an exploratory, non-peer-reviewed proof-of-principle investigation testing agentic scientific workflows in the spirit of <a href="https://www.anthropic.com/conjectures" target="_blank" rel="noopener noreferrer">Claude Conjectures</a>. While hypothesis framing, critique of substitution-model artifacts and secondary gene loss, and iterative study direction were guided by Cory D. Dunn, pipeline coding, model parameterization, bibliographic retrieval, and computational execution were performed agentically with Antigravity (Google DeepMind). Not every script, software deployment detail, workflow step, or intermediate output was manually verified by human eyes; quality control relied primarily on automated programmatic assertions, 17-stage firewalled clean-room re-execution, and independent read-only AI review subagents.</p>
  </div>

  <h2 id="t-abstract">Abstract</h2>
  <p>Mitochondria descend from an alphaproteobacterial endosymbiont, and site-and-branch-heterogeneous phylogenomics together with bacterial Mic60 distribution previously pointed toward a deep divergence immediately after the basal magnetotactic class <em>Magnetococcia</em>. However, sequence-only phylogenies of mitochondrial-encoded proteins remain acutely sensitive to extreme organellar A+T mutational drift, transmembrane hydrophobicity constraints, and Proterozoic substitution saturation, while the absence of single marker genes in microaerophilic <em>Magnetococcia</em> could reflect secondary reductive loss rather than post-<em>Magnetococcia</em> innovation. Here we evaluate competing deep and crown-group placements of mitochondria across independent genomic compartments, statistical-physics coevolution, discrete rare genomic changes, and 324 cellular proteomes split into primary discovery and taxon-disjoint confirmation cohorts. Using a GC-balanced <em>Rickettsiales</em> genome as an internal control, we show that time-stationary profile mixtures split <em>Rickettsiales</em> by base composition, whereas isolating water-soluble mitochondrial proteins, GC-balanced nuclear-relocated metabolic enzymes, or branch-heterogeneous mixture models places mitochondria at the base of Alphaproteobacteria, and zero-sum Potts direct coupling analysis independently deprioritizes A+T-rich parasite clades once single-site composition is removed. Across all 56 known species of <em>Magnetococcia</em> spanning 16 families, three primary derived conserved signature indels in respiratory Complex I (<em>nad11</em>) and ribosomal protein uS4 (<em>rps4</em>) unite mitochondria exclusively with crown Alphaproteobacteria. Orthogonal nuclear-encoded protein-import and processing machinery—a whole-class TimA-to-&alpha;-Mic60 chromosomal-synteny staircase, decontaminated six- and five-gene import supermatrices, and matrix processing peptidase (MPP)—independently recovers this post-<em>Magnetococcia</em> topology and replicates across 103 held-out species. Finally, benchmarking seven post-<em>Magnetococcia</em> oxidative-phosphorylation innovations against four genuine aerobic gene-loss controls and a synchronous bacterial switch from anaerobic (<em>CbiG</em>) to aerobic (<em>CobST</em>) vitamin B<sub>12</sub> synthesis strongly refutes wholesale secondary gene loss in <em>Magnetococcia</em>. Consilience across independent molecular characters corroborates that mitochondria diverged immediately after <em>Magnetococcia</em> from an aerobically upgraded alphaproteobacterial stem.</p>

  <h2 id="t-intro">1. Introduction</h2>
  <p>Pinpointing the bacterial lineage from which mitochondria emerged is foundational to reconstructing the metabolic, ecological, and cell-biological context of eukaryogenesis [5–7]. For nearly two decades, concatenated analyses of mitochondrial-encoded proteins routinely grouped mitochondria with obligate intracellular parasites of the order <em>Rickettsiales</em> [3, 9, 10] or streamlined marine <em>Pelagibacterales</em> (SAR11) [8], whereas recent comparative analyses of aerobic and lipid-biosynthetic traits proposed marine iodide-oxidizing <em>Iodidimonas</em> [4]. Over the past decade, however, expanded metagenomic sampling and improved compositional modeling substantially reshaped this picture. Martijn et al. [2] demonstrated that affinity between mitochondria and <em>Rickettsiales</em> or SAR11 is driven by convergent enrichment in amino acids encoded by A+T-rich codons and placed mitochondria outside all sampled crown Alphaproteobacteria and MarineProteo1 (without <em>Magnetococcia</em> included as an ingroup in their primary alphaproteobacterial datasets). Subsequently, Mu&ntilde;oz-G&oacute;mez, Susko, Roger, and colleagues [1, 25, 77] developed site-and-branch-heterogeneous mixture models (MAM60 + GFmix) across mitochondrial- and nuclear-encoded alphaproteobacterial marker sets and noted the phylogenetic distribution of the crista-organizing protein Mic60 [13, 67, 69], proposing that mitochondria branched deep at the base of Alphaproteobacteria—specifically after the divergence of the basal free-living magnetotactic class <em>Magnetococcia</em> [18–20], as the sister group to all crown Alphaproteobacteria.</p>
  <p>Despite these advances, two substantive evolutionary uncertainties have kept the deep branching order around <em>Magnetococcia</em> open to debate [1–4]. First, across nearly two billion years of divergence [5, 6], sequence-only phylogenies of mitochondrial-encoded proteins confront three interacting sources of systematic error: extreme lineage-specific A+T mutational pressure in organellar DNA [1, 2, 21], tight hydrophobic residue restrictions within membrane-embedded respiratory helices, and heavy multiple-hit saturation across short basal internodes. Even when modern crown-order artifacts are mitigated, continuous substitution models alone leave branching immediately prior to <em>Magnetococcia</em> (hypothesis H1), immediately after <em>Magnetococcia</em> as sister to crown Alphaproteobacteria (hypothesis H2), and directly sister to <em>Magnetococcia</em> (hypothesis H3) separated by narrow likelihood margins. Second, extant <em>Magnetococcia</em> inhabit microaerophilic aquatic chemoclines and sediments [18–20]; consequently, the absence of any single shared crown-alphaproteobacterial and mitochondrial protein such as Mic60 in sampled <em>Magnetococcia</em> can reasonably be interpreted either as a genuine post-<em>Magnetococcia</em> innovation (supporting H2) or as an ancestral trait secondarily deleted during microaerophilic adaptation in <em>Magnetococcia</em> (compatible with H1).</p>
  <p>Resolving both ambiguities requires integrating continuous sequence phylogenetics with discrete, substitution-model-independent genomic characters and explicit empirical controls for secondary gene loss. We therefore evaluated ten candidate placements of mitochondria—the three basal topologies around <em>Magnetococcia</em> (H1–H3) alongside seven crown-order placements testing nesting within <em>Rickettsiales</em> (H4), <em>Pelagibacterales</em> (H5), HIMB59 (H6), <em>Holosporales</em> (H7), <em>Iodidimonas</em> (H8), <em>Rhodospirillales</em> (H9), and uncultured order Rs-D84 (H10)—across six complementary analytical axes. On sequence alignments, we paired an internal GC-balanced <em>Rickettsiales</em> control, biophysical partitioning of water-soluble versus transmembrane proteins, 1D and 2D exponential profile tilting [1], nuclear-relocated metabolic enzymes [11, 12, 53], 16S + 23S ribosomal RNA, and infinite-mixture Bayesian posterior predictive checks [22, 56] with a tree-free statistical-physics test based on zero-sum-gauge Potts Direct Coupling Analysis [34–36]. To break the tie between H1 and H2 independently of continuous rate matrices, we then conducted an exhaustive Conserved Signature Indel (CSI [14–17]) audit across all 56 species representatives of class <em>Magnetococcia</em> in the Genome Taxonomy Database (GTDB Release v232 [49]), interrogated nuclear-encoded mitochondrial protein-import, crista-bridging, and presequence-processing machinery [61–70] across 324 cellular proteomes (split strictly into a 221-proteome discovery panel and an out-of-sample 103-proteome confirmation panel), and directly tested the secondary-loss hypothesis by contrasting seven multi-complex oxidative-phosphorylation (OXPHOS) domain innovations against genuine aerobic loss controls and an independent bacterial cobalamin (vitamin B<sub>12</sub>) ecological transition.</p>
  <p id="t-novelty">Because our investigation builds directly upon foundational studies of compositional heterogeneity, alphaproteobacterial indels, and bacterial Mic60 homology [1, 2, 14–17, 61–70], <strong>Table 1</strong> explicitly summarizes prior published discoveries alongside the new whole-class, multi-compartment, and gene-loss-controlled tests contributed here.</p>
  <p><strong>Table 1. Distinguishing Prior Foundations from Potentially Novel Contributions in This Study.</strong></p>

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
          <td>Whole-Class <em>Magnetococcia</em> CSIs</td>
          <td>Cladistic CSI framework across cultured Alphaproteobacteria orders and single-genome <em>Magnetococcus marinus</em> MC-1 comparisons (Gupta and colleagues [14–17]); GFmix-based proposal of post-<em>Magnetococcia</em> H2 (Mu&ntilde;oz-G&oacute;mez et al. 2022 [1]).</td>
          <td>Exhaustive CSI validation across all 56 GTDB v232 class <em>Magnetococcia</em> species (16 families) and 6 distant bacterial phyla, establishing Stage-2 post-<em>Magnetococcia</em> derived synapomorphies in <em>nad11</em> (&minus;8 aa deletion; +1 aa L) and <em>rps4</em> (+2 aa YP; +1 aa N) that resolve H2 over H1 without continuous substitution models.</td>
        </tr>
        <tr>
          <td>Protein-Import and Processing Machinery</td>
          <td>Identification of bacterial Sam50/BamA, Oxa1/YidC, TimA/B, &alpha;-Mic60, and MPP homologs [61–70, 78]; prior observation by Mu&ntilde;oz-G&oacute;mez et al. [1, 67, 69] that Mic60 is absent in sampled <em>Magnetococcia</em> and MarineProteo1 and supports core-Alpha + mitochondrial affinity.</td>
          <td>Proteome-scale validation across 324 cellular proteomes (221 Cohort A discovery + 103 base-genus-disjoint Cohort B confirmation): whole-class TimA &rarr; &alpha;-Mic60 HH-suite3 and GFF3 chromosomal-synteny staircase across all 55 <em>Magnetococcia</em>, competing-HMM mtHsp70 paralog discrimination, xenic co-culture transcript decontamination on six-gene and marker-disjoint five-gene supermatrices, and MPP exclusion of 20/20 <em>Magnetococcia</em>.</td>
        </tr>
        <tr>
          <td>OXPHOS Innovations, Loss Controls, and B<sub>12</sub> Switch</td>
          <td>Individual biochemical and evolutionary characterizations of Complex I supernumerary subunits in Alphaproteobacteria [79, 80], ATP12 [81], Rcf1/HIGD1A [82, 83], COQ9 [84], SDHAF4 [85], aerobic CobNST vs. anaerobic CbiG cobalamin synthesis [86, 87], F<sub>1</sub>-ATPase subunit &zeta; [88, 89], and cell-cycle regulator GcrA [90, 91].</td>
          <td>Direct empirical test against wholesale secondary gene loss in <em>Magnetococcia</em> across 324 proteomes and 11 unrooted single-gene PMSF LG+C20+F+G4 phylogenies, contrasting seven post-<em>Magnetococcia</em> OXPHOS innovations (0/55 <em>Magnetococcia</em>, 0–1/59 outgroups) against four aerobic <em>aa</em><sub>3</sub>/<em>sdhC</em> loss controls (10–55% outgroups) and a bacterial anaerobic-to-aerobic B<sub>12</sub> switch (<em>CbiG_mid</em> &rarr; <em>CobT</em>/<em>CobS_N</em> + &zeta; + <em>GcrA</em>).</td>
        </tr>
        <tr>
          <td>Zero-Sum Potts Coevolution (DCA)</td>
          <td>Mean-field and pseudolikelihood Potts DCA for contact prediction and protein fitness [34, 35, 37]; 20-state zero-sum gauge formulation (Ekeberg et al. 2013 [36]).</td>
          <td>Application of 20-state zero-sum-gauge Potts DCA to mitochondrial ancestry, training multi-subunit bacterial Hamiltonians with mitochondria withheld and scoring chimeric 2-body couplings <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>m<sub>i</sub>, b<sub>j</sub></em>) after mathematically zeroing 1-site AT/GC fields.</td>
        </tr>
        <tr>
          <td>Non-Stationary Mixture Modeling</td>
          <td>1D-GFmix tilting MAM60/C60 classes along a single GARP/FYMINK axis on fixed candidate topologies across mitochondrial and nuclear marker sets favoring H2 (Mu&ntilde;oz-G&oacute;mez, Susko, Roger et al. 2022 [1]).</td>
          <td>Formulation of 2D-GFmix (joint convex Bregman tilting across GC &times; Kyte–Doolittle hydropathy) demonstrating that GC drift acts genome-wide (+{f2_gc_gain_min} to +{f2_gc_gain_max} lnL) whereas hydrophobic bias is site-localized (&minus;{f2_hyd_pen_min} to &minus;{f2_hyd_pen_max} lnL under uniform branch tilting), paired with frozen-backbone graft surgery.</td>
        </tr>
        <tr>
          <td>Internal Compositional Control and Soluble Split</td>
          <td>Demonstrations that <em>Rickettsiales</em> and SAR11 attraction reflects AT/FYMINK convergence [8, 9, 21] and that site-stripping (Martijn et al. 2018 [2], outside crown orders without <em>Magnetococcia</em> ingroup) and MAM60 + GFmix [1] place mitochondria outside modern crown orders.</td>
          <td>Exploiting a newly cataloged GC-neutral <em>Rickettsiales</em> genome (GTDB family JABCZZ01, 51.8% GC) as a built-in split-order control exposing stationary C60 sorting by base composition, and showing that the 25 water-soluble mtDNA proteins alone shift unconstrained LG+C20+F+G4 PMSF directly to H2.</td>
        </tr>
      </tbody>
    </table>
  </div>

  <h2 id="t-res1">2. Results</h2>

  <h3 id="t-res-2-1">2.1 Stationary Profile Mixtures Split <em>Rickettsiales</em> by Base Composition</h3>
  <p>Empirical profile-mixture models such as LG+C60+F+G4 accommodate site-specific biochemical preferences across alignment columns [23, 25], yet remain time-stationary, assuming that equilibrium amino-acid frequencies stay constant along every branch of the phylogeny. When distantly related lineages independently evolve strong A+T mutational bias, A+T-rich codons systematically enrich proteins in six residues (FYMINK: Phe, Tyr, Met, Ile, Asn, Lys) at the expense of four G+C-encoded residues (GARP: Gly, Ala, Arg, Pro) [1, 2, 21]. To test directly whether stationary mixture models on an expanded 130-taxon supermatrix—comprising 107 quality-filtered GTDB v232 prokaryotes [49, 50] spanning all 31 named and 20 uncultured Alphaproteobacteria orders, <em>Iodidimonas</em>, basal <em>Magnetococcia</em>, uncultured class MNWR01, and Beta/Gamma/Zetaproteobacteria outgroups, paired with 23 slow-evolving mitochondrial genomes anchored on 7 gene-rich jakobids [7]—recover evolutionary kinship or sort taxa by base composition, we included a newly cataloged uncultured member of <em>Rickettsiales</em> (GTDB family JABCZZ01; GCA_035765535.1) that retained balanced genomic DNA (51.8% GC) alongside five canonical AT-rich <em>Rickettsiales</em> representatives (30–35% GC).</p>
  <p>Across the 38 retained vertically inherited mitochondrial-encoded proteins (10,955 BMGE-trimmed amino-acid positions), compositional heterogeneity is pervasive: the first principal component of amino-acid frequencies accounts for 70.2% of total variance along the GC-to-AT axis, and 112 of 130 taxa (86.2%) fail a &chi;&sup2; test of compositional stationarity (<em>p</em> &lt; 0.001; <strong>Figures 1–2</strong>). Mean GARP/FYMINK ratios decline from 1.079 in free-living crown Alphaproteobacteria, 1.070 in <em>Iodidimonas</em>, and 1.038 in basal <em>Magnetococcia</em> to 0.781 in <em>Rickettsiales</em>, 0.697 in <em>Pelagibacterales</em> and HIMB59, 0.689 in jakobid mitochondria, and 0.528 in non-jakobid mitochondria (accompanied by elevated relative composition frequency variability, RCFV [32]). Under unconstrained stationary maximum-likelihood inference—spanning site-homogeneous LG+F+G4 (M1), two-round iterative LG+C60+F+G4 PMSF [25] (M2a and M2b), the eukaryotic linked-exchangeability mixture ELM+C60+G4 (combining the empirical ELM matrix [26] with C60 profiles [23] in IQ-TREE 3 [54]; M2c), and ClipKIT-trimmed LG+C20+F+G4 (M4)—mitochondria cluster with <em>Rickettsiales</em> at 95–100% bootstrap support. Inspection of the M2b phylogram (<strong>Figure 3</strong>), however, reveals a clear diagnostic failure: stationary LG+C60 fractures <em>Rickettsiales</em> into two unrelated clades strictly by genomic GC content, grouping mitochondria exclusively with the five AT-rich <em>Rickettsiales</em> (32.6% mean GC; 98.9% SH-aLRT / 99% UFBoot in M2b, 100% in M2a) while expelling the GC-neutral <em>Rickettsiales</em> genome (family JABCZZ01, 51.8% GC) as sister to free-living <em>Acetobacterales</em> (47.4% mean GC, 77.7% SH-aLRT / 81% UFBoot; 53.2% GC pooled across <em>Acetobacterales</em> + <em>Rhodospirillales</em>).</p>
  {figs[1]}
  {figs[2]}
  {figs[3]}

  <h3 id="t-res-2-2">2.2 Biophysical Partitioning, Constrained Topology Tests, and Branch-Heterogeneous GFmix Isolate Non-Stationary AT Drift</h3>
  <p>Because transmembrane respiratory helices are constrained by lipid-bilayer solvation to a restricted nonpolar alphabet enriched in AT-encoded residues (Ile, Phe, Met, Tyr), we reasoned that membrane-embedded proteins might amplify convergent AT attraction relative to water-soluble proteins. Partitioning the 38 mitochondrial loci by biophysical compartment confirms that all 13 hydrophobic transmembrane OXPHOS subunits (3,698 amino acids) exhibit extreme GARP/FYMINK depression, whereas the 25 water-soluble subunits (ribosomal proteins, soluble Complex I/II/V subunits, and bacterial-type RNA polymerase <em>rpoB/rpoC</em>; 7,257 amino acids) maintain substantially more moderate divergence (<strong>Figure 2</strong>). Across a systematic 35-run sensitivity matrix varying substitution models, biophysical compartments, clade jackknifes, random 50% taxon subsamples, progressive site-stripping, and reduced-alphabet recoding (<strong>Figure 6</strong>), analyzing the 25 water-soluble mitochondrial proteins alone (run G02_soluble) causes unconstrained LG+C20+F+G4 PMSF inference to leave <em>Rickettsiales</em> entirely and place mitochondria directly at the post-<em>Magnetococcia</em> stem (H2, sister to all crown Alphaproteobacteria; 89.0% SH-aLRT). Conversely, removing <em>Rickettsiales</em> from the full 38-gene alignment (run P01) causes stationary profile-mixture inference to jump immediately to the next-most-AT-rich clade (<em>Pelagibacterales</em>/SAR11, 100% SH-aLRT), confirming non-specific compositional attraction. Accommodating lineage-specific rate shifts across sites via the heterotachy mixture model GHOST (LG+FO*H4 [27]; M3) reduces <em>Rickettsiales</em> support to 45.1% while halving inferred mitochondrial stem length (from 0.746 to 0.327 substitutions per site), and progressively stripping the top 20–40% compositionally biased sites (C02–C04 [2]) or applying four-state SR4 recoding [29] (C07) similarly breaks <em>Rickettsiales</em> grouping.</p>
  <p>Because unconstrained stationary search yields a taxonomically invalid split-<em>Rickettsiales</em> bacterial backbone (H0), we formally compared ten candidate hypotheses enforcing established bacterial order monophyly (H1–H10) using 10,000-replicate RELL approximately unbiased (AU) tests [31] under stationary LG+C60+F+G4 and GHOST, alongside branch-heterogeneous 1D-GFmix [1, 77], which tilts C60 site profiles along each branch's empirical GARP/FYMINK shift (<strong>Table 2</strong>, <strong>Figure 4</strong>). Once bacterial orders are kept intact, deep placements adjacent to <em>Magnetococcia</em> (pre-<em>Magnetococcia</em> H1 and post-<em>Magnetococcia</em> H2) rank first and second across every model—strongly rejecting monophyletic <em>Rickettsiales</em> (H4; stationary &Delta;lnL = {ta_h4_c60_dl}, <em>p</em>-AU = 5.7 &times; 10<sup>&minus;49</sup>; 1D-GFmix penalty +814.2 to +930.0 lnL worse than H2/H1) and placing aerobic marine <em>Iodidimonas</em> [4] last among all tested hypotheses (H8; stationary &Delta;lnL = {ta_h8_c60_dl}, <em>p</em>-AU = 4.9 &times; 10<sup>&minus;44</sup>; 1D-GFmix &Delta;lnL = {ta_h8_gf_dl}).</p>
  <p>To verify that empirical <em>Rickettsiales</em> attraction reflects non-stationary AT drift rather than classical Felsenstein branch-length long-branch attraction (LBA) under deep mutational saturation (where mitochondria-to-bacteria raw amino-acid distances plateau at 60–75% across patristic distances of 3–6 substitutions per site; <strong>Figure 5A</strong>), we conducted parametric simulations in AliSim [55] preserving empirical 130-taxon branch lengths and gap patterns under a strictly stationary LG+C60+F+G4 process (<strong>Figure 5B</strong>). Whereas site-homogeneous LG+F+G4 succumbs to classical LBA when H4 is true (0/3 recovery, pulling the long mitochondrial stem to the outgroup), site-heterogeneous LG+C60+F+G4 recovers 100% (3/3) of simulated H4 alignments and never falsely groups simulated deep-stem H1 alignments with <em>Rickettsiales</em> (0/3). Thus, C60's grouping of real mitochondrial proteomes with AT-rich <em>Rickettsiales</em> is specifically a consequence of unmodeled across-branch compositional drift.</p>
  <p><strong>Table 2. Mitochondrial-Encoded Proteome Constrained Hypothesis Comparison (Stationary LG+C60+F+G4 AU, GHOST AU, and Non-Stationary 1D-GFmix).</strong></p>
  {tbl2_html}
  {figs[4]}
  {figs[5]}
  {figs[6]}

  <h3 id="t-res-2-3">2.3 Nuclear-Relocated Metabolic Genes, Ribosomal RNA, and Bayesian Adequacy Tests Corroborate Deep Placement</h3>
  <p>Our diagnosis of the mtDNA compositional artifact generates three testable predictions across independent analytical and genomic regimes. First, if fixed-topology GFmix is applied post hoc to a frozen stationary backbone whose bacterial orders have already been fractured by AT sorting ("graft surgery"), branch-specific profile tilting alone should be unable to repair the underlying backbone distortion. Holding the split-<em>Rickettsiales</em> M2b bacterial tree strictly fixed and re-grafting the mitochondrial subtree across ten candidate edges (G1–G10) under LG+C60+F+G4, the 3D structural exposure and secondary-structure mixture EX_EHO+F+R4 [24], and 1D-GFmix confirms this prediction (<strong>Figure 7A</strong>): fixed-tree rescoring remains locked on the five-taxon AT-rich <em>Rickettsiales</em> fragment (G4), demonstrating analytically why branch-heterogeneous evaluation must operate on monophyletic-order topologies rather than post-hoc rescoring of a compositionally fractured tree.</p>
  <p>Second, bacterial metabolic enzymes that relocated into host nuclear chromosomes early in eukaryogenesis via Endosymbiotic Gene Transfer (EGT) [11, 12] evolved inside GC-balanced nuclear genomes and therefore escaped organellar AT mutational pressure altogether. Screening 20 conserved water-soluble Human MitoCarta 3.0 [53] seeds across 12 plastid-free eukaryotic UniProt Reference Proteomes [52] and filtering out ancient bacterial paralogs (<em>atpD</em>, <em>clpX</em>), a documented non-alphaproteobacterial horizontal acquisition (<em>pdhA</em> [11, 12]), and sparse loci (&lt;5 clean eukaryotic orthologs: <em>clpP</em>, <em>nuoI</em>) yielded a strictly GC-balanced 15-gene nuclear-EGT supermatrix sharing zero genes with the mtDNA dataset (115 taxa passing &ge;6/15-gene occupancy [10 retained eukaryotes, excluding <em>Naegleria gruberi</em> and <em>Tetrahymena thermophila</em>, plus 105 prokaryotes] &times; 6,325 amino acids; eukaryotic mean GARP/FYMINK = 1.040). Under Q.pfam+C60+F+R6 PMSF (improving fit by +2,300.0 lnL over LG+C60+F+G4), unconstrained eukaryotes break completely free of <em>Rickettsiales</em> and branch as sister to a 54-taxon crown Alphaproteobacteria clade (99.8% SH-aLRT). Across all constrained monophyletic-order topologies H1–H9, post-<em>Magnetococcia</em> placement (H2) ranks first outright under both stationary LG+C60+F+G4 and non-stationary 1D-GFmix, outperforming monophyletic <em>Rickettsiales</em> (H4) by {tb_h4_h2_gf} to {tb_h4_h2_c60} lnL and <em>Iodidimonas</em> (H8) by {tb_h8_h2_c60} to {tb_h8_h2_gf} lnL (<strong>Table 3</strong>, <strong>Figure 7B</strong>).</p>
  <p><strong>Table 3. Nuclear-Encoded Metabolic EGT Proteome Constrained Hypothesis Tests.</strong></p>
  {tbl3_html}

  <p>Third, evaluating concatenated mitochondrial 16S and 23S ribosomal RNA genes (116 taxa &times; 3,549 BMGE-trimmed nucleotides under GTR+F+I+R4)—which evolve under stem-loop base-pairing constraints rather than protein hydropathy—shows that while unconstrained nucleotide search (H0) experiences AT attraction between mitochondrial rRNAs (41.4% GC) and <em>Rickettsiales</em> rRNAs (51.0% GC), among monophyletic-order hypotheses the basal <em>Magnetococcia</em> stem placements H3 (&Delta;lnL = {tc_h3_dl}) and H1 (&Delta;lnL = {tc_h1_dl}) outperform monophyletic <em>Rickettsiales</em> (H4 &Delta;lnL = {tc_h4_dl}), while H2 (&Delta;lnL = {tc_h2_dl}) ranks fourth ahead of <em>Pelagibacterales</em> (H5 &Delta;lnL = {tc_h5_dl}) and <em>Iodidimonas</em> (H8 &Delta;lnL = {tc_h8_dl}; <strong>Table 4</strong>, <strong>Figure 7C</strong>). Similarly, infinite-mixture Bayesian inference under PhyloBayes-MPI CAT-GTR+G4 [56] on a balanced 38-taxon &times; 2,500-amino-acid subsample of the 38-gene mtDNA alignment (two chains, 600 cycles, burn-in 150) unites all mitochondria and crown Alphaproteobacteria to the exclusion of <em>Magnetococcia</em> and outgroups (PP = 1.00) while separating mitochondria from monophyletic <em>Rickettsiales</em> into an unresolved non-<em>Rickettsiales</em> core-crown polytomy (Non-<em>Rickettsiales</em> PP = 0.84, mean bipartition difference = 0.060; <strong>Table 5</strong>; independent clean-room chains with maxdiff = 0.39 directly recover exact H2 sisterhood at PP = 0.52). Crucially, however, posterior predictive compositional simulations reveal that alignments generated under the fitted CAT-GTR model still fail to capture empirical compositional heterogeneity by more than thirty standard deviations (<em>Z</em> = +32.78, <em>pp</em> = 0.000), demonstrating that even infinite site-profile mixtures cannot fully absorb two billion years of organellar AT drift and underscoring the need for bias-stripped coevolutionary and discrete genomic tests.</p>
  <p><strong>Table 4. Mitochondrial 16S + 23S rRNA DNA Constrained Hypothesis Tests (GTR+F+I+R4).</strong></p>
  {tbl4_html}
  <p><strong>Table 5. PhyloBayes-MPI CAT-GTR+G4 Convergence and Posterior Predictive Adequacy.</strong></p>
  {tbl5_html}
  {figs[7]}

  <h3 id="t-res-2-4">2.4 Time-Nonreversible Rooting, Two-Dimensional Compositional Tilting, and Zero-Sum Potts Coevolution Filter Competing Hypotheses</h3>
  <p>We next examined three mathematical frameworks designed to probe root placement without external outgroups, disentangle genome-wide GC drift from membrane hydrophobicity, and measure pairwise protein epistasis without tree reconstruction. First, applying time-nonreversible amino-acid and four-state nucleotide-class substitution matrices without outgroups (NONREV+G4 and SR4 UNREST+FO+G4 with 1,000 rootstrap replicates [28]; <strong>Figure 8A</strong>) concentrates 57% rootstrap support on the mitochondrial and AT-rich crown branches. Because homogeneous nonreversible matrices assume a single stationary forward-versus-reverse exchange flux across the entire tree, extreme endosymbiotic rate and compositional acceleration along the mitochondrial stem mimics a basal root, confirming that outgroup polarization and discrete characters remain indispensable at this evolutionary depth.</p>
  <p>Second, to test whether hydrophobic amino-acid bias acts uniformly across genomes or locally within membrane helices, we generalized GFmix into a two-dimensional exponential-family Bregman tilt (2D-GFmix) adjusting all 61 C60+F profile classes along each branch simultaneously for GARP/FYMINK codon composition and Kyte–Doolittle hydropathy (<strong>Figure 8B</strong>). Whereas 1D branch-wide GC/AT tilting improves log-likelihood by +{f2_gc_gain_min} to +{f2_gc_gain_max} lnL over 0D stationary C60, uniform 1D branch-wide hydropathy tilting degrades model fit by &minus;{f2_hyd_pen_min} to &minus;{f2_hyd_pen_max} lnL relative to 0D stationary C60 (and joint 2D tilting incurs &minus;1,124 to &minus;1,188 lnL relative to 1D GC tilting), demonstrating quantitatively that AT/GC mutational drift acts across lineages genome-wide whereas hydrophobic constraint acts predominantly as a site-localized structural constraint within transmembrane segments.</p>
  <p>Third, all standard Markov phylogenetic models treat alignment columns as evolving independently, whereas folded proteins evolve under pairwise epistatic constraints in which physically contacting or allosterically coupled residues co-vary to maintain three-dimensional structure [34–40]. We therefore trained 20-state regularized Potts Hamiltonians [35, 36] across Complex I, OXPHOS Complexes II–V, and ribosomal SSU + LSU alignments using exclusively the 107 bacterial proteomes (withholding all mitochondrial sequences during training) and projected pairwise couplings <em>J<sub>ij</sub>(a,b)</em> into the zero-sum gauge [36] (with Average Product Correction [37]). Because row and column sums of <em>J<sub>ij</sub></em><sup>ZS</sup> vanish identically, 100% of single-site amino-acid frequencies—and hence 100% of single-site AT/GC mutational bias—are absorbed into discarded one-body fields <em>h<sub>i</sub>(a)</em>. Benchmarking withheld jakobid mitochondrial complexes against 200 uniform random non-coevolving column-pair draws (|<em>i &minus; j</em>| &ge; 5) confirms strong preservation of ancestral bacterial two-body structural couplings (<strong>Table 6</strong>: <em>Z</em> = +108.19 for Complex I, +104.57 for Complexes II–V, and +71.56 for the ribosome). Scoring chimeric bacterium–mitochondrion pairwise compatibility across clades deprioritizes all AT-rich parasite and streamlined marine candidates—<em>Holosporales</em> (0.421), uncultured order Rs-D84 (0.362), <em>Rickettsiales</em> (0.536), and <em>Pelagibacterales</em> (0.538)—below the median and upper tier of free-living crown Alphaproteobacteria (median 0.602, upper tier 0.600–0.635; full free-living crown range 0.484–0.635; <strong>Figure 8C</strong>). Because inferred pairwise couplings reflect clade representation in the bacterial training set alongside physical contact epistasis [41], densely sampled crown orders (including <em>Iodidimonas</em>, which is strongly rejected in sequence topology tests; <strong>Table 2</strong>) score above sparsely sampled basal <em>Magnetococcia</em> ({potts_mag_score}); zero-sum Potts coevolution thus serves specifically as an independent, tree-free filter against AT-rich crown parasite hypotheses rather than a standalone tie-breaker on the basal stem.</p>
  <p><strong>Table 6. Zero-Sum Potts 2-Body Epistasis Preservation in Jakobid Mitochondria vs. 200 Random-Pair Nulls.</strong></p>
  {tbl6_html}
  {figs[8]}

  <h3 id="t-res-2-5">2.5 Conserved Signature Indels Across All 56 <em>Magnetococcia</em> Species Bracket Mitochondria as Sister to Crown Alphaproteobacteria</h3>
  <p>Even after accounting for branch-specific AT drift via 1D/2D-GFmix or isolating soluble proteins, continuous substitution models on mtDNA leave pre-<em>Magnetococcia</em> (H1) and post-<em>Magnetococcia</em> (H2) separated by a modest likelihood difference across a short Proterozoic internode (<strong>Table 2</strong>). To resolve H1 versus H2 independently of continuous amino-acid exchange matrices, branch-length estimation, and site-rate heterogeneity, we systematically scanned all 38 untrimmed MAFFT L-INS-i core alignments for Conserved Signature Indels (CSIs)—discrete multi-residue insertions or deletions bounded by conserved sequence blocks [14–17] (<strong>Table 7</strong>). Because early indel comparisons sampled only a single cultured magnetotactic strain (<em>Magnetococcus marinus</em> MC-1 [18, 19]) and could be vulnerable to lineage-specific secondary loss or unrepresentative sampling, we extracted and audited target orthologs across every species representative of class <em>Magnetococcia</em> in GTDB Release v232 (56 species spanning all 16 recognized families) together with Beta/Gammaproteobacteria and six distant non-Pseudomonadota bacterial phyla.</p>
  <p>This whole-class audit establishes a consistent two-stage cladistic bracket around the mitochondrial stem (<strong>Table 8</strong>, <strong>Figure 9</strong>). Three Stage-1 boundary indels in <em>atp1</em>, <em>cob</em>, and <em>atp6</em> separate external Beta/Gammaproteobacteria outgroups from the inclusive (<em>Magnetococcia</em> + Mitochondria + Crown Alphaproteobacteria) clade, with 100% of recovered <em>Magnetococcia</em> orthologs (0/53 <em>atp1</em>, 0/54 <em>cob</em>, and 0/54 <em>atp6</em> carrying the outgroup-specific insertions) matching mitochondria and crown Alphaproteobacteria. Crucially, three primary Stage-2 synapomorphies across two functionally unrelated macromolecular complexes—respiratory Complex I subunit <em>nad11</em> (NuoG: an 8-amino-acid deletion window containing a strict 6-residue core deletion) and small-subunit ribosomal protein <em>rps4</em> (uS4: a +2-residue Tyr-Pro insertion and an independent +1-residue Asn insertion)—are shared by 94.7–100% of mitochondria and crown Alphaproteobacteria (supported by a fourth secondary +1-residue Leu insertion in <em>nad11</em> at 12/13 = 92.3% in mitochondria and 75/80 = 93.8% in crown Alphaproteobacteria), whereas 100% of complete <em>Magnetococcia</em> orthologs across all 16 families (52/52 complete <em>nad11</em>; 0/49 <em>rps4</em> carrying the derived insertions) retain the ancestral unedited sequence shared with Beta/Gammaproteobacteria (13/13 = 100% ancestral undeleted block in <em>nad11</em>; 0/15 = 0% on <em>rps4</em> +1-aa Asn and 1/15 = 6.7% on <em>rps4</em> +2-aa Tyr-Pro) and audited distant bacterial phyla (3/5 [60%] and 4/5 [80%] retaining the ancestral undeleted block in <em>nad11</em>; 0/5 on <em>nad11</em> +1-aa Leu; <em>rps4</em> distant phyla not included in Table 8). Individual contig-edge inspection confirmed that the remaining three <em>Magnetococcia</em> assemblies lacking <em>nad11</em> coverage terminate at fragmented metagenome-assembled contig boundaries spanning both conserved flanks rather than carrying deletions, and that the sole exception among 80 crown Alphaproteobacteria retaining the ancestral <em>nad11</em> block (<em>Puniceispirillales</em> GCF_047717795.1) carries unmistakable gammaproteobacterial flanking motifs indicative of recent horizontal replacement.</p>
  <p><strong>Table 7. Stage-1 and Stage-2 Core-Panel CSI Discovery Scan (38 Untrimmed 130-Taxon Alignments; 1-Indexed Coordinates).</strong></p>
  {tbl7_html}
  <p><strong>Table 8. Exhaustive All-56 GTDB v232 <em>Magnetococcia</em> and Distant-Phyla Whole-Class CSI Validation (0-Indexed De Novo Re-Alignment Coordinates).</strong></p>
  {tbl8_html}
  {figs[9]}

  <h3 id="t-res-2-6">2.6 Mitochondrial Protein-Import Synteny, Supermatrices, and Processing Peptidases Independently Recover the Post-<em>Magnetococcia</em> Split</h3>
  <p>If H2 reflects the true organismal divergence of the mitochondrial endosymbiont rather than idiosyncratic evolution of bioenergetic or ribosomal genes, nuclear-encoded machinery repurposed from the bacterial cell envelope to import proteins across mitochondrial membranes, organize crista junctions, and cleave targeting presequences [61–70] should record the identical post-<em>Magnetococcia</em> split. We assembled a 324-entry cellular proteome resource drawing on EukProt v3 [72], UniProt [52], and GTDB/NCBI [49, 51], partitioned strictly prior to phylogenetic testing into a 221-proteome discovery panel (Cohort A: all 55 available GTDB v232 <em>Magnetococcia</em> proteomes, 36 crown Alphaproteobacteria, 40 bacterial outgroups, 23 Archaea, and 67 eukaryotes including the secondarily amitochondriate oxymonad <em>Monocercomonoides exilis</em> [71] as a negative control) and a 103-proteome out-of-sample confirmation panel (Cohort B: 18 Tier-1 <em>Magnetococcia</em> withheld from Cohort A supermatrices, 24 base-genus-disjoint crown Alphaproteobacteria, 19 outgroups across 10 additional bacterial phyla, 8 disjoint Archaea, and 34 disjoint-genus eukaryotes). Across this panel, the inner-membrane presequence translocase motor scaffold TimA/Tim44 (PF04280 [64]) is conserved prior to the <em>Magnetococcia</em> split—occurring in 33/34 (97.1%) Cohort A Tier-1 <em>Magnetococcia</em> (51/55 = 92.7% across all 55 Cohort A <em>Magnetococcia</em>), 17/18 (94.4%) Cohort B <em>Magnetococcia</em>, and 36/36 (100%) Cohort A plus 23/24 (95.8%) Cohort B crown Alphaproteobacteria within an ancestral <em>mltA</em>&ndash;<em>timA</em>&ndash;Fe-S chromosomal neighborhood (8/8 <em>Magnetococcia</em> and 6/8 crown Alphaproteobacteria vs. 0/6 sporadic outgroup homologs in NCBI GFF3 &plusmn;3-CDS audits). By contrast, sensitive C-terminal mitofilin profile-profile searches in HH-suite3 [73] paired with N-terminal transmembrane gating (benchmark alphaproteobacterial versus eukaryotic Mic60 HHalign probability = 99.4%, <em>E</em> = 6.3 &times; 10<sup>&minus;22</sup>) detect authentic &alpha;-Mic60 [13, 65–69] in 0/55 (0.0%) Cohort A and 0/18 (0.0%) Cohort B <em>Magnetococcia</em> (maximum probability 32.9% against the alphaproteobacterial &alpha;-Mic60 profile; 0/40 and 0/19 outgroups), compared with 22/36 (61.1%) Cohort A and 17/24 (70.8%) Cohort B crown Alphaproteobacteria—including younger crown magnetotactic genera such as <em>Magnetospirillum</em> within <em>Rhodospirillales</em> [69]—where 8/8 audited loci reside within the conserved <em>hemC/D</em>&ndash;&alpha;-Mic60&ndash;<em>hemY</em> heme-biosynthesis cluster (<strong>Figure 10A</strong>).</p>
  <p>To test continuous phylogenetic signal across bacterial-derived protein-import components independently of presence/absence characters, we concatenated six conserved import and chaperone subunits: outer-membrane &beta;-barrel assembly pore <em>Sam50</em>/BamA [61, 62], inner-membrane insertase <em>Oxa1</em>/YidC [78], motor anchor <em>Tim44</em>/TimA [64], J-domain co-chaperone <em>Pam18</em>/TimB [64], nucleotide-exchange factor <em>Mge1</em>/GrpE, and matrix pulling ATPase <em>mtHsp70</em>/DnaK [63]. To prevent abundant eukaryotic cytosolic or endoplasmic-reticulum Hsp70 paralogs from contaminating <em>mtHsp70</em>, we trained competing profile-HMMs anchored on Gupta's ~24-residue diderm DnaK insertion [14]; authentic bacterial-derived mitochondrial <em>mtHsp70</em> (median &Delta;Bitscore +181.3 bits) separates cleanly from cytosolic/ER Hsp70 paralogs (median &minus;188.3 bits) across 1,244 non-plastid eukaryotic PF00012 sequences by a 369.6-bit bimodal gulf, identifying authentic <em>mtHsp70</em> in 65/67 Cohort A and 32/34 Cohort B eukaryotes while returning 0/7 hits in amitochondriate <em>Monocercomonoides exilis</em> (<strong>Figure 11C</strong>). Furthermore, because certain deep-branching free-living anaerobic protists in EukProt v3 can only be propagated in xenic laboratory co-cultures with bacterial prey or symbionts whose mRNAs enter bulk transcriptomes, automated screening flagged exactly four co-cultured bacterial transcripts across two Tier-2 protist assemblies (<strong>Table 9</strong>: <em>Anaeramoeba ignava</em> carrying 83.9%-identical <em>Aliarcobacter</em> YidC, 58.3% <em>Spirochaeta</em> GrpE, and 89.4% <em>Desulfobacter</em> DnaK; and <em>Nutomonas longa</em> carrying 73.6% <em>Chitinophaga</em> DnaK), which otherwise disrupted eukaryotic monophyly in uncleaned matrices.</p>
  <p>Masking solely those four co-cultured bacterial transcripts yields a decontaminated six-gene import supermatrix (84 taxa &times; 2,702 amino acids; Core6_Clean in <strong>Table 10</strong> and <strong>Figure 10B</strong>) that restores 100/100 eukaryotic monophyly and recovers exact post-<em>Magnetococcia</em> placement (H2) across every phylogenetic method tested: unconstrained LG+C60+F+G4 PMSF (99.9% SH-aLRT / 100% UFBoot), six-state Dayhoff recoding [30] (93.9% SH-aLRT / 95% UFBoot), two-chain Bayesian PhyloBayes-MPI CAT-GTR+G4 (PP = 1.00, 260 cycles, burn-in 70, mean bipartition difference = 0.079), all 6/6 leave-one-gene-out five-gene jackknifes, and harmonized 10,000-replicate RELL AU topology tests (H2 ranked first, <em>p</em>-AU = 1.000, bp-RELL = 0.812; statistically rejecting pre-<em>Magnetococcia</em> H1 at <em>p</em> = 0.0041, sister-<em>Magnetococcia</em> H3 at <em>p</em> = 0.0089, <em>Pelagibacterales</em> H5 at <em>p</em> = 0.0307, <em>Rhodospirillales</em> H6 at <em>p</em> = 0.0017, and <em>Caulobacteridae</em> H7 at <em>p</em> = 0.0305). Because <em>mtHsp70</em> is the sole gene shared between this six-gene import panel and the 15-gene nuclear metabolic EGT dataset in Section 2.3, we repeated inference after removing <em>mtHsp70</em> altogether; the resulting strictly marker-disjoint five-gene matrix (<em>Sam50</em>, <em>Oxa1</em>, <em>Tim44</em>, <em>Pam18</em>, and <em>Mge1</em>; 2,094 amino acids, sharing zero loci with any mtDNA, nuclear-EGT, or rRNA alignment; Core5_NoHsp70 in <strong>Figure 10B</strong>) likewise recovers exact H2 in unconstrained LG+C60+F+G4 PMSF (69.0% SH-aLRT / 48% UFBoot primary; 99.5% / 67% in clean-room replication) and ranks H2 first in AU tests (<em>p</em>-AU = 1.000, bp-RELL = 0.813) while rejecting H1 (<em>p</em> = 0.0307), <em>Rickettsiales</em> H4 (<em>p</em> = 0.0478), H5 (<em>p</em> = 0.0414), H6 (<em>p</em> = 0.0086), and H7 (<em>p</em> = 0.0208).</p>
  <p>Presequence cleavage machinery provides a third independent import-system test. Two-domain M16AB metallopeptidases (PF00675 + PF05193, ancestral to the mitochondrial Matrix Processing Peptidase, MPP [70]) are absent across all 31 Archaea (0/23 Cohort A, 0/8 Cohort B) and amitochondriate <em>Monocercomonoides</em> (0/1), yet present in 100% of Tier-1 <em>Magnetococcia</em> (34/34 Cohort A, 18/18 Cohort B) and 83.3% of crown Alphaproteobacteria, confirming bacterial endosymbiotic ancestry (<strong>Figure 11A</strong>). In the 123-sequence LG+C60+F+G4 PMSF phylogeny (362 trimmed amino acids; <strong>Figure 11B</strong>), all 66/66 mitochondrial MPP&alpha;/MPP&beta; (and respiratory Complex III Core1/Core2) sequences—comprising 33 catalytic HxxEH+ and 33 regulatory clamp subunits (99.9/100 monophyly)—unite exclusively with 17 crown Alphaproteobacteria at 96.3% SH-aLRT / 97% UFBoot while excluding all 20/20 <em>Magnetococcia</em> sequences in the phylogeny (0/20 nested within the clade; 14 canonical HxxEH+ <em>Magnetococcia</em> form an external clade at 99.2/99). Every import and processing endpoint replicates independently across the 103 held-out Cohort B proteomes (<strong>Table 11</strong>, <strong>Figure 11D</strong>), where the 69-taxon disjoint six-gene AU test retains H2 (&Delta;lnL = 0.90, highest bp-RELL = 0.410, <em>p</em>-AU = 0.568) and rejects <em>Rickettsiales</em> (<em>p</em> = 0.0231), <em>Rhodospirillales</em> (<em>p</em> = 0.0037), and <em>Caulobacteridae</em> (<em>p</em> = 0.0036).</p>
  <p><strong>Table 9. Automated Xenic Co-Culture Bacterial Transcript Quarantine Audit.</strong></p>
  {tbl9_html}
  <p><strong>Table 10. Decontaminated Six-Gene Import Supermatrix (Core6_Clean) Harmonized H1&ndash;H8 AU Topology Tests (84 Taxa &times; 2,702 aa, LG+C60+F+G4).</strong></p>
  {tbl10_html}
  {figs[10]}
  <p><strong>Table 11. Out-of-Sample Cohort A (221 Proteomes) vs. Disjoint Cohort B Confirmation Set (103 Proteomes) Biological Replication Summary.</strong></p>
  {tbl11_html}
  {figs[11]}

  <h3 id="t-res-2-7">2.7 Multi-Complex Respiratory Innovations, Aerobic Loss Controls, and a Vitamin B<sub>12</sub> Switch Refute Wholesale Secondary Gene Loss in <em>Magnetococcia</em></h3>
  <p>To test directly whether missing mitochondrial traits in extant microaerophilic <em>Magnetococcia</em> reflect secondary reductive gene loss rather than post-<em>Magnetococcia</em> evolutionary innovation, we exploited a sharp comparative-genomic prediction. Ancient respiratory subunits that originated prior to Alphaproteobacteria and were secondarily deleted in microaerophilic <em>Magnetococcia</em> must remain distributed across external non-alphaproteobacterial outgroup phyla (Beta-, Gamma-, and other diderm bacteria). Conversely, genuine evolutionary innovations that arose along the post-<em>Magnetococcia</em> (H2) stem immediately preceding mitochondriogenesis should be absent not only from all 55 <em>Magnetococcia</em> and all 31 Archaea, but also from distant bacterial outgroup phyla (save for rare, phylogenetically nested horizontal exports out of crown Alphaproteobacteria). We tested this contrast across all 306 unique cellular proteomes (324 Cohort A and disjoint Cohort B entries; within Cohort A's 67 eukaryotes, the 59 aerobic mitochondriate eukaryotes are tallied separately from 7 anaerobic reduced-MRO protists and 1 amitochondriate <em>Monocercomonoides exilis</em> so natural MRO respiratory reduction does not confound aerobic prevalence) using 16 official EBI InterPro/Pfam-A profile HMMs evaluated at curator-defined gathering thresholds, paired with 11 unrooted single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies (<strong>Tables 12–13</strong>, <strong>Figure 12</strong>).</p>
  <p>Four classical aerobic respiratory markers (Class II)—cytochrome <em>c</em> oxidase subunit II transmembrane domain (<em>COX2_TM</em>, PF02790), copper-chaperone assembly factors <em>COX11</em>/CtaG (PF04442) and <em>SURF1</em> (PF02104), and succinate dehydrogenase cytochrome <em>b</em> subunit <em>SDHC</em> (PF01127)—display the textbook footprint of genuine secondary loss in microaerophilic <em>Magnetococcia</em>. All four are absent from 0/34 Tier-1 high-quality Cohort A and 0/18 Cohort B <em>Magnetococcia</em> (with a single Tier-2 MAG encoding <em>COX2_TM</em>, 1/55), widespread across crown Alphaproteobacteria (79.2–100.0%), and confirmed as crown-alphaproteobacterial + mitochondrial in unrooted single-gene maximum-likelihood trees (<em>COX2_TM</em> 97.0% SH-aLRT / 98% UFBoot excluding the lone Tier-2 MAG and all 24 outgroups; <em>COX11</em> 98.9/100; <em>SURF1</em> 87.1/97; <em>SDHC</em> nested inside crown Alphaproteobacteria at 86.3/90)—yet all four remain prevalent across diverse bacterial outgroup phyla (10.0–55.0% in Cohort A; up to 42.1% in Cohort B; <strong>Figure 12A</strong>).</p>
  <p>In stark contrast, seven supernumerary mitochondrial bioenergetic and assembly domains (Class I)—spanning Complex I iron-sulfur scaffold C-terminus (<em>NDUFS1</em> C-term, PF09326) and accessory subunits <em>NDUFA12</em>/NDUFAF2 (PF05071) and <em>NDUFS4</em> (PF04800) [79, 80], Complex V F<sub>1</sub> assembly chaperone <em>ATP12</em>/ATPAF2 (PF07542 [81]), Complex III–IV respirasome stabilization factor <em>HIGD1A</em>/HIG1N (PF04588 [82, 83]), ubiquinone-biosynthesis lipid-binding protein <em>COQ9</em> (PF08511 [84]), and Complex II flavination chaperone <em>SDHAF4</em>/Sdh8 (PF07896 [85])—are present in 0/55 (0.0%) Cohort A and 0/18 (0.0%) Cohort B <em>Magnetococcia</em>, 0/31 Archaea, and 0/1 amitochondriate <em>Monocercomonoides exilis</em>, while reaching 75.0–100.0% in Cohort A crown Alphaproteobacteria (two-sided Fisher's exact <em>p</em> = 3.5 &times; 10<sup>&minus;26</sup> to 9.6 &times; 10<sup>&minus;16</sup>), 70.8–91.7% in base-genus-disjoint Cohort B crown Alphaproteobacteria (<em>p</em> = 5.4 &times; 10<sup>&minus;10</sup> to 2.3 &times; 10<sup>&minus;6</sup>), and 17–31 major eukaryotic phyla and supergroup lineages. Crucially, five of these seven domains (<em>NDUFS1</em> C-term, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, and <em>HIGD1A</em>) occur in 0/59 (0.0%) bacterial outgroups across both Cohort A (0/40) and Cohort B (0/19 across 10 additional phyla), yielding strictly alphaproteobacteria-exclusive phylogenies (97–100% UFBoot eukaryotic monophyly on four loci and 100.0/63 on <em>NDUFS1</em> C-term; <strong>Table 13</strong>, <strong>Figure 12B</strong>). The remaining two markers appear in just 1/59 bacterial outgroups (0/19 in Cohort B): in <em>COQ9</em>, the lone outgroup homolog (<em>Legionella pneumophila</em>) nests within a crown alphaproteobacterial subclade while mitochondria and 22 crown Alphaproteobacteria form a well-supported clade excluding it (83.4/70), whereas the short, rapidly evolving chaperone <em>SDHAF4</em> shows weak single-gene phylogenetic resolution (78.0% SH-aLRT / 38% UFBoot for the Crown Alpha + mitochondrial union; 84.3/38 for the largest pure-eukaryotic subclade; 0/11 markers display non-alphaproteobacterial HGT into eukaryotes).</p>
  <p>An independent, mitochondria-free bacterial metabolic transition along the same post-<em>Magnetococcia</em> internode corroborates the ecological polarity of these respiratory innovations (Class III; <strong>Table 12</strong>, <strong>Figure 12A</strong>). The ancestral oxygen-independent cobalamin ring-contraction enzyme <em>CbiG_mid</em> (PF11761 [87]) is conserved across 35/55 (63.6%) Cohort A (22/34 Tier-1) and 12/18 (66.7%) Cohort B <em>Magnetococcia</em> alongside 13/59 external bacterial outgroups (17.5% Cohort A, 31.6% Cohort B), but is virtually absent from crown Alphaproteobacteria (1/36 = 2.8% Cohort A, 0/24 = 0.0% Cohort B; Fisher's exact <em>p</em> = 7.1 &times; 10<sup>&minus;10</sup> and 1.7 &times; 10<sup>&minus;6</sup>). Synchronously on that post-<em>Magnetococcia</em> stem, crown Alphaproteobacteria switched to the oxygen-dependent cobalamin cobaltochelatase subunits <em>CobT</em> (PF06213) and <em>CobS_N</em> (PF12556) [86, 87] (0/55 <em>Magnetococcia</em> and 1/59 outgroups vs. 83.3% Cohort A and 87.5–91.7% Cohort B crown Alphaproteobacteria) and gained the unidirectional F<sub>1</sub>-ATPase inhibitory subunit &zeta; (PF07345 [88, 89]; 0/55 <em>Magnetococcia</em>, 0/59 outgroups vs. 69.4% Cohort A and 83.3% Cohort B) and the cell-cycle transcriptional regulator <em>GcrA</em> (PF07750 [90, 91]; 0/55 <em>Magnetococcia</em>, 0/59 outgroups vs. 77.8% Cohort A and 79.2% Cohort B), with sporadic 2–7% detections of bacterial Class III domains in xenic EukProt transcriptomes reflecting co-cultured bacteria (0/1 in axenic <em>Monocercomonoides</em>).</p>
  <p><strong>Table 12. Multi-Complex OXPHOS Innovations (Class I), Aerobic Secondary-Loss Controls (Class II), and Ecological Switch Markers (Class III) Across 324 Cellular Proteomes (Cohort A [incl. 59 Aerobic Mito Euk + 7 Reduced-MRO + 1 <em>Monocercomonoides</em> = 67 Euk; Archaea 0/23 A and 0/8 B Across All 7 Class I Markers] and Disjoint Cohort B).</strong></p>
  {tbl12_html}
  <p><strong>Table 13. Unrooted Single-Gene IQ-TREE 3 PMSF LG+C20+F+G4 Phylogeny Audit Across All 11 Mitochondrial Class I and Class II Markers.</strong></p>
  {tbl13_html}
  {figs[12]}

  <h2 id="t-limits">3. Discussion</h2>
  <p>Across six independent molecular and biophysical lines of inquiry, our analyses confirm prior exclusions of modern crown alphaproteobacterial orders [1, 2]—including <em>Rickettsiales</em> [3, 9, 10], <em>Pelagibacterales</em> [8], HIMB59, <em>Holosporales</em>, <em>Rhodospirillales</em>, and <em>Iodidimonas</em> [4]—and provide substitution-model-free, syntenic, and proteome-scale corroboration of hypothesis H2, the post-<em>Magnetococcia</em> sister-group relationship to crown Alphaproteobacteria first favored by Mu&ntilde;oz-G&oacute;mez, Susko, Roger, and colleagues using MAM60 + GFmix and Mic60 homology [1, 13, 67, 69]. Crucially, whereas continuous amino-acid substitution models applied to mitochondrial-encoded proteins leave pre-<em>Magnetococcia</em> (H1) and post-<em>Magnetococcia</em> (H2) closely poised across a short Proterozoic stem, discrete characters and orthogonal nuclear-encoded systems convergently resolve the post-<em>Magnetococcia</em> branching order: three primary derived Stage-2 Conserved Signature Indels in <em>nad11</em> and <em>rps4</em> unite mitochondria with crown Alphaproteobacteria to the exclusion of all 56 GTDB v232 <em>Magnetococcia</em> species across 16 families; the chromosomal-synteny staircase from pre-<em>Magnetococcia</em> TimA to post-<em>Magnetococcia</em> &alpha;-Mic60 holds across 324 proteomes; decontaminated six-gene and strictly marker-disjoint five-gene protein-import supermatrices recover H2 across maximum-likelihood, recoded, and Bayesian CAT-GTR engines while statistically rejecting H1 and H3; matrix processing peptidase (MPP) unites all 66 mitochondrial subunits with crown Alphaproteobacteria to the exclusion of all 20 <em>Magnetococcia</em> homologs; and GC-balanced nuclear-relocated metabolic enzymes together with water-soluble mtDNA proteins independently recover H2.</p>
  <p>Our diagnostic controls also clarify why deep mitochondrial phylogenetics remained contentious across recent sequence-based studies [1–4]. By incorporating an uncultured GC-balanced member of <em>Rickettsiales</em> (family JABCZZ01, 51.8% GC), we observed standard time-stationary profile mixtures (LG+C60 and ELM+C60) split an established bacterial order in two strictly along base-composition lines. Two-dimensional exponential profile tilting (2D-GFmix) and biophysical gene partitioning reveal two distinct underlying forces: genome-wide A+T mutational drift acts across branches (+{f2_gc_gain_min} to +{f2_gc_gain_max} lnL gain under 1D branch-wide GC tilting), whereas hydrophobic amino-acid restriction acts locally at membrane-spanning sites (&minus;{f2_hyd_pen_min} to &minus;{f2_hyd_pen_max} lnL penalty relative to stationary C60 if tilted uniformly across branches) and exacerbates convergent FYMINK enrichment in the 13 transmembrane mtDNA subunits. Moreover, frozen-backbone graft surgery shows that post-hoc branch-heterogeneous rescoring cannot repair topological fractures already locked into a stationary backbone, while posterior predictive checks demonstrate that even infinite site-mixture Bayesian models (CAT-GTR+G4, compositional <em>Z</em> = +32.78) cannot fully absorb two billion years of organellar AT drift. Within this methodological landscape, 20-state zero-sum-gauge Potts Direct Coupling Analysis provides a complementary, tree-free filter that strips 100% of single-site base composition and independently deprioritizes AT-rich crown parasite hypotheses.</p>
  <p>Directly benchmarking multi-complex OXPHOS domain distributions against aerobic loss controls strongly refutes wholesale secondary reductive gene loss in microaerophilic <em>Magnetococcia</em> as an alternative explanation for post-<em>Magnetococcia</em> synapomorphies. Viewed in isolation, the absence of &alpha;-Mic60 across all 55 <em>Magnetococcia</em> proteomes could be explained either by a single evolutionary gain on the H2 stem (one parsimony step) or by an earlier gain followed by loss along the <em>Magnetococcia</em> stem (two steps). Comparing Class II aerobic controls (<em>COX2_TM</em>, <em>COX11</em>, <em>SURF1</em>, and <em>SDHC</em>) with Class I supernumerary OXPHOS innovations [79–85] demonstrates that genuine secondary loss in <em>Magnetococcia</em> leaves a clear 10–55% retention footprint across external bacterial outgroup phyla. By contrast, seven multi-complex mitochondrial OXPHOS domains (<em>NDUFS1</em> C-term, <em>NDUFA12</em>, <em>NDUFS4</em>, <em>ATP12</em>, <em>HIGD1A</em>, <em>COQ9</em>, and <em>SDHAF4</em>) plus &alpha;-Mic60—together with four bacterial ecological and cell-cycle switch markers (<em>CobT</em>, <em>CobS_N</em>, F<sub>1</sub>-ATPase inhibitor &zeta;, and <em>GcrA</em> [86–91])—are all absent across all 55 <em>Magnetococcia</em> and virtually absent across 59 diverse bacterial outgroups (0/59 for five OXPHOS markers, &zeta;, and <em>GcrA</em>; 1/59 for the remainder). Invoking secondary loss would require evolving or assembling twelve distinct bioenergetic, crista-shaping, cobalamin, and cell-cycle modules immediately prior to the <em>Magnetococcia</em> split and synchronously deleting 100% of them in the <em>Magnetococcia</em> ancestor without leaving a single remnant across 16 extant families—and still could not account for the gene-loss-immune phylogenies of shared import proteins (Core6, Core5, and MPP) or the derived Stage-2 indels inside universally retained <em>nad11</em> and <em>rps4</em>.</p>
  <p>Placing the mitochondrial ancestor immediately after <em>Magnetococcia</em>—coincident with the loss of oxygen-independent cobalamin ring contraction (<em>CbiG</em>) and the switch to oxygen-dependent cobaltochelatase (<em>CobST</em>) [86, 87] alongside acquisition of crista-junction organizer &alpha;-Mic60 [67, 69], unidirectional ATP-hydrolysis inhibitor &zeta; [88, 89], Complex III–IV respirasome factor <em>HIGD1A</em> [82, 83], ubiquinone-delivery protein <em>COQ9</em> [84], and supernumerary Complex I, II, and V assembly subunits [79–81, 85]—yields a coherent physiological portrait of the proto-mitochondrial lineage. Rather than descending from an obligate intracellular energy parasite or an obligately microaerophilic magnetotactic coccus, the alphaproteobacterial ancestor of mitochondria emerged from an aerobically upgraded, crista-capable free-living stem lineage that had already remodeled its respiratory supercomplexes, cobalamin biosynthesis, and ATP-synthase regulation for oxic or dynamically oxygenated Proterozoic habitats prior to eukaryogenesis [1, 5, 6, 13, 69].</p>
  <p>Several methodological limitations and boundaries of inference merit explicit emphasis. First, following Mu&ntilde;oz-G&oacute;mez et al. [1], 1D and 2D-GFmix evaluate fixed candidate topologies rather than performing full non-stationary tree search across NNI/SPR rearrangements, making monophyletic-order constraint design essential. Second, among the 15 retained nuclear-relocated metabolic enzymes (6,325 amino acids), three loci (<em>iscU</em>, <em>nuoE</em>, <em>nuoF</em>) resolve strict single-gene alphaproteobacterial monophyly whereas twelve exhibit deep proteobacterial or mixed single-gene signal (consistent with single-gene quartet discordance in ASTRAL-IV [57] coalescent summaries), and unconstrained nuclear-EGT search requires Q.pfam+C60+F+R6 (+2,300 lnL over LG+C60) to overcome residual attraction. Third, zero-sum Potts chimeric scores reflect clade representation and phylogenetic covariance in the 107-bacterium training alignment alongside physical contact epistasis [41], while raw excess pair identity is inflated at deep divergences by across-site rate variance and must not be used as a sister-group distance. Fourth, Bayesian CAT-GTR chains were run on a computationally tractable 38-taxon &times; 2,500-site subsample of the 38-gene mtDNA alignment (600 cycles, mean bipartition difference 0.0597, uniting Mitochondria + Crown Alphaproteobacteria at PP = 1.00 with Non-<em>Rickettsiales</em> core-crown PP = 0.84 in primary chains and direct H2 PP = 0.52 at maxdiff = 0.39 in clean-room chains) and the 84-taxon six-gene import matrix (260 cycles, burn-in 70, mean difference 0.079, PP = 1.00 for H2), and AliSim controls simulated stationary branch-length heterogeneity across H1 and H4 rather than forward non-stationary AT drift. Finally, short single-gene alignments naturally exhibit bounded phylogenetic power—<em>SDHAF4</em> yields 78.0% SH-aLRT / 38% UFBoot for the Crown Alpha + mitochondrial union (84.3/38 pure-eukaryotic subclade) in single-gene ML despite its stark 0/55 <em>Magnetococcia</em> and 1/59 outgroup prevalence, and single-locus MPP (362 amino acids) excludes 20/20 <em>Magnetococcia</em> (96.3/97) without resolving internal crown-order relationships—while on the six-gene import alignment <em>Rickettsiales</em> (H4) remains inside the 95% AU confidence set (&Delta;lnL = 44.0, <em>p</em>-AU = 0.166 primary; &Delta;lnL = 53.3, <em>p</em>-AU = 0.120 in clean-room replication) before being rejected outright on the strictly marker-disjoint five-gene import alignment (<em>p</em> = 0.0478 primary; <em>p</em> = 0.0260 clean-room) and the disjoint Cohort B confirmation set (<em>p</em> = 0.0231 primary).</p>

  <h2 id="t-methods">4. Materials and Methods</h2>

  <h4>4.1 Taxonomic Sampling and Genomic Cohorts</h4>
  <p>Prokaryotic reference assemblies for the primary mitochondrial-encoded, nuclear-EGT, and rRNA analyses were selected programmatically from GTDB Release v232 metadata (878,998 bacterial genomes [49]) using CheckM2 quality thresholds [50] of completeness &ge;88.0% (&ge;75.0% for rare monotypic orders) and contamination &le;3.0% (up to 340 contigs), sampling one to six species representatives across all 31 named and 20 major uncultured Alphaproteobacteria orders (87 crown Alphaproteobacteria total, including three <em>Iodidimonas</em> species within <em>Sphingomonadales</em>, four <em>Pelagibacterales</em> plus two <em>HIMB59</em>, seven <em>Holosporales</em> sensu lato [three <em>Holosporales</em> s.s., two <em>Paracaedibacterales</em>, and two <em>Caedimonadales</em>], and six <em>Rickettsiales</em> deliberately pairing five canonical AT-rich species [30–35% GC] with uncultured GC-balanced family JABCZZ01 [GCA_035765535.1, 51.8% GC]), five basal class <em>Magnetococcia</em> representatives (<em>Magnetococcales</em>), and 15 outgroup representatives comprising 11 Gammaproteobacteria (including three <em>Burkholderiales</em>), three Zetaproteobacteria, and one uncultured class MNWR01 genome (107 bacterial taxa total; assemblies retrieved via NCBI Datasets CLI [51] and unannotated metagenome-assembled genomes translated deterministically with Prodigal v2.6.3 [75]). These were paired with 23 slow-evolving eukaryotic mitochondrial genomes (22 NCBI RefSeq records plus GenBank/DDBJ record LC369600.1 for <em>Ophirina amphinema</em>) anchored on 7 gene-rich jakobid protists (<em>Andalucia godoyi</em>, <em>Reclinomonas americana</em>, <em>Jakoba libera</em>, <em>Jakoba bahamiensis</em>, <em>Seculamonas ecuadoriensis</em>, <em>Histiona aroides</em>, and <em>Ophirina amphinema</em> [7]) alongside 16 slow-evolving representatives across Discoba, Amoebozoa, Archaeplastida, Cryptista, Stramenopiles, Malawimonadida, CRuMs (<em>Diphylleia rotans</em>), and basal Opisthokonta (130 taxa total).</p>
  <p>Three additional cohorts were assembled for cross-compartment and whole-class testing: (i) 12 plastid-free eukaryotic UniProt Reference Proteomes [52] screened across Opisthokonta, Amoebozoa, Discoba, Stramenopiles, and Alveolata for nuclear metabolic EGT analyses, of which 10 eukaryotes (excluding <em>Naegleria gruberi</em> and <em>Tetrahymena thermophila</em>) and 105 bacteria (excluding both Rs-D84 MAGs) passed the &ge;6/15-gene supermatrix occupancy gate (115 concatenated taxa); (ii) all 56 species representatives of class <em>Magnetococcia</em> in GTDB v232 (spanning all 16 families) plus 6 distant non-Pseudomonadota bacterial phyla for whole-class CSI validation; and (iii) 306 unique cellular proteomes (324 cohort entries across EukProt v3 [72], UniProt [52], and GTDB/NCBI [49, 51]) for protein-import, MPP, and OXPHOS/cobalamin analyses, partitioned prior to tree inference into Cohort A (221 proteomes: all 55 available GTDB v232 <em>Magnetococcia</em> proteomes [34 Tier-1 high-quality + 21 Tier-2 MAGs], 36 crown Alphaproteobacteria, 40 bacterial outgroups, 23 Archaea, and 67 eukaryotes comprising 59 aerobic mitochondriate eukaryotes, 7 anaerobic reduced-MRO protists, and amitochondriate negative control <em>Monocercomonoides exilis</em> [71]) and Cohort B (103 confirmation proteomes with 0% supermatrix overlap: 18 held-out Tier-1 <em>Magnetococcia</em>, 24 base-genus-disjoint crown Alphaproteobacteria, 19 outgroups spanning 10 new bacterial phyla, 8 disjoint Archaea, and 34 disjoint-genus eukaryotes).</p>

  <h4>4.2 Ortholog Extraction, Paralog Filtering, Alignment, and Compositional Diagnostics</h4>
  <p>Thirty-nine core jakobid-anchored mitochondrial protein markers—pre-classified by biophysical localization into soluble Complex I/II/V peripheral subunits (<em>nad7</em>, <em>nad9</em>, <em>nad10</em>, <em>nad11</em>, <em>sdhB</em>, <em>atp1</em>), hydrophobic transmembrane OXPHOS subunits (<em>nad1</em>–<em>nad6</em>, <em>nad4L</em>, <em>cob</em>, <em>cox1</em>–<em>cox3</em>, <em>atp6</em>, <em>atp9</em>), ribosomal and translation proteins (<em>rpl2</em>, <em>rpl5</em>, <em>rpl6</em>, <em>rpl14</em>, <em>rpl16</em>, <em>rps2</em>–<em>rps4</em>, <em>rps7</em>, <em>rps8</em>, <em>rps10</em>–<em>rps14</em>, <em>rps19</em>, <em>tufA</em>), bacterial-type RNA polymerase (<em>rpoB</em>, <em>rpoC</em>), and translocase <em>secY</em>—were extracted via a two-round competitive HMMER v3.4 [59] protocol (<em>E</em> &le; 10<sup>&minus;10</sup>). All marker profile-HMMs were concatenated into a single competitive library so each protein was assigned exclusively to its highest-bitscore marker, preventing cross-paralog capture among homologous Complex I antiporter subunits (<em>nad2/nad4/nad5</em>), ATPase catalytic/flagellar paralogs (<em>atp1/atpD/fliI</em>), and heme-copper oxidases. Round-1 seed hits were re-aligned across balanced GC/AT clades to build taxonomically balanced Round-2 HMMs. Ortholog sets were aligned with MAFFT v7.526 L-INS-i (<code>--localpair --maxiterate 1000</code> [58]); on preliminary single-gene ML trees, terminal branch-length outliers using robust dispersion &sigma; = max(1.4826 &times; MAD, 0.05) were pruned when <em>Z</em> &gt; 4.5 and branch length &gt; 1.5 in prokaryotes or <em>Z</em> &gt; 5.5 and branch length &gt; 2.5 in mitochondria (together with a &ge;0.85 mitochondrial clade-purity check); and loci failing &ge;50% taxon occupancy, &ge;4 eukaryotes, or &ge;60 trimmed columns (excluding only <em>secY</em>, encoded by &lt;4 sampled mtDNAs, while retaining <em>atp9</em> at 69 trimmed residues) were removed, leaving 38 clean markers (25 water-soluble, 13 transmembrane). Alignments were trimmed in parallel with BMGE v1.12 (<code>-m BLOSUM30 -h 0.55 -g 0.4</code> [60]; 10,955 concatenated sites; 7,257 soluble sites; 3,698 transmembrane sites) and ClipKIT v2.17.0 (<code>-m smart-gap</code> [74]). Taxon-level amino-acid PCA, GARP/FYMINK ratios, RCFV [32], &chi;&sup2; stationarity tests, per-column &chi;&sup2; compositional-heterogeneity rankings (stripping the top 10%, 20%, 30%, and 40% biased sites), empirical-Bayes site-rate rankings (<code>--rate</code> on M1, stripping the fastest 20% and 40% sites), and 4-state SR4 [29] and 6-state Dayhoff [30] recodings were computed programmatically.</p>

  <h4>4.3 Maximum-Likelihood Phylogenomics, Perturbation Suite, 1D/2D-GFmix, and Parametric Simulations</h4>
  <p>Maximum-likelihood phylogenies were inferred in IQ-TREE v3.1.4 [54] (random seed 42; 1,000 ultrafast bootstrap [UFBoot] and 1,000 SH-aLRT replicates) across baseline LG+F+G4 (M1), two-round iterative posterior mean site frequency mixture LG+C60+F+G4 PMSF [25] (M2a guide M1; M2b guide M2a, preventing guide-tree circularity), eukaryotic linked-exchangeability mixture ELM+C60+G4 [23, 26] (M2c), unlinked heterotachy mixture GHOST LG+FO*H4 [27] (M3), and ClipKIT-trimmed LG+C20+F+G4 PMSF (M4), followed by 29 systematic perturbations across biophysical gene subsets, clade/outgroup jackknifes, random 50% taxon subsamples, and site-stripped/recoded matrices (inferred under LG+C20+F+G4 PMSF <code>--fast</code> with 1,000 SH-aLRT replicates across the 28 amino-acid perturbations G01–C06, and 4-state SR4 GTR+G4 for C07). For formal hypothesis testing, constrained ML trees enforcing bacterial order monophyly across H1–H10 were optimized under LG+C60+F+G4 and GHOST and evaluated via 10,000-replicate RELL bootstrap KH, SH, expected likelihood weight (c-ELW), and AU tests [31].</p>
  <p>Branch-heterogeneous 1D-GFmix log-likelihoods (C60+F+G4+GFmix) were computed using the GFmix C/R engine (commit <code>aafc235</code> [1, 77]; compiled with <code>gcc -O3</code>) by extracting the Gamma shape parameter &alpha; and 61 C60+F mixture weights from full-mixture IQ-TREE reports and rooting candidate topologies cleanly across the outgroup bipartition (<code>treecns</code>/<code>rert</code>). For 2D-GFmix, each branch <em>b</em> and profile class <em>c</em> &isin; {{1..61}} was tilted via the strictly convex two-parameter exponential family &pi;<sub><em>bc</em></sub>(<em>a</em>) &prop; &pi;<sub><em>c</em></sub>(<em>a</em>) exp(&theta;<sub><em>b</em>,GC</sub> <em>g</em>(<em>a</em>) + &theta;<sub><em>b</em>,Hyd</sub> <em>h</em>(<em>a</em>)) matching empirical branch GARP/FYMINK and Kyte–Doolittle hydropathy ratios and scored via <code>alpha_est_mix_rt</code> across 0D stationary, 1D-GC, 1D-hydropathy, and joint 2D models. Frozen-backbone graft surgery detached the 23-taxon mitochondrial clade from the M2b backbone and re-grafted it onto ten candidate edges (G1–G10) without altering internal bacterial splits, evaluating completed log-likelihoods across LG+C60+F+G4, EX_EHO+F+R4 [24], and 1D-GFmix (two additional free-rate C60 variants, Q.pfam+C60+F+R4 and WAG+C60+F+R4, exceeded the 24 GiB virtual-memory cap). Parametric LBA controls were simulated in IQ-TREE 3 AliSim [55] (<em>n</em> = 3 replicates each for H1 and H4 = 6 simulated 130-taxon alignments under stationary LG+C60+F+G4, preserving empirical branch lengths and gap masks) and re-inferred under LG+F+G4 and LG+C60+F+G4 PMSF.</p>

  <h4>4.4 Nuclear-Encoded Metabolic EGT, 16S+23S rRNA, Coalescent, Bayesian CAT-GTR, and Non-Reversible Rooting</h4>
  <p>For the nuclear metabolic EGT dataset, 20 reviewed soluble Human MitoCarta 3.0 [53] proteins were queried against the 12 plastid-free eukaryotic Reference Proteomes and 107 GTDB bacteria; single-gene ML trees were audited to remove deep bacterial paralogs (<em>atpD</em>, <em>clpX</em>), non-alphaproteobacterial horizontal transfer (<em>pdhA</em> [11, 12]), and low-occupancy loci (&lt;5 clean eukaryotes: <em>clpP</em>, <em>nuoI</em>), leaving 15 soluble markers (3 strict single-gene alphaproteobacterial + 12 deep/mixed proteobacterial loci; 115 taxa passing &ge;6/15-gene occupancy &times; 6,325 BMGE <code>-g 0.4</code> trimmed amino acids) analyzed under Q.pfam+C60+F+R6 PMSF, LG+C60+F+G4 AU tests, and 1D-GFmix. Bacterial 16S and 23S rRNA genes were extracted from genome assemblies using Barrnap v1.10.6 [76], paired with RefSeq mitochondrial SSU and LSU rRNAs, aligned with MAFFT, trimmed with BMGE <code>-g 0.4</code> (116 taxa &times; 3,549 nucleotides), and evaluated under GTR+F+I+R4, UNREST+FO+R4, RY-recoding, GHOST, and H1–H9 RELL AU tests. Multi-gene quartet coalescent species trees were inferred in ASTER v1.25 / ASTRAL-IV v1.25.4.8 (with CASTLES-2 branch lengths [57]) across the 38 mtDNA single-gene ML trees and 17 pre-concatenation nuclear-EGT single-gene ML trees (119 taxa). Infinite-mixture Bayesian MCMC was conducted in PhyloBayes-MPI v1.9 [56] under <code>-cat -gtr -dgam 4</code> across two independent chains (600 cycles per chain, 150 burn-in, assessed via <code>bpcomp</code>) on a balanced 38-taxon &times; 2,500-site subsample of the 38-gene BMGE mtDNA supermatrix, followed by posterior predictive compositional and biochemical-diversity simulations (<code>readpb_mpi -comp</code> and <code>-div</code>). Outgroup-free rooting was tested on ingroup-only alignments using amino-acid NONREV+G4 and 4-state SR4 UNREST+FO+G4 with 1,000 rootstrap replicates (<code>-B 1000</code> [28]).</p>

  <h4>4.5 Zero-Sum-Gauge Potts Direct Coupling Analysis</h4>
  <p>Concatenated alignments were grouped into three physical macromolecular assemblies—Complex I (NADH dehydrogenase), OXPHOS Complexes II–V, and Ribosome (SSU + LSU)—and trained exclusively on the 107 bacterial proteomes with all 23 mitochondrial proteomes withheld. Within each complex, polymorphic columns with &le;25% gaps and &le;95% single-residue identity were filtered by dropping the lowest-entropy 5% and retaining the next &le;320 moderate-entropy columns per complex, reweighted at an 80% sequence-identity threshold, and regularized with a 21-state uniform pseudocount &lambda; = 0.5 [35]. Adding a small diagonal ridge (+10<sup>&minus;3</sup> <em>I</em>) and inverting the regularized amino-acid covariance matrix <em>C<sub>ij</sub>(a,b) = f<sub>ij</sub>(a,b) &minus; f<sub>i</sub>(a)f<sub>j</sub>(b)</em> yielded mean-field couplings <em>J<sub>ij</sub> = &minus;C<sub>ij</sub></em><sup>&minus;1</sup>, which were projected over the 20 standard amino acids into the zero-sum gauge <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>a,b</em>) = <em>J<sub>ij</sub></em>(<em>a,b</em>) &minus; <em>J&#772;<sub>ij</sub></em>(<em>a,&middot;</em>) &minus; <em>J&#772;<sub>ij</sub></em>(<em>&middot;,b</em>) + <em>J&#772;<sub>ij</sub></em>(<em>&middot;,&middot;</em>) [36] so all row and column marginals equal zero. Frobenius norms for sequence separation |<em>i &minus; j</em>| &ge; 5 were adjusted by Average Product Correction (APC [37]), retaining the top 1.5 &times; <em>L</em><sub>kept</sub> positive-APC residue pairs. Preservation of bacterial 3D fold epistasis in jakobid mitochondria was tested against 200 uniform random non-coevolving column-pair draws (|<em>i &minus; j</em>| &ge; 5), and candidate sister clades were scored by APC-weighted chimeric pairwise compatibility &frac12;[<em>J<sub>ij</sub></em><sup>ZS</sup>(<em>m<sub>i</sub>, b<sub>j</sub></em>) + <em>J<sub>ij</sub></em><sup>ZS</sup>(<em>b<sub>i</sub>, m<sub>j</sub></em>)].</p>

  <h4>4.6 Whole-Class <em>Magnetococcia</em> Conserved Signature Indel Validation</h4>
  <p>In the core-panel discovery scan (<strong>Table 7</strong>, 1-indexed coordinates), full-length untrimmed 130-taxon MAFFT L-INS-i alignments of all 38 core markers were scanned programmatically for 2–15-residue indel blocks flanked on both sides by 3 conserved columns (&lt;12% gaps) exhibiting &ge;80%/70% versus &le;25% cladistic polarity. For whole-class validation (<strong>Table 8</strong>, 0-indexed de novo re-alignment coordinates), Round-2 profile-HMMs (<em>E</em> &lt; 10<sup>&minus;10</sup>) extracted target orthologs across all 56 GTDB v232 class <em>Magnetococcia</em> species representatives (16 families) and 6 distant non-Pseudomonadota bacterial phyla; full-length sequences were re-aligned de novo with MAFFT L-INS-i and scanned across &le;20-residue windows (&ge;2 residues Stage 1, &ge;1 residue Stage 2; &ge;85% vs. &le;15% polarity [&ge;80% Stage-1 outgroup deletions]), and ASCII alignment windows spanning 10–12 conserved flanking columns (&ge;50% occupancy) on each side were audited individually across every taxon to distinguish truncated MAG contig boundaries and inter-class horizontal gene transfers from authentic evolutionary indels.</p>

  <h4>4.7 Protein-Import Machinery, Processing Peptidase, and Multi-Complex OXPHOS / Vitamin B<sub>12</sub> Analyses</h4>
  <p>Across the 324 Cohort A and Cohort B cellular proteomes, TimA/Tim44 was identified via Pfam profile PF04280 (domain independent <em>E</em> &le; 10<sup>&minus;5</sup> and protein length &ge;130 residues) and audited for conserved gene-neighborhood synteny within &plusmn;3 flanking coding sequences in NCBI GFF3 annotations. Authentic bacterial &alpha;-Mic60 was surveyed by permissive C-terminal mitofilin HMMER3 screening (<code>hmmsearch --max -E 25</code>) followed by HH-suite3 v3.3.0 [73] profile-profile alignment (<code>hhmake</code>/<code>hhalign</code>) against alphaproteobacterial and eukaryotic Mic60 models, requiring HHalign probability &ge;70%, protein length &ge;220 residues, and an N-terminal transmembrane helix (18-residue Kyte–Doolittle hydropathy window &ge;1.40), coupled with &plusmn;3-CDS GFF3 synteny verification. For <em>mtHsp70</em> paralog purity, all PF00012 (Hsp70/DnaK) hits were scored against three competing profile-HMMs (<code>AlphaMag_DnaK</code>, <code>CytoER_EukHsp70</code>, and plastid/cyanobacterial <code>Cyano_DnaK</code>) anchored on Gupta's ~24-residue diderm ATPase insertion [14], requiring authentic mitochondrial <em>mtHsp70</em> calls to carry the diderm insertion, exceed <code>CytoER_EukHsp70</code> by &gt;+25 bits, and lack cytosolic/ER C-terminal retention motifs (<code>EEVD/KDEL/HDEL</code>). Swiss-Prot subfamily competition in Cohort A (and &lt;610-residue length filtering in Cohort B) separated <em>Sam50</em> (retaining the 430-residue C-terminal &beta;-barrel plus one POTRA domain) from plastid <em>Toc75</em> and <em>Oxa1</em> from <em>Cox18/Alb3</em>. Tier-2 eukaryotic transcriptome sequences exhibiting both &gt;55% trimmed identity (&ge;50 shared sites) to a non-alphaproteobacterial bacterial outgroup and &gt;5 percentage points higher identity to that non-alphaproteobacterial outgroup than to any Alphaproteobacterium or <em>Magnetococcia</em> homolog were quarantined as co-cultured bacterial transcripts (4 sequences across <em>Anaeramoeba ignava</em> and <em>Nutomonas longa</em>). Concatenated six-gene (Core6_Clean, 84 taxa &times; 2,702 aa), marker-disjoint five-gene (Core5_NoHsp70, 2,094 aa), and disjoint Cohort B (69 taxa) import alignments were trimmed with ClipKIT (<code>-m kpic-gappy -g 0.80</code>) and analyzed under LG+C60+F+G4 PMSF, Dayhoff-6 recoding (<code>-st MORPH -m MK+FQ+G4</code>), two-chain PhyloBayes-MPI CAT-GTR+G4 (260 cycles, burn-in 70), leave-one-gene-out jackknifes, and 10,000-replicate RELL AU tests across harmonized hypotheses H1–H8 (constrained trees optimized under <code>LG+C20+F+G4 -fast</code> and scored under LG+C60+F+G4 PMSF; 7 hypotheses in Cohort B, where H5 <em>Pelagibacterales</em> is absent). Matrix Processing Peptidase (MPP) candidates were identified by requiring both M16AB domains (PF00675 + PF05193, 320–700 aa), audited for catalytic <code>HxxEH</code> versus regulatory clamp motifs, aligned and trimmed with ClipKIT (<code>-m kpic-gappy -g 0.85</code>) to 362 sites (123 sequences), and evaluated on unrooted LG+C60+F+G4 PMSF bipartitions.</p>
  <p>To test the secondary-loss hypothesis directly, 16 official EBI InterPro/Pfam-A profile-HMMs—comprising seven Class I OXPHOS innovations (PF09326, PF05071, PF04800, PF07542, PF04588, PF08511, PF07896), four Class II aerobic secondary-loss controls (PF02790, PF04442, PF02104, PF01127), and five Class III cobalamin and cell-cycle switch markers (PF11761, PF06213, PF12556, PF07345, PF07750)—were scanned across all 306 unique proteomes using <code>hmmsearch --cut_ga</code> on temporary FASTA files, testing Crown Alphaproteobacteria versus <em>Magnetococcia</em> prevalence via two-sided Fisher's exact tests in both Cohort A and disjoint Cohort B. For all 11 mitochondrial Class I and Class II markers, homologs were aligned with <code>mafft --auto</code>, trimmed with BMGE (<code>-m BLOSUM30 -h 0.55 -g 0.5</code>, falling back to ClipKIT <code>smart-gap</code> when &lt;60 columns remained), and subjected to two-step PMSF LG+C20+F+G4 inference in IQ-TREE 3 (1,000 SH-aLRT and 1,000 UFBoot replicates), auditing clade support strictly as unrooted bipartitions directly on raw <code>.treefile</code> topologies.</p>

  <h4>4.8 Data, Code, and Clean-Room Reproducibility</h4>
  <p>The complete 17-stage analytical workflow (executed across 20 numbered scripts <code>00</code>–<code>18</code> in <code>scripts/</code>) runs entirely on standard CPUs without GPU hardware. In <code>config/config.yaml</code>, compute parameters default to the modest workstation footprint used for both our primary execution and our independent 32 h 56 m firewalled clean-room replication (10 CPU threads and a 24 GiB virtual-memory safety cap via <code>scripts/resource_guard.py</code> and <code>iqtree3 -mem 20G</code>; peak actual RAM usage is ~10–14 GiB), and researchers may lower or raise thread counts and memory limits freely for laptops or multi-core servers without altering deterministic outputs or biological conclusions. Exact software builds are locked in <code>environment.lock.yml</code> (Python 3.11.18, IQ-TREE 3.1.4 [54], MAFFT 7.526 [58], HMMER 3.4 [59], HH-suite3 3.3.0 [73], BMGE 1.12 [60], ClipKIT 2.17.0 [74], Prodigal 2.6.3 [75], Barrnap 1.10.6 [76], ASTER 1.25 / ASTRAL-IV 1.25.4.8 [57], PhyloBayes-MPI 1.9 [56], GFmix commit <code>aafc235</code> [1, 77], R 4.5.3). All {n_manifest} primary public genomic, proteome, GFF3, and Pfam-A HMM records are pinned by URL, retrieval timestamp, byte size, and SHA-256 digest in <code>data/DATA_MANIFEST.tsv</code> (561/561 biological payloads verified bit-for-bit in clean-room replication), and all scripts, configurations, and outputs are archived under the MIT License at <a href="https://github.com/Cory-D/mito_bacterial_origins_agentic" target="_blank" rel="noopener noreferrer">https://github.com/Cory-D/mito_bacterial_origins_agentic</a> and Zenodo Concept DOI <a href="https://doi.org/10.5281/zenodo.25550936" target="_blank" rel="noopener noreferrer">10.5281/zenodo.25550936</a>. Full clean-room replication tables, SHA-256 summaries, and reusable methodological protocols are provided in the <a href="validation_appendix.html">Validation and Reproducibility Appendix</a>.</p>

  @@TEC_REFS_BLOCK@@

  <footer>
    <p><em>Author Contributions, Agentic Research Provenance, and Human-Verification Caveat:</em> Conceptualization, evolutionary hypothesis framing, methodological skepticism regarding deep-time substitution artifacts and secondary gene loss, resource governance, multi-compartment experimental design, and the whole-class <em>Magnetococcia</em> validation directive were led by Cory D. Dunn. Computational pipeline architecture, statistical-physics and non-stationary mixture implementations, and automated data/bibliographic auditing were executed agentically with Antigravity (Google DeepMind). As an exploratory proof-of-principle study testing agentic scientific workflows, not every script, model deployment choice, workflow step, or intermediate outcome was manually inspected by human eyes, and this manuscript has not undergone formal human peer review. Released under the MIT License.</p>
  </footer>
</main>
"""
    if not include_refs:
        raw_sec = body.replace("@@TEC_REFS_BLOCK@@", "")
        raw_sec = raw_sec.replace("<main>", "<section class='compendium-section'>", 1).rsplit("</main>", 1)[0] + "</section>"
        return raw_sec, 0

    linked_body, ordered_refs = format_appearance_citations(body, master_refs)
    refs_block = (
        f'<h2 id="t-refs">5. References</h2>'
        f'<p>All references below have been verified programmatically against CrossRef or NCBI PubMed and are numbered strictly in order of first appearance (master repository bibliography: <code>docs/REFERENCES.md</code>):</p>'
        f'{render_refs_html(ordered_refs)}'
    )
    linked_body = linked_body.replace("@@N_TEC_REFS@@", str(len(ordered_refs))).replace("@@TEC_REFS_BLOCK@@", refs_block)

    toc = f"""
<aside class="sidebar">
  <h4>Technical Manuscript</h4>
  <ul>
    <li><a href="#t-abstract">Abstract</a></li>
    <li><a href="#t-intro">1. Introduction</a></li>
    <li><a href="#t-novelty">&nbsp;&nbsp;Prior vs. Novel (Table 1)</a></li>
    <li><a href="#t-res1">2. Results</a></li>
    <li><a href="#t-res-2-1">&nbsp;&nbsp;2.1 Stationary Bias (Figs. 1–3)</a></li>
    <li><a href="#t-res-2-2">&nbsp;&nbsp;2.2 Soluble and GFmix (Figs. 4–6)</a></li>
    <li><a href="#t-res-2-3">&nbsp;&nbsp;2.3 Nuclear-EGT and rRNA (Fig. 7)</a></li>
    <li><a href="#t-res-2-4">&nbsp;&nbsp;2.4 NONREV, 2D, and Potts (Fig. 8)</a></li>
    <li><a href="#t-res-2-5">&nbsp;&nbsp;2.5 All-56 Mag CSIs (Fig. 9)</a></li>
    <li><a href="#t-res-2-6">&nbsp;&nbsp;2.6 Protein Import and MPP (Figs. 10–11)</a></li>
    <li><a href="#t-res-2-7">&nbsp;&nbsp;2.7 OXPHOS and B<sub>12</sub> Switch (Fig. 12)</a></li>
    <li><a href="#t-limits">3. Discussion</a></li>
    <li><a href="#t-methods">4. Materials and Methods</a></li>
    <li><a href="#t-refs">5. References ({len(ordered_refs)})</a></li>
  </ul>
</aside>
"""
    return (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        "<meta name='viewport' content='width=device-width, initial-scale=1'>"
        "<title>Rare Genomic Changes, Protein-Import Machinery, and Respiratory Innovations Corroborate a Post-Magnetococcia Origin of Mitochondria</title>"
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
    <span class="badge">CPU-Only &middot; Workstation-Ready (&le;24 GiB Peak Footprint)</span>
  </div>

  <div class="callout callout-limit">
    <div class="callout-title">Scope of Automated and Agentic Audits Versus Human Verification</div>
    <p style="margin:0;">This project was executed agentically with Antigravity (Google DeepMind) under the scientific direction and iterative critique of Cory D. Dunn, and has not undergone formal peer review. Not every script, software parameter setting, workflow step, or intermediate outcome was manually inspected by human eyes. The firewalled clean-room replication, cryptographic SHA-256 manifest, programmatic consistency gate, and read-only AI invigilator subagent reviews documented below verify deterministic execution, live public data provenance, and internal numerical consistency; they complement rather than substitute for line-by-line human code review and external specialist peer review.</p>
  </div>

  <h2 id="a-cleanroom">1. Independent Firewalled Clean-Room Replication Audit</h2>
  <p>To verify that an external researcher cloning this repository onto a fresh machine obtains identical biological results without relying on any precomputed files or hidden workspace state, the full 17-stage analytical pipeline (executed across 20 numbered scripts <code>00</code>–<code>18</code> in <code>scripts/</code>) is executed inside a firewalled clean-room directory seeded strictly from <code>git archive HEAD</code> (stripping all <code>results/</code> and <code>data/</code> outputs, building a fresh Conda environment from <code>environment.lock.yml</code>, and re-downloading all genomes and profile HMMs live from GTDB, NCBI RefSeq/GenBank, UniProt, EukProt v3, and EBI InterPro):</p>
  {cleanroom_status_card()}

  <h2 id="a-manifest">2. Cryptographic SHA-256 Data Provenance (<code>data/DATA_MANIFEST.tsv</code>)</h2>
  <p>In accordance with open-science best practices, raw public sequence downloads ({total_mb} MB across {n_total} tracked records: {n_payload} bit-exact biological sequence/metadata files plus {n_zip} dynamically compressed NCBI Datasets <code>.zip</code> container wrappers) are not stored inside Git. Instead, every file is pinned by its exact public download URL, UTC ISO-8601 retrieval timestamp, byte size, and SHA-256 digest in <code>data/DATA_MANIFEST.tsv</code>.</p>
  {man_tbl_html}
  <p>Verify all local downloads against the cryptographic manifest at any time via:</p>
  <pre>conda activate mito_origin
python3 scripts/00_verify_data_manifest.py --verify</pre>

  <h2 id="a-layers">3. Multi-Layer Quality and Integrity Verification</h2>
  <ul>
    <li><strong>Independent Read-Only AI Scientific Invigilator Audit (Automated Subagent Review):</strong> An isolated read-only AI review subagent audited raw software logs (IQ-TREE 3, HMMER3, HH-suite3, MAFFT, BMGE, ClipKIT, GFmix, PhyloBayes-MPI, ASTRAL-IV, Barrnap, Prodigal) and output tables to confirm genuine tool execution and catch silent scripting or citation mismatches (distinct from external human refereeing).</li>
    <li><strong>Fresh Blind Agent Onboarding Test:</strong> An independent clean-context AI agent followed <code>README.md</code> and <code>skills/*/SKILL.md</code> cold in a blank workspace, reproducing deterministic stages bit-for-bit and validating compiler portability (<code>make CC="${{CC:-gcc}}"</code>).</li>
    <li><strong>Live CrossRef and NCBI PubMed Reference Verification:</strong> All 91 references in <code>docs/REFERENCES.md</code> were programmatically verified against the live CrossRef REST API and NCBI Entrez E-utilities (88 CrossRef DOIs, 1 PubMed PMID, and 2 open-source software repositories).</li>
    <li><strong>Automated Programmatic Consistency Gate (<code>scripts/18_programmatic_consistency_audit.py</code>):</strong> Asserts 190+ zero-tolerance checks across FASTA matrix dimensions, TSV rankings, citation numbering, local links, base64 HTML figure counts, and skill definitions prior to every commit.</li>
  </ul>

  <h2 id="a-repro">4. Locked Software Environment and End-to-End Reproduction Protocol</h2>
  <p>All analyses run on standard CPUs without GPU hardware. In <code>config/config.yaml</code>, compute limits default to 10 CPU threads and a 24 GiB virtual-memory safety cap (the footprint used in our primary and clean-room validation runs via <code>scripts/resource_guard.py</code> and <code>iqtree3 -mem 20G</code>; peak actual RAM usage is ~10–14 GiB). Researchers reproducing the workflow do not need to keep those ceilings—<code>compute.max_cpus</code> and <code>compute.max_ram_gb</code> can be lowered or raised freely in <code>config/config.yaml</code> for a laptop, desktop workstation, or multi-core server without altering biological conclusions.</p>
  <pre># 1. Create locked Conda environment (conda-forge + bioconda, zero defaults ToS prompt)
PKGS=$(awk '/^dependencies:/{{f=1;next}} f &amp;&amp; /^  - / &amp;&amp; !/nodefaults/{{sub(/^  - /,""); print}}' environment.lock.yml)
conda create -y -n mito_origin --override-channels -c conda-forge -c bioconda $PKGS
conda activate mito_origin

# 2. Build external GFmix C binaries (commit aafc235, Roger / Brown Lab)
git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
(cd tools/gfmix &amp;&amp; git checkout aafc235 &amp;&amp; make CC="${{CC:-gcc}}" CFLAGS="-O3")

# 3. Execute full 17-stage pipeline end-to-end (adjust compute.* in config/config.yaml if desired)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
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
      <div class="callout-title" style="font-size:1.05rem; margin-bottom:0.2rem;">Complete All-in-One Study Compendium (Full PDF Generator)</div>
      <p style="margin:0.25rem 0 0 0; font-size:0.91rem; color:var(--muted);">Combines the Overview Graphical Abstract, General Audience Report, Full Technical Manuscript, Validation and Reproducibility Appendix (including all 6 <code>SKILL.md</code> modules), and a unified {len(comp_refs)}-reference bibliography numbered strictly in order of first appearance with clean print page breaks. Choose Save as PDF in the Print dialog.</p>
    </div>
    <button type="button" class="btn btn-teal" style="margin-top:0; border:none; cursor:pointer;" onclick="window.print()">Save / Print Full PDF Now</button>
  </div>

  <div class="part-header" id="part-overview">Part I &middot; Study Overview and Graphical Abstract</div>
  <h1>Tracing the Bacterial Origin of Mitochondria — Complete Study Compendium</h1>
  <p class="subtitle">Unified archival edition combining the General Audience Report, Full Specialist Technical Manuscript, Validation and Reproducibility Appendix, Reusable <code>SKILL.md</code> Methodological Protocols, and CrossRef/PubMed-Verified Bibliography.</p>
  <div class="callout callout-limit">
    <div class="callout-title">Agentic Research and Human-Verification Disclosure</div>
    <p style="margin:0;">Inspired by <a href="https://www.anthropic.com/conjectures" target="_blank" rel="noopener noreferrer">Claude Conjectures</a>, this compendium documents an exploratory, non-peer-reviewed proof-of-principle testing agentic scientific workflows. While scientific framing, evolutionary skepticism, and iterative study direction were guided by Cory D. Dunn, software parameterization, pipeline scripting, bibliographic retrieval, and computational execution were performed agentically with Antigravity (Google DeepMind). Not every script, model deployment choice, workflow step, or intermediate outcome was manually inspected by human eyes; verification relied primarily on automated programmatic audits, 17-stage firewalled clean-room re-execution, and independent read-only AI review subagents.</p>
  </div>
  <figure id="comp-splash">
    <img src="{splash_uri}" alt="Study At a Glance: Testing and corroborating the post-Magnetococcia origin of mitochondria across six independent lines of evidence">
    <figcaption><strong>Graphical Abstract.</strong> Building on prior landmark studies that ruled out modern parasites and first proposed a post-<em>Magnetococcia</em> deep split, six independent genomic, rare-indel, protein-import, respiratory-innovation, and biophysical tests independently corroborate the branching order: the basal magnetic group <em>Magnetococcia</em> branched off first, followed immediately by mitochondria, and then all modern crown Alphaproteobacteria.</figcaption>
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
    <li><a href="#t-limits">&nbsp;&nbsp;3–4. Discussion and Methods</a></li>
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


_ALLOWED_STRONG_RE = re.compile(
    r"^(?:"
    r"Figures?\s+\d+[A-Za-z0-9–-]*"
    r"|Tables?\s+\d+[A-Za-z0-9–-]*"
    r"|Figure\s+\d+\..*"
    r"|Table\s+\d+\..*"
    r"|\([A-D]\)"
    r"|Study At a Glance\."
    r"|Graphical Abstract\."
    r")$",
    flags=re.S,
)


def sanitize_section_bold(full_html: str) -> str:
    """
    Enforce journal-grade restraint on inline bolding across section prose:
    retain <strong> ONLY on Figure/Table callouts, Figure/Table caption headers,
    and (A)–(D) panel designators (plus bibliography entries inside <ol class="refs">).
    Structural lead-in labels at the start of list items or rationale paragraphs
    are converted to clean italics (with reverse-italic roman spans for nested taxa);
    all other mid-sentence bolding is unwrapped to plain roman text.
    """
    # Protect <ol class="refs">...</ol> blocks from prose unbolding
    protected: List[str] = []

    def _stash_refs(m_ref: re.Match) -> str:
        protected.append(m_ref.group(0))
        return f"<!--@@PROTECTED_REFS_{len(protected) - 1}@@-->"

    work = re.sub(r'<ol class="refs">.*?</ol>', _stash_refs, full_html, flags=re.S)

    # First convert structural lead-in titles at the very start of <li>, <p>, <figcaption> text, or .skill-desc
    def _italic_leadin(inner: str) -> str:
        # Reverse-italicize any nested <em>...</em> inside an italic lead-in
        flipped = re.sub(r"<em>(.*?)</em>", r'<span class="rom">\1</span>', inner, flags=re.S)
        return f"<em>{flipped}</em>"

    def _leadin_repl(m_li: re.Match) -> str:
        prefix, inner = m_li.group(1), m_li.group(2)
        plain = html.unescape(re.sub(r"<[^>]+>", "", inner)).strip()
        if _ALLOWED_STRONG_RE.match(plain):
            return m_li.group(0)
        if plain.endswith((":", ".")):
            return prefix + _italic_leadin(inner)
        return m_li.group(0)

    work = re.sub(
        r'((?:<li>|<p>|<div class="skill-desc">|</strong>\s*))<strong>((?:(?!</strong>).)*?)</strong>',
        _leadin_repl,
        work,
        flags=re.S,
    )

    # Now unwrap every remaining non-Figure/Table <strong>...</strong> in section text
    def _strong_repl(m_st: re.Match) -> str:
        inner = m_st.group(1)
        plain = html.unescape(re.sub(r"<[^>]+>", "", inner)).strip()
        if _ALLOWED_STRONG_RE.match(plain):
            return m_st.group(0)
        return inner

    work = re.sub(r"<strong\b[^>]*>((?:(?!</strong>).)*?)</strong>", _strong_repl, work, flags=re.S)

    for idx, block in enumerate(protected):
        work = work.replace(f"<!--@@PROTECTED_REFS_{idx}@@-->", block)
    return work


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

    idx_html = sanitize_section_bold(idx_html)
    gen_html = sanitize_section_bold(gen_html)
    tec_html = sanitize_section_bold(tec_html)
    app_html = sanitize_section_bold(app_html)
    cmp_html = sanitize_section_bold(cmp_html)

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
