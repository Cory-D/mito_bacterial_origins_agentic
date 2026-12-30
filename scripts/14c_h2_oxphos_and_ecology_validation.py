#!/usr/bin/env python3
"""
Stage 16 (v3.0.0): Post-Magnetococcia (H2) Multi-Complex OXPHOS Innovation,
Aerobic B12 Ecological Switch, and Secondary-Loss Control Validation
====================================================================
Tests 16 targeted Pfam-A HMMs (downloaded directly from official EBI InterPro/Pfam)
across all 324 SHA-256-verified cellular proteomes (221 Cohort A + 103 base-genus-disjoint
Cohort B) and infers 11 single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies
(1,000 SH-aLRT + 1,000 UFBoot) with unrooted bipartition auditing directly on .treefile:

  - Class I (7 Post-Magnetococcia H2 OXPHOS/Assembly Innovations, complementing Mic60):
      PF09326 (NDUFS1 C-term, CI), PF05071 (NDUFA12/NDUFAF2, CI), PF04800 (NDUFS4, CI),
      PF07542 (ATP12/ATPAF2, CV), PF04588 (HIGD1A/HIGD2A, CIII-IV respirasome),
      PF08511 (COQ9, CoQ10 delivery), PF07896 (SDHAF4/Sdh8, CII assembly).
  - Class II (4 Aerobic OXPHOS Secondary-Loss Control Markers, aa3 oxidase + CII sdhC):
      PF02790 (COX2_TM, CIV), PF04442 (COX11, CIV Cu_B), PF02104 (SURF1, CIV heme-a),
      PF01127 (SDHC, CII cytochrome b556).
  - Class III (5 Post-Magnetococcia H2 Bacterial Ecological & Cell-Cycle Switch Markers):
      PF11761 (CbiG_mid, anaerobic B12 lost on H2 stem),
      PF06213 (CobT, aerobic B12 gained on H2 stem),
      PF12556 (CobS_N, aerobic B12 gained on H2 stem),
      PF07345 (ATPaseInh_sub_z, F1-ATPase inhibitor zeta gained on H2 stem),
      PF07750 (GcrA, Alphaproteobacterial cell-cycle regulator gained on H2 stem).

Strictly CPU-only (<=10 CPUs, <=24 GiB RAM via resource_guard.py).
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import argparse
import concurrent.futures
import gzip
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import dendropy
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resource_guard import iqtree_mem_args, load_compute_limits, low_prio_env, make_ram_limiter

os.environ["PATH"] = f"{Path(sys.executable).parent}:{os.environ.get('PATH', '')}"
IQTREE_BIN = shutil.which("iqtree3") or shutil.which("iqtree") or "iqtree3"

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
HMM_DIR = DATA_DIR / "h2_oxphos_ecology/pfam_hmms"
OUT_DIR = ROOT / "results/h2_oxphos_ecology"
TREE_DIR = OUT_DIR / "trees"

# (pfam_acc, short_name, module_class, run_tree, biological_role)
TARGET_MARKERS: List[Tuple[str, str, str, bool, str]] = [
    # Class I: Post-Magnetococcia (H2) OXPHOS, Respirasome, CoQ, & Assembly Innovations
    ("PF09326", "NDUFS1_Cterm", "Class_I_H2_OXPHOS_Innovation", True, "Complex I catalytic Fe-S C-terminal extension"),
    ("PF05071", "NDUFA12", "Class_I_H2_OXPHOS_Innovation", True, "Complex I subunit & NDUFAF2 assembly chaperone"),
    ("PF04800", "NDUFS4", "Class_I_H2_OXPHOS_Innovation", True, "Complex I supernumerary stabilization subunit"),
    ("PF07542", "ATP12_ATPAF2", "Class_I_H2_OXPHOS_Innovation", True, "Complex V F1-ATPase alpha-subunit assembly chaperone"),
    ("PF04588", "HIGD1A_HIG1N", "Class_I_H2_OXPHOS_Innovation", True, "Complex III-IV respirasome supercomplex & hypoxia regulator"),
    ("PF08511", "COQ9", "Class_I_H2_OXPHOS_Innovation", True, "Coenzyme Q10 lipid-binding biosynthesis & delivery factor"),
    ("PF07896", "SDHAF4_DUF1674", "Class_I_H2_OXPHOS_Innovation", True, "Complex II flavoprotein assembly chaperone (Sdh8)"),
    # Class II: Aerobic OXPHOS Secondary-Loss Controls (aa3 oxidase + CII sdhC)
    ("PF02790", "COX2_TM", "Class_II_Aerobic_OXPHOS_MagLossControl", True, "Complex IV aa3-type subunit II (ctaD-coxB operon)"),
    ("PF04442", "COX11_CtaG", "Class_II_Aerobic_OXPHOS_MagLossControl", True, "Complex IV Cu_B copper metallochaperone"),
    ("PF02104", "SURF1", "Class_II_Aerobic_OXPHOS_MagLossControl", True, "Complex IV heme-a insertion assembly factor"),
    ("PF01127", "SDHC_SdhCyt", "Class_II_Aerobic_OXPHOS_MagLossControl", True, "Complex II cytochrome b556 membrane anchor (sdhCDAB)"),
    # Class III: H2 Bacterial Ecological & Cell-Cycle Switch (Anaerobic B12 -> Aerobic B12 / zeta / GcrA)
    ("PF11761", "CbiG_mid", "Class_III_H2_Ecological_Switch", False, "Anaerobic vitamin B12 lactone-ring opening enzyme (ancestral in Magnetococcia)"),
    ("PF06213", "CobT", "Class_III_H2_Ecological_Switch", False, "Aerobic vitamin B12 cobaltochelatase CobT subunit"),
    ("PF12556", "CobS_N", "Class_III_H2_Ecological_Switch", False, "Aerobic vitamin B12 cobaltochelatase CobS N-terminal subunit"),
    ("PF07345", "ATPaseInh_Zeta", "Class_III_H2_Ecological_Switch", False, "Alphaproteobacterial F1-ATPase inhibitory subunit zeta"),
    ("PF07750", "GcrA", "Class_III_H2_Ecological_Switch", False, "Alphaproteobacterial asymmetric cell-cycle transcriptional regulator"),
]


def log(msg: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    print(f"[{ts}] {msg}", flush=True)


def http_download_bytes(url: str, timeout: int = 90, retries: int = 7) -> bytes:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mito-origins-v3/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(min(30, 2 ** attempt))
    raise RuntimeError(f"Download failed after {retries} attempts for {url}: {last_err}")


def download_pfam_hmms() -> Path:
    HMM_DIR.mkdir(parents=True, exist_ok=True)
    log(f"Downloading/verifying {len(TARGET_MARKERS)} official EBI InterPro/Pfam HMMs...")
    concat_parts = []
    for pf, short, _, _, _ in TARGET_MARKERS:
        hp = HMM_DIR / f"{pf}.hmm"
        if not hp.exists() or hp.stat().st_size < 200:
            url = f"https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/{pf}?annotation=hmm"
            raw = http_download_bytes(url)
            txt = gzip.decompress(raw).decode("utf-8") if raw[:2] == b"\x1f\x8b" else raw.decode("utf-8")
            if "HMMER3" not in txt:
                raise RuntimeError(f"Invalid HMM content for {pf} ({short})")
            hp.write_text(txt, encoding="utf-8")
            log(f"  Fetched {pf}.hmm ({short}, {hp.stat().st_size} bytes)")
        concat_parts.append(hp.read_text(encoding="utf-8"))
    lib_path = OUT_DIR / "target16_pfams.hmm"
    lib_path.write_text("\n".join(p.strip() for p in concat_parts) + "\n", encoding="utf-8")
    return lib_path


def classify_clade(row: pd.Series) -> str:
    dom = str(row["domain"])
    sg = str(row["supergroup_or_phylum"])
    life = str(row["lifestyle_or_organelle"])
    if dom == "Archaea":
        return "Archaea"
    if dom == "Bacteria":
        if sg == "Magnetococcia":
            return "Magnetococcia"
        if sg == "Alphaproteobacteria":
            return "Crown_Alphaproteobacteria"
        return "Bacterial_Outgroups"
    if "Amitochondriate" in life or "Monocercomonoides" in str(row["organism_name"]):
        return "Euk_Amitochondriate"
    if any(k in life for k in ("Mitosome", "Hydrogenosome", "Anaerobic_MRO")):
        return "Euk_Reduced_MRO"
    return "Euk_Mitochondriate"


def scan_one_proteome(args: Tuple[str, str, str]) -> Tuple[str, Dict[str, List[Tuple[float, float, str]]]]:
    tid, faa_rel, lib_str = args
    faa_path = ROOT / faa_rel
    if not faa_path.exists():
        raise FileNotFoundError(f"Missing proteome file for {tid}: {faa_path}")
    tmp_tbl = OUT_DIR / f"tmp_tbl_{tid}.tbl"
    tmp_faa = OUT_DIR / f"tmp_faa_{tid}.faa"
    try:
        # HMMER3 cannot rewind stdin for multi-HMM libraries; write a temporary uncompressed .faa file
        raw = gzip.decompress(faa_path.read_bytes()) if faa_path.suffix == ".gz" else faa_path.read_bytes()
        tmp_faa.write_bytes(raw)
        cmd = ["hmmsearch", "--cpu", "1", "--cut_ga", "--noali", "--tblout", str(tmp_tbl), lib_str, str(tmp_faa)]
        p = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        if p.returncode != 0:
            raise RuntimeError(f"hmmsearch failed on {tid} (rc={p.returncode}): {p.stderr.decode(errors='ignore')[:400]}")
        hits: Dict[str, List[Tuple[float, float, str]]] = defaultdict(list)
        if tmp_tbl.exists():
            with open(tmp_tbl) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split()
                    if len(parts) < 6:
                        continue
                    pid = parts[0]
                    q_acc = parts[3].split(".")[0]
                    ev = float(parts[4])
                    sc = float(parts[5])
                    hits[q_acc].append((sc, ev, pid))
            for q in hits:
                hits[q].sort(key=lambda x: x[0], reverse=True)
        return tid, dict(hits)
    finally:
        if tmp_tbl.exists():
            tmp_tbl.unlink()
        if tmp_faa.exists():
            tmp_faa.unlink()


def clean_tag(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]", "_", str(s))[:42]


def clade_of_label(lbl: str) -> str:
    for p in ("EUK", "ALP", "MAG", "OUT", "ARC"):
        if lbl.startswith(p + "_"):
            return p
    return "UNK"


def parse_alrt_ufboot(lbl) -> Tuple[float, float]:
    if not lbl:
        return (0.0, 0.0)
    s = str(lbl).strip()
    if "/" in s:
        a, b = s.split("/", 1)
        try:
            return (float(a), float(b))
        except ValueError:
            return (0.0, 0.0)
    try:
        v = float(s)
        return (v, v)
    except ValueError:
        return (0.0, 0.0)


def audit_unrooted_treefile(treefile: Path) -> Dict[str, object]:
    """
    Pure unrooted bipartition audit directly on IQ-TREE .treefile (preserving BOTH SH-aLRT and UFBoot,
    completely immune to DendroPy rerooting node-label-shift bugs!).
    """
    tree = dendropy.Tree.get(path=str(treefile), schema="newick", preserve_underscores=True)
    all_tips = [l.taxon.label for l in tree.leaf_node_iter()]
    all_set = set(all_tips)
    tot = Counter(clade_of_label(x) for x in all_tips)
    n_euk, n_alp, n_mag, n_out, n_arc = tot["EUK"], tot["ALP"], tot["MAG"], tot["OUT"], tot["ARC"]

    # Collect every internal edge's two complementary sides + exact (SH-aLRT, UFBoot)
    bips = []
    for nd in tree.postorder_node_iter():
        if nd.is_leaf() or nd.parent_node is None:
            continue
        sa = {lf.taxon.label for lf in nd.leaf_iter()}
        sb = all_set - sa
        alrt, ufb = parse_alrt_ufboot(nd.label)
        bips.append((sa, sb, alrt, ufb))
        bips.append((sb, sa, alrt, ufb))

    # 1. Pure eukaryotic monophyly (100% EUK clade maximizing n_euk)
    pure_euk_n, pure_euk_alrt, pure_euk_ufb = 0, 0.0, 0.0
    for sa, _, alrt, ufb in bips:
        c = Counter(clade_of_label(x) for x in sa)
        if c["EUK"] == len(sa) and c["EUK"] >= 2:
            if (c["EUK"] > pure_euk_n) or (c["EUK"] == pure_euk_n and ufb > pure_euk_ufb):
                pure_euk_n, pure_euk_alrt, pure_euk_ufb = c["EUK"], alrt, ufb

    # 2. Best (EUK + Crown ALP) clade with 0 MAG and 0 OUT/ARC inside
    #    - If n_out == 0 and n_mag == 0 and n_arc == 0: Alpha-exclusive tree! Check strongest clade uniting >=75% EUK with >=1 ALP
    #    - If n_out + n_mag + n_arc > 0: Check strongest bipartition separating (>=75% EUK + >=65% ALP, 0 MAG, 0 OUT/ARC) from OUT/ARC/MAG,
    #      AND also check strongest bipartition uniting (>=75% EUK + >=1 ALP, 0 MAG, 0 OUT/ARC) nested inside ALP!
    euk_thr = max(2, int(np.ceil(0.75 * n_euk)))
    best_union = (0, 0, 0.0, 0.0)  # (alp_in, out_in, alrt, ufb)
    best_nested = (0, 0.0, 0.0)    # (alp_in, alrt, ufb)
    best_alp_mono = (0.0, 0.0)     # pure ALP monophyly if lone outgroup

    for sa, sb, alrt, ufb in bips:
        ca = Counter(clade_of_label(x) for x in sa)
        cb = Counter(clade_of_label(x) for x in sb)
        if ca["ALP"] == n_alp and ca["EUK"] == 0 and ca["OUT"] == 0 and ca["MAG"] == 0 and ca["ARC"] == 0:
            if ufb > best_alp_mono[1]:
                best_alp_mono = (alrt, ufb)
        # Nested inside ALP with 0 OUT/MAG/ARC
        if ca["EUK"] >= euk_thr and ca["ALP"] >= 1 and ca["MAG"] == 0 and ca["OUT"] == 0 and ca["ARC"] == 0 and cb["ALP"] >= 1:
            if ufb > best_nested[2] or (ufb == best_nested[2] and ca["ALP"] > best_nested[0]):
                best_nested = (ca["ALP"], alrt, ufb)
        # Broad (EUK + Crown ALP) excluding >=50% of (OUT + MAG + ARC)
        if (n_out + n_mag + n_arc) >= 1 and ca["EUK"] >= euk_thr and ca["ALP"] >= int(np.ceil(0.65 * n_alp)) and ca["MAG"] == 0:
            ext_excl = cb["OUT"] + cb["MAG"] + cb["ARC"]
            if ext_excl >= max(1, int(np.ceil(0.50 * (n_out + n_mag + n_arc)))):
                out_in = ca["OUT"] + ca["ARC"]
                if (best_union[0] == 0) or (out_in < best_union[1]) or (out_in == best_union[1] and ufb > best_union[3]):
                    best_union = (ca["ALP"], out_in, alrt, ufb)

    # 3. Check if EUK falsely nests INSIDE OUT/ARC (Non-Alpha HGT test)
    non_alpha_hgt_sup = (0.0, 0.0)
    for sa, sb, alrt, ufb in bips:
        ca = Counter(clade_of_label(x) for x in sa)
        cb = Counter(clade_of_label(x) for x in sb)
        if ca["EUK"] >= euk_thr and (ca["OUT"] + ca["ARC"]) >= 1 and ca["ALP"] == 0 and cb["ALP"] >= int(np.ceil(0.70 * n_alp)) and (cb["OUT"] + cb["ARC"]) >= 1:
            if ufb > non_alpha_hgt_sup[1]:
                non_alpha_hgt_sup = (alrt, ufb)

    if n_out == 0 and n_mag == 0 and n_arc == 0:
        verdict = "CONFIRMED_STRICT_ALPHA_EXCLUSIVE"
        key_sup = f"PureEuk={pure_euk_n}/{n_euk} ({pure_euk_alrt:.1f}/{pure_euk_ufb:.0f}); 0 Mag, 0 Out"
    elif non_alpha_hgt_sup[1] >= 75.0:
        verdict = "NON_ALPHA_HGT"
        key_sup = f"Euk+Out={non_alpha_hgt_sup[0]:.1f}/{non_alpha_hgt_sup[1]:.0f}"
    elif best_union[0] > 0 and best_union[3] >= 70.0:
        verdict = "CONFIRMED_ALPHA_PLUS_MITO_CLADE"
        key_sup = f"Euk+{best_union[0]}A/{best_union[1]}O ({best_union[2]:.1f}/{best_union[3]:.0f})"
    elif best_nested[0] > 0 and best_nested[2] >= 70.0:
        verdict = "CONFIRMED_NESTED_IN_CROWN_ALPHA"
        key_sup = f"Euk+{best_nested[0]}A/0O ({best_nested[1]:.1f}/{best_nested[2]:.0f})"
    elif n_out <= 2 and n_mag == 0 and n_arc == 0 and best_alp_mono[1] >= 70.0:
        verdict = "CONFIRMED_ALPHA_DOMINANT_SISTER"
        key_sup = f"PureEuk={pure_euk_n}/{n_euk} ({pure_euk_alrt:.1f}/{pure_euk_ufb:.0f}); MonoAlpha={best_alp_mono[0]:.1f}/{best_alp_mono[1]:.0f} (n_out={n_out})"
    else:
        verdict = "WEAK_OR_UNRESOLVED"
        key_sup = f"PureEuk={pure_euk_n}/{n_euk} ({pure_euk_alrt:.1f}/{pure_euk_ufb:.0f})"

    return {
        "n_tips": len(all_tips),
        "n_euk": n_euk,
        "n_alp": n_alp,
        "n_mag": n_mag,
        "n_out": n_out,
        "n_arc": n_arc,
        "pure_euk_n": pure_euk_n,
        "pure_euk_frac": round(pure_euk_n / max(1, n_euk), 3),
        "pure_euk_alrt_ufboot": f"{pure_euk_alrt:.1f}/{pure_euk_ufb:.0f}",
        "alpha_mito_union_alp": best_union[0],
        "alpha_mito_union_out": best_union[1],
        "alpha_mito_union_alrt_ufboot": f"{best_union[2]:.1f}/{best_union[3]:.0f}" if best_union[0] else "NA",
        "nested_in_alpha_alrt_ufboot": f"{best_nested[1]:.1f}/{best_nested[2]:.0f}" if best_nested[0] else "NA",
        "key_tree_evidence": key_sup,
        "tree_verdict": verdict,
    }


def extract_seqs(taxa_pids: Dict[str, str], path_map: Dict[str, str]) -> Dict[str, str]:
    out = {}
    for tid, pid in taxa_pids.items():
        fp = ROOT / path_map[tid]
        if not fp.exists():
            continue
        opener = gzip.open if fp.suffix == ".gz" else open
        with opener(fp, "rt", errors="ignore") as fh:
            for rec in SeqIO.parse(fh, "fasta"):
                if rec.id == pid:
                    s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWYX]", "X", str(rec.seq).replace("*", "").upper())
                    out[tid] = s
                    break
    return out


def build_and_infer_tree(
    pfam_acc: str,
    short_name: str,
    mod_class: str,
    df_all: pd.DataFrame,
    hits_by_tid: Dict[str, Dict[str, List[Tuple[float, float, str]]]],
    n_threads: int,
    max_ram_gb: int,
    iqtree_mem_gb: int,
) -> Dict[str, object]:
    d_dir = TREE_DIR / f"{pfam_acc}_{short_name}"
    d_dir.mkdir(parents=True, exist_ok=True)
    raw_faa = d_dir / "raw.faa"
    aln_faa = d_dir / "aligned.faa"
    trm_faa = d_dir / "trimmed.faa"
    guide_pre = d_dir / "guide"
    iq_pre = d_dir / "iqtree"
    treefile = d_dir / "iqtree.treefile"

    # Gather unique proteomes with hits (prefer Cohort A metadata when shared)
    seen_tids = set()
    by_cat = defaultdict(list)
    path_map = {}
    for _, r in df_all.iterrows():
        tid = str(r["taxon_id"])
        if tid in seen_tids:
            continue
        seen_tids.add(tid)
        path_map[tid] = str(r["local_relpath"])
        hlist = hits_by_tid.get(tid, {}).get(pfam_acc, [])
        if not hlist:
            continue
        score, ev, pid = hlist[0]
        cl = str(r["clade_grp"])
        if cl == "Magnetococcia":
            cat = "MAG"
        elif cl == "Crown_Alphaproteobacteria":
            cat = "ALP"
        elif cl == "Bacterial_Outgroups":
            cat = "OUT"
        elif cl == "Archaea":
            cat = "ARC"
        elif cl == "Euk_Mitochondriate":
            cat = "EUK"
        else:
            continue
        by_cat[cat].append({
            "tid": tid, "pid": pid, "score": score, "cat": cat,
            "sg": str(r["supergroup_or_phylum"]),
            "ord": str(r["class_or_order"]),
            "org": str(r["organism_name"]),
            "cohort": str(r["cohort"]),
        })

    selected = []
    # Keep ALL MAG (up to 15), up to 28 ALP (diverse orders), up to 24 OUT (diverse phyla), ALL ARC (up to 10), up to 24 EUK (diverse supergroups)
    selected.extend(sorted(by_cat["MAG"], key=lambda x: -x["score"])[:15])

    alps = sorted(by_cat["ALP"], key=lambda x: (0 if x["cohort"] == "A" else 1, -x["score"]))
    seen_o = set()
    alp_sel = []
    for it in alps:
        if it["ord"] not in seen_o and len(alp_sel) < 28:
            seen_o.add(it["ord"])
            alp_sel.append(it)
    for it in alps:
        if len(alp_sel) >= 28:
            break
        if it not in alp_sel:
            alp_sel.append(it)
    selected.extend(alp_sel)

    outs = sorted(by_cat["OUT"], key=lambda x: -x["score"])
    seen_p = defaultdict(int)
    out_sel = []
    for it in outs:
        if seen_p[it["sg"]] < 3 and len(out_sel) < 24:
            seen_p[it["sg"]] += 1
            out_sel.append(it)
    for it in outs:
        if len(out_sel) >= 24:
            break
        if it not in out_sel:
            out_sel.append(it)
    selected.extend(out_sel)

    selected.extend(sorted(by_cat["ARC"], key=lambda x: -x["score"])[:10])

    # Eukaryotes: prefer Cohort A canonical genomes across max supergroups (exclude anaerobic co-culture protists from single-gene seed trees if plenty of clean genomes exist)
    euks = sorted(by_cat["EUK"], key=lambda x: (0 if x["cohort"] == "A" else 1, -x["score"]))
    seen_sg = defaultdict(int)
    euk_sel = []
    for it in euks:
        if seen_sg[it["sg"]] < 2 and len(euk_sel) < 24:
            seen_sg[it["sg"]] += 1
            euk_sel.append(it)
    for it in euks:
        if len(euk_sel) >= 24:
            break
        if it not in euk_sel:
            euk_sel.append(it)
    selected.extend(euk_sel)

    seqs = extract_seqs({it["tid"]: it["pid"] for it in selected}, path_map)
    with open(raw_faa, "w") as out_f:
        for i, it in enumerate(selected):
            s = seqs.get(it["tid"], "")
            if len(s) < 25:
                continue
            lbl = f"{it['cat']}_{clean_tag(it['sg'])}_{clean_tag(it['org'])}_{i:02d}"
            out_f.write(f">{lbl}\n{s}\n")

    # 1. MAFFT alignment
    if not aln_faa.exists() or aln_faa.stat().st_size == 0:
        with open(aln_faa, "w") as af:
            subprocess.run(["mafft", "--auto", "--thread", str(n_threads), "--quiet", str(raw_faa)], stdout=af, stderr=subprocess.DEVNULL, check=True)

    # 2. BMGE trimming (fallback to ClipKIT smart-gap if <60 cols)
    trim_tool = "BMGE"
    if not trm_faa.exists() or trm_faa.stat().st_size == 0:
        subprocess.run(["bmge", "-i", str(aln_faa), "-t", "AA", "-m", "BLOSUM30", "-h", "0.55", "-g", "0.5", "-of", str(trm_faa)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        tlen = len(next(SeqIO.parse(trm_faa, "fasta")).seq) if trm_faa.exists() and trm_faa.stat().st_size > 0 else 0
        if tlen < 60:
            trim_tool = "ClipKIT"
            subprocess.run(["clipkit", str(aln_faa), "-m", "smart-gap", "-o", str(trm_faa)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    recs = [r for r in SeqIO.parse(trm_faa, "fasta") if len(str(r.seq).replace("-", "").replace("X", "")) >= 15]
    SeqIO.write(recs, trm_faa, "fasta")
    aln_cols = len(recs[0].seq)

    # 3. IQ-TREE 3 PMSF LG+C20+F+G4 (1,000 SH-aLRT + 1,000 UFBoot)
    t0 = time.time()
    model = "LG+C20+F+G4_PMSF"
    ram_fn = make_ram_limiter(max_ram_gb)
    mem_flags = iqtree_mem_args(iqtree_mem_gb)
    if not treefile.exists():
        guide_tree = d_dir / "guide.treefile"
        if not guide_tree.exists():
            subprocess.run(
                [IQTREE_BIN, "-s", str(trm_faa), "-m", "LG+F+G4", "-fast", "-T", str(n_threads), *mem_flags, "-seed", "42", "-pre", str(guide_pre), "-redo"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, preexec_fn=ram_fn, check=True,
            )
        subprocess.run(
            [IQTREE_BIN, "-s", str(trm_faa), "-m", "LG+C20+F+G4", "-ft", str(guide_tree), "-bb", "1000", "-alrt", "1000", "-T", str(n_threads), *mem_flags, "-seed", "42", "-pre", str(iq_pre), "-redo"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, preexec_fn=ram_fn, check=True,
        )

    audit = audit_unrooted_treefile(treefile)
    dt = time.time() - t0
    log(f"  [Tree] {pfam_acc} {short_name:15s} ({len(recs):2d}x{aln_cols:3d}aa {dt:5.1f}s) | {audit['key_tree_evidence']} -> {audit['tree_verdict']}")
    return {
        "pfam_acc": pfam_acc,
        "short_name": short_name,
        "module_class": mod_class,
        "trim_tool": trim_tool,
        "aln_cols": aln_cols,
        "model": model,
        **audit,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=str, default="config/config.yaml")
    ap.add_argument("--threads", type=int, default=None)
    args = ap.parse_args()

    max_cpus, max_ram_gb, iqtree_mem_gb = load_compute_limits(Path(args.config))
    n_threads = max_cpus if args.threads is None else max(1, args.threads)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    TREE_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    lib_hmm = download_pfam_hmms()

    df_a = pd.read_csv(DATA_DIR / "trackD_cohort_a_taxa.tsv", sep="\t")
    df_a["cohort"] = "A"
    df_b = pd.read_csv(DATA_DIR / "trackD_cohort_b_taxa.tsv", sep="\t")
    df_b["cohort"] = "B"
    df_a["clade_grp"] = df_a.apply(classify_clade, axis=1)
    df_b["clade_grp"] = df_b.apply(classify_clade, axis=1)
    df_all = pd.concat([df_a, df_b], ignore_index=True)

    # Deduplicate proteomes by taxon_id for HMMER scanning (306 unique files across 324 cohort entries)
    uniq_jobs = []
    seen = set()
    for _, r in df_all.iterrows():
        tid = str(r["taxon_id"])
        if tid not in seen:
            seen.add(tid)
            uniq_jobs.append((tid, str(r["local_relpath"]), str(lib_hmm)))

    log(f"Scanning {len(uniq_jobs)} unique cellular proteomes (324 cohort entries) against 16 Pfam-A HMMs (--cut_ga, {n_threads} workers)...")
    hits_by_tid: Dict[str, Dict[str, List[Tuple[float, float, str]]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_threads) as pool:
        for tid, hdict in pool.map(scan_one_proteome, uniq_jobs):
            hits_by_tid[tid] = hdict
    log(f"  HMMER3 --cut_ga scan complete in {time.time() - t_start:.1f}s.")

    # Build prevalence table across Cohort A (221) and Disjoint Cohort B (103)
    prev_rows = []
    rep_rows = []
    for pf, short, mod_cls, run_tree, role in TARGET_MARKERS:
        def count_grp(df_sub: pd.DataFrame, grp: str) -> Tuple[int, int]:
            sub = df_sub[df_sub["clade_grp"] == grp]
            n = len(sub)
            k = sum(1 for tid in sub["taxon_id"] if pf in hits_by_tid.get(str(tid), {}))
            return k, n

        mag_a, n_mag_a = count_grp(df_a, "Magnetococcia")
        mag_a_t1_sub = df_a[(df_a["clade_grp"] == "Magnetococcia") & (df_a["quality_tier"] == "Tier1_HQ_Prokaryote")]
        mag_a_t1 = sum(1 for tid in mag_a_t1_sub["taxon_id"] if pf in hits_by_tid.get(str(tid), {}))
        n_mag_a_t1 = len(mag_a_t1_sub)
        alp_a, n_alp_a = count_grp(df_a, "Crown_Alphaproteobacteria")
        out_a, n_out_a = count_grp(df_a, "Bacterial_Outgroups")
        arc_a, n_arc_a = count_grp(df_a, "Archaea")
        euk_a, n_euk_a = count_grp(df_a, "Euk_Mitochondriate")
        ami_a, n_ami_a = count_grp(df_a, "Euk_Amitochondriate")

        mag_b, n_mag_b = count_grp(df_b, "Magnetococcia")
        alp_b, n_alp_b = count_grp(df_b, "Crown_Alphaproteobacteria")
        out_b, n_out_b = count_grp(df_b, "Bacterial_Outgroups")
        arc_b, n_arc_b = count_grp(df_b, "Archaea")
        euk_b, n_euk_b = count_grp(df_b, "Euk_Mitochondriate")

        # Count distinct eukaryotic supergroups in Cohort A + B
        euk_sgs = set()
        for _, er in df_all[df_all["clade_grp"] == "Euk_Mitochondriate"].iterrows():
            if pf in hits_by_tid.get(str(er["taxon_id"]), {}):
                euk_sgs.add(str(er["supergroup_or_phylum"]))

        # Two-sided Fisher's exact test: Crown Alpha vs Magnetococcia (Cohort A and Cohort B)
        _, p_a = fisher_exact([[alp_a, n_alp_a - alp_a], [mag_a, n_mag_a - mag_a]])
        _, p_b = fisher_exact([[alp_b, n_alp_b - alp_b], [mag_b, n_mag_b - mag_b]])

        prev_rows.append({
            "pfam_acc": pf,
            "short_name": short,
            "module_class": mod_cls,
            "biological_role": role,
            "mag_a_t1": f"{mag_a_t1}/{n_mag_a_t1}",
            "mag_a": f"{mag_a}/{n_mag_a}",
            "mag_a_pct": round(100.0 * mag_a / max(1, n_mag_a), 1),
            "alpha_a": f"{alp_a}/{n_alp_a}",
            "alpha_a_pct": round(100.0 * alp_a / max(1, n_alp_a), 1),
            "out_a": f"{out_a}/{n_out_a}",
            "out_a_pct": round(100.0 * out_a / max(1, n_out_a), 1),
            "arc_a": f"{arc_a}/{n_arc_a}",
            "euk_a": f"{euk_a}/{n_euk_a}",
            "euk_a_pct": round(100.0 * euk_a / max(1, n_euk_a), 1),
            "amito_monocercomonoides": f"{ami_a}/{n_ami_a}",
            "mag_b": f"{mag_b}/{n_mag_b}",
            "mag_b_pct": round(100.0 * mag_b / max(1, n_mag_b), 1),
            "alpha_b": f"{alp_b}/{n_alp_b}",
            "alpha_b_pct": round(100.0 * alp_b / max(1, n_alp_b), 1),
            "out_b": f"{out_b}/{n_out_b}",
            "out_b_pct": round(100.0 * out_b / max(1, n_out_b), 1),
            "arc_b": f"{arc_b}/{n_arc_b}",
            "euk_b": f"{euk_b}/{n_euk_b}",
            "euk_b_pct": round(100.0 * euk_b / max(1, n_euk_b), 1),
            "euk_supergroups_total": len(euk_sgs),
            "fisher_p_alpha_vs_mag_A": float(f"{p_a:.3e}"),
            "fisher_p_alpha_vs_mag_B": float(f"{p_b:.3e}"),
        })

        # Out-of-sample replication check
        if pf == "PF11761":
            # Ancestral anaerobic B12 lost on H2 stem (higher in Mag than Crown Alpha)
            rep_ok = (mag_a / n_mag_a > alp_a / n_alp_a) and (mag_b / n_mag_b > alp_b / n_alp_b) and (p_a < 1e-4) and (p_b < 1e-3)
        else:
            rep_ok = (alp_a / n_alp_a > mag_a / n_mag_a) and (alp_b / n_alp_b > mag_b / n_mag_b) and (p_a < 1e-4) and (p_b < 1e-3)
        rep_rows.append({
            "pfam_acc": pf,
            "short_name": short,
            "module_class": mod_cls,
            "cohort_a_summary": f"Mag={mag_a}/{n_mag_a} vs Alpha={alp_a}/{n_alp_a} (Out={out_a}/{n_out_a}, p={p_a:.2e})",
            "cohort_b_summary": f"HoldoutMag={mag_b}/{n_mag_b} vs DisjointAlpha={alp_b}/{n_alp_b} (10NewPhyla={out_b}/{n_out_b}, p={p_b:.2e})",
            "replication_status": "REPLICATED" if rep_ok else "CHECK",
        })

    prev_df = pd.DataFrame(prev_rows)
    prev_df.to_csv(OUT_DIR / "h2_oxphos_ecology_cohort_prevalence.tsv", sep="\t", index=False)
    rep_df = pd.DataFrame(rep_rows)
    rep_df.to_csv(OUT_DIR / "h2_oxphos_cohort_a_vs_b_replication.tsv", sep="\t", index=False)
    log("Cohort A & Disjoint Cohort B Prevalence Summary:")
    print(prev_df[["pfam_acc", "short_name", "mag_a", "alpha_a", "out_a", "euk_a", "amito_monocercomonoides", "mag_b", "alpha_b", "out_b", "fisher_p_alpha_vs_mag_A"]].to_string(index=False), flush=True)

    # Infer 11 single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies for all Class I + Class II mitochondrial markers
    log("Inferring 11 single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies (1,000 SH-aLRT / 1,000 UFBoot)...")
    tree_rows = []
    for pf, short, mod_cls, run_tree, _ in TARGET_MARKERS:
        if not run_tree:
            continue
        trow = build_and_infer_tree(pf, short, mod_cls, df_all, hits_by_tid, n_threads, max_ram_gb, iqtree_mem_gb)
        tree_rows.append(trow)
        pd.DataFrame(tree_rows).to_csv(OUT_DIR / "h2_oxphos_ml_tree_validation.tsv", sep="\t", index=False)

    log(f"[DONE] Stage 16 H2 Multi-Complex OXPHOS and Ecology Validation finished in {(time.time() - t_start)/60:.1f} min!")


if __name__ == "__main__":
    main()
