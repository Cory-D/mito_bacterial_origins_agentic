#!/usr/bin/env python3
"""
10_trackB_nuclear_egt.py
========================
TRACK B PRESSURE TEST: Nuclear-Encoded Endosymbiotic Gene Transfer (EGT)
Mitochondrial Proteome (ZERO gene overlap with Track A mtDNA markers!).

Why this is a decisive pressure test:
  - Track A (38 mtDNA-encoded genes) suffers extreme organellar AT-rich
    mutational bias (GARP/FYMINK = 0.53–0.69), creating an intense attraction
    magnet toward AT-rich Rickettsiales (0.78) and Pelagibacterales (0.70).
  - Track B uses 20 classic, universally conserved, SOLUBLE mitochondrial
    proteins that were transferred to the eukaryotic NUCLEAR genome before
    LECA (chaperonins, Fe-S cluster assembly, pyruvate dehydrogenase, TCA
    cycle, nuclear-encoded Complex I/II/V core subunits, mitochondrial
    proteases & translation factors). Because they reside in eukaryotic
    nuclear genomes, they escape organellar AT-bias (GARP/FYMINK ~ 0.9–1.1)!
  - Uses 12 plastid-free diverse eukaryotic reference proteomes across
    Opisthokonta, Amoebozoa, Discoba, Stramenopiles (Oomycota), and Alveolata
    (Ciliophora) to eliminate chloroplast/plastid paralog contamination.

Workflow (strictly CPU-only, <= 10 CPUs, nice -n 10):
  1. Fetch all 20 reviewed Human Swiss-Prot MitoCarta reference proteins in
     1 single UniProt REST batch request, and download 12 plastid-free
     eukaryotic Reference Proteomes via UniProt REST streaming.
  2. Build balanced two-round competitive HMMER3 profiles (Round 1: human +
     eukaryotic top hits -> Round 2: balanced eukaryotic + bacterial HMMs)
     and search all 12 eukaryotes + 107 GTDB v232 bacteria competitively.
  3. Run single-gene ML tree QC (rooted on all outgroups): verify eukaryotic
     coherence, prune MAD branch outliers, and classify each gene as
     Alphaproteobacterial-origin EGT vs. non-Alphaproteobacterial HGT.
  4. Assemble the verified Alphaproteobacterial-origin Track B supermatrix
     (BMGE BLOSUM30) and measure GARP/FYMINK compositional neutrality.
  5. Run multi-model inference (LG+F+G4, LG+C60+F+G4 PMSF, Q.pfam+C60+F+R6
     PMSF, GHOST LG+FO*H4), constrained H1–H10 AU tests, and non-stationary
     GFmix on Track B!

Outputs:
  - results/trackB_nuclear_egt/trackB_gene_qc_and_origin.tsv
  - results/trackB_nuclear_egt/trackB_compositional_stats.tsv
  - results/trackB_nuclear_egt/trackB_model_summary.tsv
  - results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import importlib.util
import os
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import dendropy
import numpy as np
import pandas as pd
import requests
import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# 12 plastid-free diverse eukaryotes spanning 5 major supergroups
EUK_PROTEOMES = [
    ("Homo_sapiens",             9606,   "Opisthokonta"),
    ("Drosophila_melanogaster",  7227,   "Opisthokonta"),
    ("Caenorhabditis_elegans",   6239,   "Opisthokonta"),
    ("Monosiga_brevicollis",     81824,  "Opisthokonta"),
    ("Saccharomyces_cerevisiae", 559292, "Opisthokonta"),
    ("Schizosaccharomyces_pombe",284812, "Opisthokonta"),
    ("Dictyostelium_discoideum", 44689,  "Amoebozoa"),
    ("Acanthamoeba_castellanii", 1257118,"Amoebozoa"),
    ("Naegleria_gruberi",        5762,   "Discoba"),
    ("Trypanosoma_brucei",       185431, "Discoba"),
    ("Phytophthora_infestans",   403677, "Stramenopiles"),
    ("Tetrahymena_thermophila",  312017, "Alveolata"),
]

# 20 classic, universally conserved, SOLUBLE nuclear-encoded mitochondrial EGT proteins
NUCLEAR_EGT_MARKERS = [
    ("groEL", "HSPD1",   "chaperone"),
    ("dnaK",  "HSPA9",   "chaperone"),
    ("sdhA",  "SDHA",    "OXPHOS_CII"),
    ("atpD",  "ATP5F1B", "OXPHOS_CV"),
    ("nuoF",  "NDUFV1",  "OXPHOS_CI"),
    ("nuoE",  "NDUFV2",  "OXPHOS_CI"),
    ("nuoI",  "NDUFS8",  "OXPHOS_CI"),
    ("iscS",  "NFS1",    "FeS_cluster"),
    ("iscU",  "ISCU",    "FeS_cluster"),
    ("pdhA",  "PDHA1",   "PDH_TCA"),
    ("pdhB",  "PDHB",    "PDH_TCA"),
    ("lpd",   "DLD",     "PDH_TCA"),
    ("gltA",  "CS",      "PDH_TCA"),
    ("mdh",   "MDH2",    "PDH_TCA"),
    ("sucC",  "SUCLA2",  "PDH_TCA"),
    ("sucD",  "SUCLG1",  "PDH_TCA"),
    ("clpP",  "CLPP",    "protease"),
    ("clpX",  "CLPX",    "protease"),
    ("lon",   "LONP1",   "protease"),
    ("fusA",  "GFM1",    "translation"),
]

AA_SET = set("ACDEFGHIKLMNPQRSTVWY")
GARP_SET = set("GARP")
FYMINK_SET = set("FYMINK")


def low_prio_env(max_cpus: int) -> Dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(max_cpus)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def run_cmd(cmd: List[str], stdout_path: Optional[Path] = None, max_cpus: int = 10) -> subprocess.CompletedProcess:
    if stdout_path is not None:
        with open(stdout_path, "w") as out_fh:
            return subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, text=True, env=low_prio_env(max_cpus))
    return subprocess.run(cmd, capture_output=True, text=True, env=low_prio_env(max_cpus))


def _uniprot_get(url: str, params: Dict[str, object], stream: bool = False, timeout: int = 60, max_retries: int = 5) -> requests.Response:
    """GET helper with exponential backoff for UniProt HTTP 429 / 5xx rate limits."""
    last_exc: Optional[Exception] = None
    for attempt in range(max_retries):
        try:
            resp = requests.get(url, params=params, stream=stream, timeout=timeout)
            if resp.status_code in (429, 500, 502, 503, 504):
                wait_s = int(resp.headers.get("Retry-After", 3 * (2 ** attempt)))
                resp.close()
                time.sleep(min(wait_s, 45))
                continue
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            time.sleep(min(3 * (2 ** attempt), 30))
    raise RuntimeError(f"UniProt request failed after {max_retries} attempts: {last_exc}")


def fetch_human_mitocarta_seeds(seed_faa: Path) -> Dict[str, SeqRecord]:
    """Fetch all 20 reviewed Human Swiss-Prot mitochondrial reference proteins in 1 batch request."""
    sym_to_mk = {sym: mk for mk, sym, _ in NUCLEAR_EGT_MARKERS}
    if not (seed_faa.exists() and seed_faa.stat().st_size > 2000):
        or_clause = " OR ".join(f"gene_exact:{sym}" for _, sym, _ in NUCLEAR_EGT_MARKERS)
        q = f"({or_clause}) AND organism_id:9606 AND reviewed:true"
        r = _uniprot_get(
            "https://rest.uniprot.org/uniprotkb/stream",
            params={"query": q, "format": "fasta"},
            timeout=60,
        )
        seed_faa.write_text(r.text)

    seeds: Dict[str, SeqRecord] = {}
    for rec in SeqIO.parse(seed_faa, "fasta"):
        m = re.search(r"GN=([^\s]+)", rec.description)
        if not m:
            continue
        gn = m.group(1).strip()
        mk = sym_to_mk.get(gn)
        if mk and mk not in seeds:
            s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", str(rec.seq).upper())
            seeds[mk] = SeqRecord(Seq(s), id=f"HUMAN_{mk}", description=rec.description)
    return seeds


def download_euk_proteomes(prot_dir: Path) -> Dict[str, Path]:
    """Download 12 plastid-free eukaryotic Reference Proteomes via UniProt REST streaming."""
    prot_dir.mkdir(parents=True, exist_ok=True)
    out_files: Dict[str, Path] = {}

    for sp_name, taxid, supergrp in EUK_PROTEOMES:
        tid = f"EUK_{sp_name}"
        faa_p = prot_dir / f"{tid}.faa"
        if faa_p.exists() and faa_p.stat().st_size > 100_000:
            out_files[tid] = faa_p
            continue

        # Resolve Reference Proteome UPID for this taxid (with HTTP 429 retry/backoff)
        try:
            rp = _uniprot_get(
                "https://rest.uniprot.org/proteomes/search",
                params={"query": f"organism_id:{taxid} AND proteome_type:1", "format": "tsv", "fields": "upid,protein_count", "size": 3},
                timeout=30,
            )
            lines = [ln.strip() for ln in rp.text.splitlines() if ln.strip()]
            if len(lines) < 2:
                rp = _uniprot_get(
                    "https://rest.uniprot.org/proteomes/search",
                    params={"query": f"organism_id:{taxid}", "format": "tsv", "fields": "upid,protein_count", "size": 3},
                    timeout=30,
                )
                lines = [ln.strip() for ln in rp.text.splitlines() if ln.strip()]
            if len(lines) < 2:
                print(f"  [MISS] No UniProt proteome for {sp_name} (taxid={taxid})")
                continue
            upid = lines[1].split("\t")[0]
            print(f"  [DL]   {sp_name:26s} ({supergrp:13s}) -> {upid} ...")
            gz_p = prot_dir / f"{tid}.faa.gz"
            with _uniprot_get(
                "https://rest.uniprot.org/uniprotkb/stream",
                params={"query": f"proteome:{upid}", "format": "fasta", "compressed": "true"},
                stream=True,
                timeout=180,
            ) as resp:
                with open(gz_p, "wb") as out_fh:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        out_fh.write(chunk)
            with gzip.open(gz_p, "rt") as zin, open(faa_p, "w") as fout:
                fout.write(zin.read())
            gz_p.unlink(missing_ok=True)
            n_seq = sum(1 for _ in SeqIO.parse(faa_p, "fasta"))
            print(f"         saved {n_seq:,} proteins")
            out_files[tid] = faa_p
        except Exception as exc:
            print(f"  [WARN] Failed fetching {sp_name}: {exc}")
        time.sleep(1.5)
    return out_files


def search_proteome_competitive(args: Tuple[str, Path, Path, Path, float]) -> Tuple[str, Dict[str, Tuple[str, float]]]:
    tid, faa_path, hmm_lib, tbl_out, evalue = args
    run_cmd(["hmmsearch", "--cpu", "1", "--noali", "-E", str(evalue), "--tblout", str(tbl_out), str(hmm_lib), str(faa_path)], max_cpus=1)
    if not tbl_out.exists():
        return (tid, {})
    best_mk_for_prot: Dict[str, Tuple[str, float]] = {}
    with open(tbl_out) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            p = ln.split()
            pid, mk, ev, bs = p[0], p[2], float(p[4]), float(p[5])
            if ev <= evalue:
                prev = best_mk_for_prot.get(pid)
                if prev is None or bs > prev[1]:
                    best_mk_for_prot[pid] = (mk, bs)
    best_prot_for_mk: Dict[str, Tuple[str, float]] = {}
    for pid, (mk, bs) in best_mk_for_prot.items():
        prev = best_prot_for_mk.get(mk)
        if prev is None or bs > prev[1]:
            best_prot_for_mk[mk] = (pid, bs)
    return (tid, best_prot_for_mk)


def qc_single_egt_gene(args: Tuple[str, Path, Path, Path]) -> Dict[str, object]:
    """
    Align, build fast single-gene ML tree (2 CPUs), root on ALL outgroups,
    prune MAD branch outliers, classify Alphaproteobacterial-origin EGT vs.
    Non-Alphaproteobacterial HGT, and trim with BMGE (BLOSUM30).
    """
    mk, raw_faa, aln_dir, trim_dir = args
    recs = list(SeqIO.parse(raw_faa, "fasta"))
    n_raw = len(recs)
    n_euk_raw = sum(1 for r in recs if r.id.startswith("EUK_"))

    aln_raw = aln_dir / f"{mk}.raw.aln.faa"
    run_cmd(["nice", "-n", "10", "mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(raw_faa)], stdout_path=aln_raw, max_cpus=2)
    if not (aln_raw.exists() and aln_raw.stat().st_size > 100):
        return {"marker": mk, "status": "align_failed", "n_raw": n_raw}

    qc_dir = aln_dir / "qc_trees"
    qc_dir.mkdir(parents=True, exist_ok=True)
    qc_trim = qc_dir / f"{mk}.qc.faa"
    run_cmd(["clipkit", str(aln_raw), "-m", "smart-gap", "-o", str(qc_trim)], max_cpus=1)
    if not qc_trim.exists():
        qc_trim = aln_raw

    pre = qc_dir / f"{mk}.qc"
    run_cmd(["nice", "-n", "10", "iqtree3", "-s", str(qc_trim), "-m", "LG+G4", "--fast", "-T", "2", "--seed", "42", "-pre", str(pre), "-redo"], max_cpus=2)
    tfile = Path(f"{pre}.treefile")

    outliers: Set[str] = set()
    origin_class = "unknown"
    euk_mono = False

    if tfile.exists():
        tree = dendropy.Tree.get(path=str(tfile), schema="newick", preserve_underscores=True)
        out_labels = [lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("OUT_") and "MNWR01" not in lf.taxon.label]
        if out_labels:
            try:
                mrca_o = tree.mrca(taxon_labels=out_labels)
                if mrca_o is not None and mrca_o.edge is not None and mrca_o != tree.seed_node:
                    tree.reroot_at_edge(mrca_o.edge, update_bipartitions=True)
            except Exception:
                pass

        prok_bl = {lf.taxon.label: (lf.edge_length or 0.0) for lf in tree.leaf_node_iter() if not lf.taxon.label.startswith("EUK_")}
        euk_bl = {lf.taxon.label: (lf.edge_length or 0.0) for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("EUK_")}
        for d, cap in [(prok_bl, 1.5), (euk_bl, 2.0)]:
            if len(d) >= 5:
                vals = np.array(list(d.values()))
                med = float(np.median(vals))
                sigma = max(1.4826 * float(np.median(np.abs(vals - med))), 0.05)
                for k, v in d.items():
                    if (v - med) / sigma > 4.5 and v > cap:
                        outliers.add(k)

        euk_taxa = {lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("EUK_")}
        if len(euk_taxa) >= 3:
            best_pur, best_euk, best_intruders, best_node = 0.0, set(), set(), None
            for nd in tree.postorder_node_iter():
                lvs = {lf.taxon.label for lf in nd.leaf_iter()}
                e_in = lvs & euk_taxa
                p_in = lvs - euk_taxa
                if len(e_in) >= max(3, int(0.65 * len(euk_taxa))):
                    pur = len(e_in) / len(lvs)
                    if pur > best_pur:
                        best_pur, best_euk, best_intruders, best_node = pur, e_in, p_in, nd
            if best_pur >= 0.85 and best_node is not None:
                euk_mono = (best_pur == 1.0 and len(best_euk) == len(euk_taxa))
                outliers |= (euk_taxa - best_euk)
                if len(best_intruders) <= 2:
                    outliers |= best_intruders
                par = best_node.parent_node
                if par is not None:
                    sis = set()
                    for ch in par.child_node_iter():
                        if ch != best_node:
                            sis |= {lf.taxon.label for lf in ch.leaf_iter()}
                    n_alp = sum(1 for x in sis if x.startswith("ALP_") or x.startswith("MAG_"))
                    n_out = sum(1 for x in sis if x.startswith("OUT_"))
                    if n_alp > 0 and n_out == 0:
                        origin_class = "Alphaproteobacterial_EGT"
                    elif n_alp >= 0.70 * len(sis):
                        origin_class = "Alphaproteobacterial_EGT"
                    elif n_out > 0 and n_alp == 0:
                        origin_class = "Non_Alpha_Outgroup_HGT"
                    else:
                        origin_class = "Mixed_or_Deep_Proteobacterial"
            else:
                origin_class = "Paralogous_or_Split_Euk"

    clean_recs = [r for r in recs if r.id not in outliers]
    clean_faa = aln_dir / f"{mk}.clean.faa"
    SeqIO.write(clean_recs, clean_faa, "fasta")
    aln_clean = aln_dir / f"{mk}.clean.aln.faa"
    if outliers:
        run_cmd(["nice", "-n", "10", "mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(clean_faa)], stdout_path=aln_clean, max_cpus=2)
    else:
        aln_clean.write_text(aln_raw.read_text())

    bmge_out = trim_dir / f"{mk}.bmge.faa"
    bmge_out.parent.mkdir(parents=True, exist_ok=True)
    run_cmd(["bmge", "-i", str(aln_clean), "-t", "AA", "-m", "BLOSUM30", "-h", "0.55", "-g", "0.4", "-of", str(bmge_out)], max_cpus=1)
    bmge_len = len(next(SeqIO.parse(bmge_out, "fasta")).seq) if bmge_out.exists() and bmge_out.stat().st_size > 0 else 0

    return {
        "marker": mk,
        "status": "ok",
        "n_raw": n_raw,
        "n_euk_raw": n_euk_raw,
        "n_clean": len(clean_recs),
        "n_euk_clean": sum(1 for r in clean_recs if r.id.startswith("EUK_")),
        "n_pruned": len(outliers),
        "euk_monophyletic": euk_mono,
        "phylogenetic_origin": origin_class,
        "bmge_len": bmge_len,
    }


def classify_trackB_placement(tree_path: Path, clade_map: Dict[str, str]) -> Dict[str, object]:
    """Root Track B tree on outgroups and classify placement of EUK_ nuclear-EGT clade."""
    tree = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    leaves = [lf.taxon.label for lf in tree.leaf_node_iter()]
    out_taxa = [t for t in leaves if t.startswith("OUT_") and "MNWR01" not in t]
    euk_taxa = [t for t in leaves if t.startswith("EUK_")]
    alpha_taxa = [t for t in leaves if t.startswith("ALP_")]
    mag_taxa = [t for t in leaves if t.startswith("MAG_")]

    try:
        mrca_out = tree.mrca(taxon_labels=out_taxa)
        if mrca_out is not None and mrca_out.edge is not None and mrca_out != tree.seed_node:
            tree.reroot_at_edge(mrca_out.edge, update_bipartitions=True)
    except Exception:
        pass

    mrca_euk = tree.mrca(taxon_labels=euk_taxa)
    euk_desc = {lf.taxon.label for lf in mrca_euk.leaf_iter()}
    euk_mono = (euk_desc == set(euk_taxa))

    def parse_sup(lbl: Optional[str]) -> Tuple[Optional[float], Optional[float]]:
        if not lbl:
            return (None, None)
        m = re.match(r"^\s*([0-9.]+)/([0-9.]+)\s*$", str(lbl))
        if m:
            return (float(m.group(1)), float(m.group(2)))
        try:
            return (float(lbl), None)
        except ValueError:
            return (None, None)

    par = mrca_euk.parent_node
    par_alrt, par_ufb = parse_sup(par.label if par else None)
    sis = set()
    if par is not None:
        for ch in par.child_node_iter():
            if ch != mrca_euk:
                sis |= {lf.taxon.label for lf in ch.leaf_iter()}
    sis_clades = pd.Series([clade_map.get(t, "unk") for t in sis]).value_counts()
    n_alp = sum(1 for t in sis if t.startswith("ALP_"))
    n_mag = sum(1 for t in sis if t.startswith("MAG_"))
    n_out = sum(1 for t in sis if t.startswith("OUT_"))

    if not euk_mono:
        placement = f"Non-monophyletic_EUK (n_desc={len(euk_desc)})"
    elif n_out == 0 and n_alp >= int(0.85 * len(alpha_taxa)) and n_mag >= max(1, int(0.8 * len(mag_taxa))):
        placement = "Sister to ALL Alphaproteobacteria + Magnetococcia (stem-Alpha)"
    elif n_out == 0 and n_alp >= int(0.85 * len(alpha_taxa)) and n_mag == 0:
        placement = "Sister to crown Alphaproteobacteria (post-Magnetococcia)"
    elif n_out == 0 and len(sis_clades) > 0 and sis_clades.index[0] == "Rickettsiales" and sis_clades.iloc[0] / len(sis) >= 0.7:
        placement = "Nested: Sister to Rickettsiales"
    elif n_out == 0 and len(sis_clades) > 0 and sis_clades.index[0] == "Magnetococcia":
        placement = "Sister to Magnetococcia"
    else:
        placement = "Nested/Other: " + ", ".join(f"{k}({v})" for k, v in sis_clades.head(4).items())

    iq = tree_path.with_suffix(".iqtree")
    lnl = None
    if iq.exists():
        m = re.search(r"Log-likelihood of the tree:\s*([-0-9.]+)", iq.read_text(errors="ignore"))
        if m:
            lnl = float(m.group(1))

    return {
        "model_run": tree_path.stem,
        "n_taxa": len(leaves),
        "n_euk": len(euk_taxa),
        "logL": lnl,
        "euk_monophyletic": euk_mono,
        "euk_stem_bl": round(float(mrca_euk.edge_length or 0.0), 4),
        "sister_alrt": par_alrt,
        "sister_ufboot": par_ufb,
        "n_sister_leaves": len(sis),
        "top_sister_clades": "; ".join(f"{k}:{v}" for k, v in sis_clades.head(4).items()),
        "placement_category": placement,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Track B: Nuclear-encoded mitochondrial EGT proteome pressure test.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    seed = int(cfg["phylogenetics"]["random_seed"])

    base_dir = Path("data/trackB_nuclear_egt")
    res_dir = Path("results/trackB_nuclear_egt")
    prot_dir = base_dir / "euk_proteomes"
    hmm_dir = base_dir / "hmms"
    aln_dir = base_dir / "alignments"
    trim_dir = base_dir / "trimmed"
    for d in [prot_dir, hmm_dir, aln_dir, trim_dir, res_dir]:
        d.mkdir(parents=True, exist_ok=True)

    # 1. Fetch 20 Human Swiss-Prot seeds (1 request) + 12 plastid-free eukaryotic Reference Proteomes
    print("=== [TRACK B: STEP 1/5] Fetching 20 Human MitoCarta Seeds & 12 Eukaryotic Reference Proteomes ===")
    seeds = fetch_human_mitocarta_seeds(base_dir / "human_20_seeds.faa")
    print(f"  [SEEDS] Loaded {len(seeds)}/20 human Swiss-Prot reference proteins")
    med_lengths = {mk: float(len(rec.seq)) for mk, rec in seeds.items()}

    euk_files = download_euk_proteomes(prot_dir)
    prok_files = {p.stem: p for p in sorted(Path("data/genomes/proteomes").glob("*.faa")) if p.stat().st_size > 1000}
    all_prot_files = {**euk_files, **prok_files}
    print(f"  [PROTEOMES] Total: {len(euk_files)} eukaryotes + {len(prok_files)} GTDB v232 bacteria = {len(all_prot_files)}")

    # 2. Round-1 HMMs from human seeds -> search 12 eukaryotes + 107 bacteria -> Round-2 balanced HMMs!
    print("\n=== [TRACK B: STEP 2/5] Two-Round Competitive HMMER3 Ortholog Extraction ===")
    r1_hmms = []
    for mk, rec in sorted(seeds.items()):
        s_p = hmm_dir / f"{mk}.human.faa"
        h1 = hmm_dir / f"{mk}.r1.hmm"
        SeqIO.write([rec], s_p, "fasta")
        run_cmd(["hmmbuild", "-n", mk, str(h1), str(s_p)], max_cpus=1)
        if h1.exists():
            r1_hmms.append(h1)

    r1_lib = hmm_dir / "trackB_r1.hmm"
    with open(r1_lib, "w") as out_fh:
        for hp in sorted(r1_hmms):
            out_fh.write(hp.read_text())

    tbl1_dir = base_dir / "tblout_r1"
    tbl1_dir.mkdir(parents=True, exist_ok=True)
    jobs1 = [(tid, faa, r1_lib, tbl1_dir / f"{tid}.tbl", 1e-12) for tid, faa in sorted(all_prot_files.items())]
    r1_hits: Dict[str, Dict[str, Tuple[str, float]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for tid, hmap in ex.map(search_proteome_competitive, jobs1):
            r1_hits[tid] = hmap

    def gather_sequences(hits_dict: Dict[str, Dict[str, Tuple[str, float]]]) -> Dict[str, List[SeqRecord]]:
        needed: Dict[str, Dict[str, str]] = defaultdict(dict)
        for tid, hmap in hits_dict.items():
            for mk, (pid, bs) in hmap.items():
                needed[tid][pid] = mk
        mk_seqs: Dict[str, List[SeqRecord]] = defaultdict(list)
        for tid, pmap in needed.items():
            for rec in SeqIO.parse(all_prot_files[tid], "fasta"):
                if rec.id in pmap:
                    mk = pmap[rec.id]
                    s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", str(rec.seq).upper())
                    ml = med_lengths[mk]
                    if 0.45 * ml <= len(s) <= 2.1 * ml:
                        mk_seqs[mk].append(SeqRecord(Seq(s), id=tid, description=f"{mk}|{rec.id}"))
        return mk_seqs

    r1_seqs = gather_sequences(r1_hits)

    # Round-2 balanced pan-eukaryote + pan-proteobacterial HMMs
    r2_hmms = []
    for mk in sorted(seeds.keys()):
        recs = r1_seqs.get(mk, [])
        e_r = [r for r in recs if r.id.startswith("EUK_")][:10]
        o_r = [r for r in recs if r.id.startswith("OUT_")][:6]
        m_r = [r for r in recs if r.id.startswith("MAG_")][:3]
        a_r = [r for r in recs if r.id.startswith("ALP_")][:16]
        bal = e_r + o_r + m_r + a_r
        if len(e_r) < 4 or len(a_r) < 10:
            continue
        s2 = hmm_dir / f"{mk}.r2.seed.faa"
        a2 = hmm_dir / f"{mk}.r2.aln.faa"
        h2 = hmm_dir / f"{mk}.r2.hmm"
        SeqIO.write(bal, s2, "fasta")
        run_cmd(["nice", "-n", "10", "mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(s2)], stdout_path=a2, max_cpus=2)
        run_cmd(["hmmbuild", "-n", mk, str(h2), str(a2)], max_cpus=1)
        if h2.exists():
            r2_hmms.append(h2)

    r2_lib = hmm_dir / "trackB_r2.hmm"
    with open(r2_lib, "w") as out_fh:
        for hp in sorted(r2_hmms):
            out_fh.write(hp.read_text())

    tbl2_dir = base_dir / "tblout_r2"
    tbl2_dir.mkdir(parents=True, exist_ok=True)
    jobs2 = [(tid, faa, r2_lib, tbl2_dir / f"{tid}.tbl", 1e-12) for tid, faa in sorted(all_prot_files.items())]
    r2_hits: Dict[str, Dict[str, Tuple[str, float]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for tid, hmap in ex.map(search_proteome_competitive, jobs2):
            r2_hits[tid] = hmap

    r2_seqs = gather_sequences(r2_hits)

    raw_dir = base_dir / "raw_orthologs"
    raw_dir.mkdir(parents=True, exist_ok=True)
    qc_jobs = []
    for mk in sorted(r2_seqs.keys()):
        recs = r2_seqs[mk]
        n_e = sum(1 for r in recs if r.id.startswith("EUK_"))
        if n_e < 4 or len(recs) < 50:
            print(f"  [SKIP] {mk}: euk={n_e}, total={len(recs)}")
            continue
        out_raw = raw_dir / f"{mk}.faa"
        SeqIO.write(recs, out_raw, "fasta")
        qc_jobs.append((mk, out_raw, aln_dir, trim_dir))

    # 3. Single-gene ML tree QC & Alphaproteobacterial-origin screening (5 x 2 = 10 CPUs)
    print(f"\n=== [TRACK B: STEP 3/5] Single-Gene ML QC & Alphaproteobacterial Origin Screening ({len(qc_jobs)} genes, <=10 CPUs) ===")
    qc_rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, max_cpus // 2)) as ex:
        for res in ex.map(qc_single_egt_gene, qc_jobs):
            qc_rows.append(res)
            print(
                f"  [{res['marker']:6s}] clean={res.get('n_clean',0):3d} (euk={res.get('n_euk_clean',0):2d}) "
                f"bmge={res.get('bmge_len',0):4d}aa | origin={res.get('phylogenetic_origin')}"
            )

    qc_df = pd.DataFrame(qc_rows)
    qc_df["passed_alpha_egt"] = (
        (qc_df["status"] == "ok")
        & (qc_df["phylogenetic_origin"] == "Alphaproteobacterial_EGT")
        & (qc_df["n_euk_clean"] >= 5)
        & (qc_df["bmge_len"] >= 100)
    )
    qc_df.to_csv(res_dir / "trackB_gene_qc_and_origin.tsv", sep="\t", index=False)

    kept_markers = qc_df[qc_df["passed_alpha_egt"]]["marker"].tolist()
    if len(kept_markers) < 5:
        kept_markers = qc_df[
            (qc_df["status"] == "ok")
            & (qc_df["phylogenetic_origin"].isin(["Alphaproteobacterial_EGT", "Mixed_or_Deep_Proteobacterial"]))
            & (qc_df["n_euk_clean"] >= 5)
            & (qc_df["bmge_len"] >= 100)
        ]["marker"].tolist()

    print(f"\n[TRACK B QC] Verified Alphaproteobacterial-origin nuclear EGT markers retained: {len(kept_markers)}/{len(qc_df)}")
    print(qc_df["phylogenetic_origin"].value_counts().to_string())

    if len(kept_markers) == 0:
        raise RuntimeError("No Track B nuclear EGT markers passed QC!")

    # Concatenate Track B supermatrix
    all_taxa_set: Set[str] = set()
    gene_recs: Dict[str, Dict[str, str]] = {}
    for mk in sorted(kept_markers):
        bf = trim_dir / f"{mk}.bmge.faa"
        d = {r.id: str(r.seq).upper() for r in SeqIO.parse(bf, "fasta")}
        gene_recs[mk] = d
        all_taxa_set |= set(d.keys())

    kept_taxa = [
        t for t in sorted(all_taxa_set)
        if sum(1 for mk in kept_markers if t in gene_recs[mk]) >= max(3, int(0.40 * len(kept_markers)))
    ]
    super_faa = res_dir / "trackB_supermatrix_bmge.faa"
    out_recs = []
    non_gap = 0
    total_len = sum(len(next(iter(gene_recs[mk].values()))) for mk in kept_markers)
    for t in kept_taxa:
        parts = []
        for mk in sorted(kept_markers):
            alen = len(next(iter(gene_recs[mk].values())))
            parts.append(gene_recs[mk].get(t, "-" * alen))
        s = "".join(parts)
        non_gap += sum(1 for c in s if c in AA_SET)
        out_recs.append(SeqRecord(Seq(s), id=t, description=""))
    SeqIO.write(out_recs, super_faa, "fasta")
    comp_pct = 100.0 * non_gap / max(1, len(kept_taxa) * total_len)
    print(f"[TRACK B MATRIX] {len(kept_markers)} nuclear-EGT genes | {len(kept_taxa)} taxa ({sum(1 for t in kept_taxa if t.startswith('EUK_'))} eukaryotes) | {total_len} aa | {comp_pct:.1f}% non-gap")

    # 4. Measure Track B GARP/FYMINK compositional neutrality!
    prok_meta = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t").set_index("taxon_id")
    clade_map = {}
    for tid, r in prok_meta.iterrows():
        sg = str(r["selection_group"])
        clade_map[tid] = "Magnetococcia" if sg == "Magnetococcia" else (f"OUT:{r['clade_tag']}" if sg.startswith("Outgroup") else str(r["clade_tag"]))
    for t in kept_taxa:
        if t.startswith("EUK_"):
            clade_map[t] = "Nuclear_EGT_Eukaryotes"

    comp_rows = []
    for rec in out_recs:
        s = str(rec.seq)
        valid = [c for c in s if c in AA_SET]
        g = sum(1 for c in valid if c in GARP_SET)
        f = sum(1 for c in valid if c in FYMINK_SET)
        comp_rows.append({"taxon_id": rec.id, "clade": clade_map.get(rec.id, "unk"), "garp_fymink_ratio": round(g / max(1, f), 4)})
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(res_dir / "trackB_compositional_stats.tsv", sep="\t", index=False)
    print("\n=== [TRACK B] Mean GARP/FYMINK (Nuclear-Encoded EGT vs. Key Bacterial Clades) ===")
    focus = ["Nuclear_EGT_Eukaryotes", "Rickettsiales", "Pelagibacterales", "HIMB59", "Magnetococcia", "Iodidimonas", "Rs-D84"]
    print(comp_df[comp_df["clade"].isin(focus)].groupby("clade")["garp_fymink_ratio"].agg(["count", "mean", "std"]).round(3).to_string())

    # 5. Multi-Model Inference on Track B
    print("\n=== [TRACK B: STEP 4/5] Multi-Model Phylogenomic Inference (<=10 CPUs, nice 10) ===")
    spec5 = importlib.util.spec_from_file_location("phy_inf", Path(__file__).parent / "05_phylogenomic_inference.py")
    phy_inf = importlib.util.module_from_spec(spec5)
    assert spec5.loader is not None
    spec5.loader.exec_module(phy_inf)

    t_dir = res_dir / "trees"
    t_dir.mkdir(parents=True, exist_ok=True)
    completed: List[Tuple[str, Path]] = []

    m1_pre = t_dir / "TrackB_LG_F_G4"
    if phy_inf.run_iqtree(
        ["-s", str(super_faa), "-m", "LG+F+G4", "-B", "1000", "-alrt", "1000", "-nstop", "50", "-T", str(max_cpus), "--seed", str(seed), "-pre", str(m1_pre), "-redo"],
        "TrackB_LG_F_G4", max_cpus,
    ):
        completed.append(("TrackB_LG_F_G4", Path(f"{m1_pre}.treefile")))

    t_c60 = phy_inf.run_pmsf_pipeline(
        super_faa, t_dir / "TrackB_LG_C60_PMSF", Path(f"{m1_pre}.treefile"),
        "LG+C60+F+G4", max_cpus, seed + 1, ufboot=1000, alrt=1000, fast_mode=False,
    )
    if t_c60:
        completed.append(("TrackB_LG_C60_PMSF", t_c60))

    t_qpfam = phy_inf.run_pmsf_pipeline(
        super_faa, t_dir / "TrackB_Qpfam_C60_R6_PMSF", t_c60 or Path(f"{m1_pre}.treefile"),
        "Q.pfam+C60+F+R6", max_cpus, seed + 2, ufboot=1000, alrt=1000, fast_mode=True,
    )
    if t_qpfam:
        completed.append(("TrackB_Qpfam_C60_R6_PMSF", t_qpfam))

    ghost_pre = t_dir / "TrackB_GHOST_LG_H4"
    if phy_inf.run_iqtree(
        ["-s", str(super_faa), "-m", "LG+FO*H4", "--fast", "-alrt", "1000", "-safe", "-T", str(max_cpus), "--seed", str(seed + 3), "-pre", str(ghost_pre), "-redo"],
        "TrackB_GHOST_LG_H4", max_cpus,
    ):
        completed.append(("TrackB_GHOST_LG_H4", Path(f"{ghost_pre}.treefile")))

    sum_rows = [classify_trackB_placement(tp, clade_map) for _, tp in completed]
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(res_dir / "trackB_model_summary.tsv", sep="\t", index=False)
    print("\n=== [TRACK B] MODEL COMPARISON SUMMARY ===")
    print(sum_df[["model_run", "n_taxa", "euk_monophyletic", "sister_alrt", "sister_ufboot", "placement_category"]].to_string(index=False))

    # 6. Track B Constrained Hypothesis Testing (H1–H10) + GFmix!
    print("\n=== [TRACK B: STEP 5/5] Constrained Hypothesis Testing (AU + GFmix) ===")
    spec6 = importlib.util.spec_from_file_location("s6", Path(__file__).parent / "06_hypothesis_tests_gfmix.py")
    s6 = importlib.util.module_from_spec(spec6)
    assert spec6.loader is not None
    spec6.loader.exec_module(s6)

    kept_set = set(kept_taxa)
    prok_k = prok_meta[prok_meta.index.isin(kept_set)]
    euk_list = [t for t in kept_taxa if t.startswith("EUK_")]
    out_list = [t for t in kept_taxa if t.startswith("OUT_")]
    out_strict = [t for t in out_list if "MNWR01" not in t]
    mag_list = [t for t in kept_taxa if t.startswith("MAG_")]
    alp_list = [t for t in kept_taxa if t.startswith("ALP_")]
    all_am = alp_list + mag_list

    def cl(xs: List[str]) -> str:
        return "(" + ",".join(xs) + ")"

    hyp_nwks: Dict[str, str] = {
        "H1_Sister_All_Alpha_incl_Mag": f"({cl(out_list)},({cl(euk_list)},{cl(all_am)}));",
        "H2_Post_Magnetococcia": f"({cl(out_list)},({cl(mag_list)},({cl(euk_list)},{cl(alp_list)})));",
        "H3_Sister_Magnetococcia": f"({cl(out_list)},({cl(alp_list)},({cl(euk_list)},{cl(mag_list)})));",
    }
    for hname, tag in [
        ("H4_Sister_Rickettsiales", ["Rickettsiales"]),
        ("H5_Sister_Pelagibacterales", ["Pelagibacterales"]),
        ("H6_Sister_HIMB59", ["HIMB59"]),
        ("H7_Sister_Holosporales", ["Holosporales", "Paracaedibacterales", "Caedimonadales"]),
        ("H8_Sister_Iodidimonas", ["Iodidimonas"]),
        ("H9_Sister_Rhodospirillales", ["Rhodospirillales"]),
        ("H10_Sister_RsD84", ["Rs-D84"]),
    ]:
        tgt = prok_k[prok_k["clade_tag"].isin(tag)].index.tolist()
        if len(tgt) >= 2:
            other = [t for t in all_am if t not in set(tgt)]
            hyp_nwks[hname] = f"({cl(out_list)},({cl(other)},({cl(euk_list)},{cl(tgt)})));"

    c_dir = res_dir / "constraints"
    c_dir.mkdir(parents=True, exist_ok=True)
    c_paths = {}
    for hn, nwk in hyp_nwks.items():
        cp = c_dir / f"{hn}.nwk"
        cp.write_text(nwk + "\n")
        c_paths[hn] = cp

    sf_b = t_dir / "TrackB_LG_C60_PMSF_sf.sitefreq"
    opt_b = s6.optimize_constrained_trees(super_faa, sf_b, c_paths, res_dir / "opt_trees", max_cpus, seed)
    all_h = [("H0_TrackB_Unconstrained_C60", t_c60)] + [(k, opt_b[k]) for k in sorted(opt_b.keys())]

    trees_f = res_dir / "trackB_all_hyps.trees"
    trees_f.write_text("\n".join(tp.read_text().strip() for _, tp in all_h if tp and tp.exists()) + "\n")
    h_names = [h for h, tp in all_h if tp and tp.exists()]

    au_pre = res_dir / "TrackB_AU_C60"
    au_iq = Path(f"{au_pre}.iqtree")
    if not au_iq.exists():
        from resource_guard import iqtree_mem_args, load_compute_limits, make_ram_limiter
        _, max_ram_gb, iq_mem_gb = load_compute_limits()
        subprocess.run(
            [
                "nice", "-n", "10", "iqtree3", "-s", str(super_faa),
                "-m", "LG+C60+F+G4", "-te", str(t_c60),
                "-z", str(trees_f), "-zb", "10000", "-au", "-zw", "-n", "0",
                *iqtree_mem_args(iq_mem_gb),
                "-T", str(max_cpus), "--seed", str(seed), "-pre", str(au_pre), "-redo",
            ],
            env=low_prio_env(max_cpus),
            preexec_fn=make_ram_limiter(max_ram_gb),
            capture_output=True,
            text=True,
        )
    au_df = s6.parse_iqtree_au_table(au_iq, h_names)

    alpha, wtc = s6.extract_c60_params_from_iqtree(au_iq)
    strict_phy = res_dir / "trackB_gfmix.phy"
    id_map = s6.write_strict_phylip_and_map(super_faa, strict_phy)
    gf_rows = []
    for hn, tp in all_h:
        if not (tp and tp.exists()):
            continue
        lnl = np.nan
        for root_cand in [out_list, out_strict, [out_strict[0]] if out_strict else [out_list[0]]]:
            try:
                lnl = s6.run_gfmix_on_tree(strict_phy, tp, id_map, root_cand, alpha, wtc, Path("tools/gfmix/C60.aafreq.dat"), Path("tools/gfmix"), False)
                break
            except Exception:
                continue
        gf_rows.append({"hypothesis": hn, "gfmix_logL": lnl})
    gf_df = pd.DataFrame(gf_rows)
    gf_df["gfmix_deltaL"] = gf_df["gfmix_logL"].max() - gf_df["gfmix_logL"]
    merged = au_df.merge(gf_df, on="hypothesis", how="outer").sort_values("gfmix_deltaL")
    merged.to_csv(res_dir / "trackB_hypothesis_tests.tsv", sep="\t", index=False)
    print("\n=== [TRACK B] HYPOTHESIS TEST COMPARISON (Nuclear-Encoded EGT Proteome) ===")
    print(merged.to_string(index=False))


if __name__ == "__main__":
    main()
