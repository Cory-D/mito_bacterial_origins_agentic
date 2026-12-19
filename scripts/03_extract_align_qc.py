#!/usr/bin/env python3
"""
03_extract_align_qc.py
======================
Extracts vertically inherited core marker proteins across all prokaryotic and
mitochondrial proteomes using a rigorous two-round competitive HMMER strategy,
performs single-gene ML tree QC (mitochondrial coherence, extreme long-branch
outlier pruning, occupancy filtering), trims with both BMGE (BLOSUM30) and
ClipKIT (smart-gap), and assembles full + biophysically partitioned supermatrices.

Key safeguards against deep-time artifacts:
  - Competitive multi-HMM assignment prevents cross-paralog capture
    (e.g. nad2/nad4/nad5 antiporters, rpoB/rpoC).
  - Mitochondria-anchored Round-1 HMMs discriminate true orthologs from
    bacterial paralogs (e.g. aa3-type cox1 vs bo3/cbb3; atpA vs atpD/fliI).
  - Two-round HMM refinement balances sensitivity across GC-rich and AT-rich
    bacteria so high-GC clades are not under-sampled.
  - Automated MAD-based terminal branch-length outlier pruning removes
    contaminant / mis-annotated / paralogous sequences per marker.
  - Strictly enforces CPU limit (<= max_cpus in config/config.yaml).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import dendropy
import numpy as np
import pandas as pd
import yaml
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# Explicit canonical aliases (lowercase) for extracting clean mitochondrial seeds
MITO_GENE_PATTERNS: Dict[str, List[str]] = {
    "nad1":  ["nad1", "nd1"],
    "nad2":  ["nad2", "nd2"],
    "nad3":  ["nad3", "nd3"],
    "nad4":  ["nad4", "nd4"],
    "nad4L": ["nad4l", "nd4l"],
    "nad5":  ["nad5", "nd5"],
    "nad6":  ["nad6", "nd6"],
    "nad7":  ["nad7", "nd7"],
    "nad9":  ["nad9", "nd9"],
    "nad10": ["nad10", "nd10"],
    "nad11": ["nad11", "nd11"],
    "sdhB":  ["sdh2", "sdhb"],
    "cob":   ["cob", "cyb", "cytb"],
    "cox1":  ["cox1", "coi", "co1"],
    "cox2":  ["cox2", "coii", "co2"],
    "cox3":  ["cox3", "coiii", "co3"],
    "atp1":  ["atp1", "atpa"],
    "atp6":  ["atp6"],
    "atp9":  ["atp9", "atpc"],
    "rpl2":  ["rpl2"],
    "rpl5":  ["rpl5"],
    "rpl6":  ["rpl6"],
    "rpl14": ["rpl14"],
    "rpl16": ["rpl16"],
    "rps2":  ["rps2"],
    "rps3":  ["rps3"],
    "rps4":  ["rps4"],
    "rps7":  ["rps7"],
    "rps8":  ["rps8"],
    "rps10": ["rps10"],
    "rps11": ["rps11"],
    "rps12": ["rps12"],
    "rps13": ["rps13"],
    "rps14": ["rps14"],
    "rps19": ["rps19"],
    "tufA":  ["tufa", "tuf"],
    "rpoB":  ["rpob"],
    "rpoC":  ["rpoc"],
    "secY":  ["secy"],
}


def run_cmd(cmd: List[str], stdout_path: Optional[Path] = None) -> subprocess.CompletedProcess:
    """Execute a shell command safely without shell injection."""
    if stdout_path is not None:
        with open(stdout_path, "w") as out_fh:
            return subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, text=True)
    return subprocess.run(cmd, capture_output=True, text=True)


def extract_mito_seeds(
    mito_prot_dir: Path,
    marker_names: List[str],
    seed_dir: Path,
) -> Dict[str, Path]:
    """Extract clean mitochondrial seed sequences per marker from RefSeq GenBank CDS."""
    seed_dir.mkdir(parents=True, exist_ok=True)
    gene_records: Dict[str, List[SeqRecord]] = defaultdict(list)

    for faa in sorted(mito_prot_dir.glob("*.faa")):
        tid = faa.stem
        seen_for_taxon: Set[str] = set()
        for rec in SeqIO.parse(faa, "fasta"):
            m = re.search(r"gene=([^\s]+)", rec.description)
            if not m:
                continue
            g_raw = m.group(1).lower().strip()
            # Match canonical marker name
            matched_marker = None
            for mk in marker_names:
                pats = MITO_GENE_PATTERNS.get(mk, [mk.lower()])
                if g_raw in pats:
                    matched_marker = mk
                    break
            if matched_marker is None or matched_marker in seen_for_taxon:
                continue
            seq_str = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", str(rec.seq).upper())
            if len(seq_str) < 40:
                continue
            seen_for_taxon.add(matched_marker)
            gene_records[matched_marker].append(
                SeqRecord(Seq(seq_str), id=tid, description=rec.description)
            )

    out_paths: Dict[str, Path] = {}
    for mk in marker_names:
        recs = gene_records.get(mk, [])
        if len(recs) >= 4:
            p = seed_dir / f"{mk}_mito_seeds.faa"
            SeqIO.write(recs, p, "fasta")
            out_paths[mk] = p
        else:
            print(f"  [SKIP] Marker {mk}: only {len(recs)} annotated mitochondrial seeds (<4)")
    return out_paths


def build_hmm_from_fasta(args: Tuple[str, Path, Path, Path]) -> Tuple[str, Optional[Path]]:
    """Align seed FASTA with MAFFT L-INS-i and build an HMM profile."""
    mk, seed_faa, aln_out, hmm_out = args
    r1 = run_cmd(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(seed_faa)], stdout_path=aln_out)
    if r1.returncode != 0 or not aln_out.exists() or aln_out.stat().st_size == 0:
        return (mk, None)
    r2 = run_cmd(["hmmbuild", "-n", mk, str(hmm_out), str(aln_out)])
    if r2.returncode != 0 or not hmm_out.exists():
        return (mk, None)
    return (mk, hmm_out)


def parse_hmmscan_tblout(tbl_path: Path, evalue_cutoff: float) -> Dict[str, Tuple[str, float, float]]:
    """
    Parse hmmsearch --tblout across a concatenated HMM library.
    Wait: hmmsearch searches HMMs (queries) against a proteome (target).
    Returns best marker per protein_id: {prot_id: (marker_name, bitscore, evalue)}
    AND best protein per marker.
    """
    # Actually we collect all hits passing evalue_cutoff
    hits: List[Tuple[str, str, float, float]] = []  # (prot_id, marker, bitscore, evalue)
    if not tbl_path.exists():
        return {}
    with open(tbl_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            prot_id = parts[0]
            marker = parts[2]
            evalue = float(parts[4])
            bitscore = float(parts[5])
            if evalue <= evalue_cutoff:
                hits.append((prot_id, marker, bitscore, evalue))

    # Competitive assignment: each protein belongs ONLY to its highest-bitscore marker
    best_marker_for_prot: Dict[str, Tuple[str, float, float]] = {}
    for prot_id, marker, bitscore, evalue in hits:
        prev = best_marker_for_prot.get(prot_id)
        if prev is None or bitscore > prev[1]:
            best_marker_for_prot[prot_id] = (marker, bitscore, evalue)

    # For each marker, keep the single highest-bitscore competitively-assigned protein
    best_prot_for_marker: Dict[str, Tuple[str, float, float]] = {}
    for prot_id, (marker, bitscore, evalue) in best_marker_for_prot.items():
        prev = best_prot_for_marker.get(marker)
        if prev is None or bitscore > prev[1]:
            best_prot_for_marker[marker] = (prot_id, bitscore, evalue)

    return best_prot_for_marker


def search_proteome_task(args: Tuple[str, Path, Path, Path, float]) -> Tuple[str, Dict[str, Tuple[str, float, float]]]:
    """Run competitive hmmsearch of concatenated HMM library against one proteome."""
    tid, faa_path, hmm_lib, tbl_out, evalue_cutoff = args
    cmd = [
        "hmmsearch",
        "--cpu", "1",
        "--noali",
        "-E", str(evalue_cutoff),
        "--tblout", str(tbl_out),
        str(hmm_lib),
        str(faa_path),
    ]
    res = run_cmd(cmd)
    if res.returncode != 0:
        return (tid, {})
    return (tid, parse_hmmscan_tblout(tbl_out, evalue_cutoff))


def load_selected_sequences(
    taxon_files: Dict[str, Path],
    all_hits: Dict[str, Dict[str, Tuple[str, float, float]]],
    marker_names: List[str],
    median_lengths: Dict[str, float],
) -> Dict[str, List[SeqRecord]]:
    """Fetch winning protein sequences per marker with length sanity filtering."""
    needed: Dict[str, Dict[str, str]] = defaultdict(dict)  # tid -> {prot_id: marker}
    for tid, mk_map in all_hits.items():
        for mk, (prot_id, score, ev) in mk_map.items():
            needed[tid][prot_id] = mk

    marker_seqs: Dict[str, List[SeqRecord]] = defaultdict(list)
    for tid, prot_map in needed.items():
        faa = taxon_files[tid]
        for rec in SeqIO.parse(faa, "fasta"):
            if rec.id in prot_map:
                mk = prot_map[rec.id]
                seq_str = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", str(rec.seq).upper())
                med_len = median_lengths.get(mk, 150.0)
                if len(seq_str) < max(40, 0.45 * med_len) or len(seq_str) > max(2500, 2.5 * med_len):
                    continue
                marker_seqs[mk].append(
                    SeqRecord(Seq(seq_str), id=tid, description=f"{mk}|orig={rec.id}")
                )
    return marker_seqs


def align_trim_single_gene_qc(
    args: Tuple[str, Path, Path, Path, float]
) -> Dict[str, object]:
    """
    For one marker:
      1. Align with MAFFT L-INS-i.
      2. Trim lightly with ClipKIT for fast QC ML tree.
      3. Infer single-gene tree with IQ-TREE (LG+G4, 2 threads).
      4. Detect extreme terminal branch-length outliers (MAD z-score > cutoff)
         and check mitochondrial clade coherence.
      5. Remove flagged outliers, re-align cleanly, and trim with BOTH
         BMGE (BLOSUM30) and ClipKIT (smart-gap).
    """
    mk, raw_faa, aln_dir, trim_dir, z_cutoff = args
    recs = list(SeqIO.parse(raw_faa, "fasta"))
    n_raw = len(recs)
    n_mito_raw = sum(1 for r in recs if r.id.startswith("MIT_"))

    aln_raw = aln_dir / f"{mk}.raw.aln.faa"
    r_aln = run_cmd(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(raw_faa)], stdout_path=aln_raw)
    if r_aln.returncode != 0 or not aln_raw.exists():
        return {"marker": mk, "status": "align_failed", "n_raw": n_raw}

    # Quick trim for single-gene QC tree
    qc_dir = aln_dir / "qc_trees"
    qc_dir.mkdir(parents=True, exist_ok=True)
    qc_trim = qc_dir / f"{mk}.qc.faa"
    run_cmd(["clipkit", str(aln_raw), "-m", "smart-gap", "-o", str(qc_trim)])
    if not qc_trim.exists():
        qc_trim = aln_raw

    # Fast single-gene ML tree (strictly 2 threads so 7 parallel jobs <= 14 CPUs)
    tree_prefix = qc_dir / f"{mk}.qc"
    run_cmd([
        "iqtree3", "-s", str(qc_trim), "-m", "LG+G4",
        "-T", "2", "--fast", "--seed", "42",
        "-pre", str(tree_prefix), "-redo",
    ])
    treefile = Path(f"{tree_prefix}.treefile")

    outliers: Set[str] = set()
    mito_monophyletic = False
    mito_split_outliers: Set[str] = set()
    median_bl = np.nan

    if treefile.exists():
        tree = dendropy.Tree.get(path=str(treefile), schema="newick", preserve_underscores=True)
        # Compute terminal branch lengths separately for prokaryotes vs mitochondria
        # (Mitochondria naturally have longer stem/branches than bacteria, so compare within group!)
        prok_bls = []
        mito_bls = []
        leaf_bl = {}
        for leaf in tree.leaf_node_iter():
            lbl = leaf.taxon.label
            bl = leaf.edge_length or 0.0
            leaf_bl[lbl] = bl
            if lbl.startswith("MIT_"):
                mito_bls.append(bl)
            else:
                prok_bls.append(bl)

        def mad_outliers(vals_dict: Dict[str, float], threshold: float, hard_cap: float) -> Set[str]:
            if len(vals_dict) < 5:
                return set()
            arr = np.array(list(vals_dict.values()))
            med = float(np.median(arr))
            mad = float(np.median(np.abs(arr - med)))
            sigma = max(1.4826 * mad, 0.05)
            bad = set()
            for k, v in vals_dict.items():
                z = (v - med) / sigma
                if z > threshold and v > hard_cap:
                    bad.add(k)
            return bad

        prok_dict = {k: v for k, v in leaf_bl.items() if not k.startswith("MIT_")}
        mito_dict = {k: v for k, v in leaf_bl.items() if k.startswith("MIT_")}
        median_bl = float(np.median(list(prok_dict.values()))) if prok_dict else np.nan

        outliers |= mad_outliers(prok_dict, z_cutoff, hard_cap=1.5)
        outliers |= mad_outliers(mito_dict, z_cutoff + 1.0, hard_cap=2.5)

        # Check mitochondrial bipartition coherence (detect misplaced/contaminant mito or bacterial paralog)
        # Re-root at an outgroup taxon if available
        out_leaves = [lf for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("OUT_")]
        if out_leaves:
            try:
                tree.reroot_at_edge(out_leaves[0].edge, update_bipartitions=True)
            except Exception:
                pass

        mito_taxa = {lf.taxon.label for lf in tree.leaf_node_iter() if lf.taxon.label.startswith("MIT_")}
        if len(mito_taxa) >= 3:
            # Find the node containing >= 75% of mito taxa with highest purity
            best_purity = 0.0
            best_mito_set: Set[str] = set()
            best_prok_intruder: Set[str] = set()
            for node in tree.postorder_node_iter():
                leaves = {lf.taxon.label for lf in node.leaf_iter()}
                m_in = leaves & mito_taxa
                p_in = leaves - mito_taxa
                if len(m_in) >= max(3, int(0.7 * len(mito_taxa))):
                    purity = len(m_in) / len(leaves)
                    if purity > best_purity:
                        best_purity = purity
                        best_mito_set = m_in
                        best_prok_intruder = p_in
            if best_purity == 1.0 and len(best_mito_set) == len(mito_taxa):
                mito_monophyletic = True
            elif best_purity >= 0.85:
                # Prune rare displaced mitochondrial sequences or bacterial contaminants inside the mito clade
                mito_split_outliers = mito_taxa - best_mito_set
                if len(best_prok_intruder) <= 2:
                    outliers |= best_prok_intruder
                outliers |= mito_split_outliers

    # Write cleaned unaligned FASTA and re-align if any outliers were removed
    clean_recs = [r for r in recs if r.id not in outliers]
    clean_faa = aln_dir / f"{mk}.clean.faa"
    SeqIO.write(clean_recs, clean_faa, "fasta")

    aln_clean = aln_dir / f"{mk}.clean.aln.faa"
    if outliers:
        run_cmd(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(clean_faa)], stdout_path=aln_clean)
    else:
        aln_clean.write_text(aln_raw.read_text())

    # Trim with BMGE (BLOSUM30, entropy <= 0.55, gap <= 0.40) AND ClipKIT (smart-gap)
    bmge_out = trim_dir / "bmge" / f"{mk}.bmge.faa"
    clip_out = trim_dir / "clipkit" / f"{mk}.clipkit.faa"
    bmge_out.parent.mkdir(parents=True, exist_ok=True)
    clip_out.parent.mkdir(parents=True, exist_ok=True)

    run_cmd([
        "bmge", "-i", str(aln_clean), "-t", "AA",
        "-m", "BLOSUM30", "-h", "0.55", "-g", "0.4",
        "-of", str(bmge_out),
    ])
    run_cmd(["clipkit", str(aln_clean), "-m", "smart-gap", "-o", str(clip_out)])

    bmge_len = len(next(SeqIO.parse(bmge_out, "fasta")).seq) if bmge_out.exists() and bmge_out.stat().st_size > 0 else 0
    clip_len = len(next(SeqIO.parse(clip_out, "fasta")).seq) if clip_out.exists() and clip_out.stat().st_size > 0 else 0
    raw_aln_len = len(next(SeqIO.parse(aln_clean, "fasta")).seq) if aln_clean.exists() and aln_clean.stat().st_size > 0 else 0

    return {
        "marker": mk,
        "status": "ok",
        "n_raw": n_raw,
        "n_mito_raw": n_mito_raw,
        "n_clean": len(clean_recs),
        "n_mito_clean": sum(1 for r in clean_recs if r.id.startswith("MIT_")),
        "n_outliers_pruned": len(outliers),
        "outliers_pruned": ",".join(sorted(outliers)),
        "mito_monophyletic_qc": mito_monophyletic,
        "median_prok_bl": round(median_bl, 4) if not math.isnan(median_bl) else None,
        "raw_aln_len": raw_aln_len,
        "bmge_len": bmge_len,
        "clipkit_len": clip_len,
    }


def write_supermatrix(
    gene_files: Dict[str, Path],
    kept_taxa: List[str],
    out_faa: Path,
    out_part: Path,
    out_phy: Optional[Path] = None,
) -> Tuple[int, int, float]:
    """Concatenate trimmed gene alignments into FASTA, IQ-TREE partition, and optional PHYLIP."""
    gene_order = sorted(gene_files.keys())
    per_taxon_chunks: Dict[str, List[str]] = {t: [] for t in kept_taxa}
    part_lines = []
    pos = 1

    for mk in gene_order:
        recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(gene_files[mk], "fasta")}
        if not recs:
            continue
        aln_len = len(next(iter(recs.values())))
        gap_str = "-" * aln_len
        for t in kept_taxa:
            per_taxon_chunks[t].append(recs.get(t, gap_str))
        part_lines.append(f"LG+G4, {mk} = {pos}-{pos + aln_len - 1}")
        pos += aln_len

    total_len = pos - 1
    out_recs = []
    non_gap_chars = 0
    total_cells = len(kept_taxa) * total_len

    for t in kept_taxa:
        seq_str = "".join(per_taxon_chunks[t])
        non_gap_chars += sum(1 for c in seq_str if c not in "-?X")
        out_recs.append(SeqRecord(Seq(seq_str), id=t, description=""))

    SeqIO.write(out_recs, out_faa, "fasta")
    out_part.write_text("\n".join(part_lines) + "\n")

    if out_phy is not None:
        # Strict sequential PHYLIP format with 10-char padded short IDs + mapping file for GFmix!
        # Wait: standard relaxed PHYLIP works with IQ-TREE; for GFmix we generate a dedicated PHYLIP separately.
        with open(out_phy, "w") as fh:
            fh.write(f" {len(out_recs)} {total_len}\n")
            for r in out_recs:
                fh.write(f"{r.id}  {str(r.seq)}\n")

    completeness = (non_gap_chars / total_cells) if total_cells > 0 else 0.0
    return (len(out_recs), total_len, completeness)


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract, align, QC, and concatenate core mitochondrial-alphaproteobacterial markers.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    max_cpus = min(int(cfg["compute"]["max_cpus"]), 14)
    marker_meta = {m["name"]: m for m in cfg["markers"]["core_genes"]}
    marker_names = list(marker_meta.keys())
    evalue_cutoff = float(cfg["qc"]["hmm_evalue_cutoff"])
    z_cutoff = float(cfg["qc"]["outlier_branch_zscore"])
    min_trim_len = int(cfg["qc"]["min_trimmed_length"])
    min_occ_gene = float(cfg["qc"]["min_taxon_occupancy_per_gene"])
    min_mito_gene = int(cfg["qc"]["min_eukaryote_count_per_gene"])
    min_occ_taxon = float(cfg["qc"]["min_gene_occupancy_per_taxon"])

    prok_dir = Path("data/genomes/proteomes")
    mito_dir = Path("data/mitochondria/proteomes")
    marker_dir = Path("data/markers")
    aln_dir = Path("data/alignments")
    trim_dir = Path("data/trimmed")
    marker_dir.mkdir(parents=True, exist_ok=True)
    aln_dir.mkdir(parents=True, exist_ok=True)
    trim_dir.mkdir(parents=True, exist_ok=True)

    taxon_files: Dict[str, Path] = {}
    for p in sorted(prok_dir.glob("*.faa")):
        if p.stat().st_size > 1000:
            taxon_files[p.stem] = p
    for p in sorted(mito_dir.glob("*.faa")):
        if p.stat().st_size > 200:
            taxon_files[p.stem] = p
    print(f"[INFO] Loaded {len(taxon_files)} proteomes ({sum(1 for t in taxon_files if t.startswith('MIT_'))} mito, {sum(1 for t in taxon_files if not t.startswith('MIT_'))} prok)")

    # --- ROUND 1: Build mitochondria-anchored seed HMMs ---
    print("[STEP 1/5] Extracting RefSeq mitochondrial seed sequences and building Round-1 HMMs ...")
    r1_seed_dir = marker_dir / "round1_seeds"
    r1_hmm_dir = marker_dir / "round1_hmms"
    r1_hmm_dir.mkdir(parents=True, exist_ok=True)
    seed_paths = extract_mito_seeds(mito_dir, marker_names, r1_seed_dir)
    valid_markers = sorted(seed_paths.keys())
    print(f"  -> {len(valid_markers)} markers have >=4 mitochondrial seeds")

    # Median seed lengths per marker
    median_lengths = {
        mk: float(np.median([len(r.seq) for r in SeqIO.parse(p, "fasta")]))
        for mk, p in seed_paths.items()
    }

    r1_jobs = [
        (mk, seed_paths[mk], r1_hmm_dir / f"{mk}.r1.aln.faa", r1_hmm_dir / f"{mk}.r1.hmm")
        for mk in valid_markers
    ]
    r1_hmms = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_cpus, len(r1_jobs))) as ex:
        for mk, hmm_p in ex.map(build_hmm_from_fasta, r1_jobs):
            if hmm_p is not None:
                r1_hmms.append(hmm_p)

    r1_lib = r1_hmm_dir / "all_r1.hmm"
    with open(r1_lib, "w") as out_fh:
        for p in sorted(r1_hmms):
            out_fh.write(p.read_text())

    # Search all proteomes competitively with Round-1 library
    print(f"[STEP 2/5] Running Round-1 competitive HMMER search across {len(taxon_files)} proteomes ({max_cpus} CPUs) ...")
    r1_tbl_dir = marker_dir / "round1_tblout"
    r1_tbl_dir.mkdir(parents=True, exist_ok=True)
    s1_jobs = [
        (tid, faa, r1_lib, r1_tbl_dir / f"{tid}.tbl", evalue_cutoff)
        for tid, faa in sorted(taxon_files.items())
    ]
    r1_hits: Dict[str, Dict[str, Tuple[str, float, float]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for tid, hmap in ex.map(search_proteome_task, s1_jobs):
            r1_hits[tid] = hmap

    r1_seqs = load_selected_sequences(taxon_files, r1_hits, valid_markers, median_lengths)

    # --- ROUND 2: Build balanced bacterial + mitochondrial HMMs ---
    # Select up to 15 mitochondria + 25 diverse high-scoring bacteria per marker to eliminate AT-bias in HMM
    print("[STEP 3/5] Building balanced Round-2 pan-proteobacterial + mitochondrial HMMs ...")
    r2_seed_dir = marker_dir / "round2_seeds"
    r2_hmm_dir = marker_dir / "round2_hmms"
    r2_seed_dir.mkdir(parents=True, exist_ok=True)
    r2_hmm_dir.mkdir(parents=True, exist_ok=True)

    r2_jobs = []
    for mk in valid_markers:
        recs = r1_seqs.get(mk, [])
        if len(recs) < 20:
            continue
        mito_r = [r for r in recs if r.id.startswith("MIT_")][:15]
        out_r = [r for r in recs if r.id.startswith("OUT_")][:8]
        mag_r = [r for r in recs if r.id.startswith("MAG_")][:4]
        alp_r = [r for r in recs if r.id.startswith("ALP_")][:20]
        balanced = mito_r + out_r + mag_r + alp_r
        s_out = r2_seed_dir / f"{mk}.r2_seed.faa"
        SeqIO.write(balanced, s_out, "fasta")
        r2_jobs.append((mk, s_out, r2_hmm_dir / f"{mk}.r2.aln.faa", r2_hmm_dir / f"{mk}.r2.hmm"))

    r2_hmms = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_cpus, len(r2_jobs))) as ex:
        for mk, hmm_p in ex.map(build_hmm_from_fasta, r2_jobs):
            if hmm_p is not None:
                r2_hmms.append(hmm_p)

    r2_lib = r2_hmm_dir / "all_r2.hmm"
    with open(r2_lib, "w") as out_fh:
        for p in sorted(r2_hmms):
            out_fh.write(p.read_text())

    print(f"[STEP 4/5] Running Round-2 competitive HMMER search across {len(taxon_files)} proteomes ({max_cpus} CPUs) ...")
    r2_tbl_dir = marker_dir / "round2_tblout"
    r2_tbl_dir.mkdir(parents=True, exist_ok=True)
    s2_jobs = [
        (tid, faa, r2_lib, r2_tbl_dir / f"{tid}.tbl", evalue_cutoff)
        for tid, faa in sorted(taxon_files.items())
    ]
    r2_hits: Dict[str, Dict[str, Tuple[str, float, float]]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for tid, hmap in ex.map(search_proteome_task, s2_jobs):
            r2_hits[tid] = hmap

    r2_seqs = load_selected_sequences(taxon_files, r2_hits, valid_markers, median_lengths)

    # Save raw per-marker unaligned FASTAs and run parallel alignment + single-gene tree QC
    raw_marker_dir = marker_dir / "raw_orthologs"
    raw_marker_dir.mkdir(parents=True, exist_ok=True)
    qc_jobs = []
    for mk in sorted(r2_seqs.keys()):
        recs = r2_seqs[mk]
        if len(recs) < 20:
            continue
        p = raw_marker_dir / f"{mk}.faa"
        SeqIO.write(recs, p, "fasta")
        qc_jobs.append((mk, p, aln_dir, trim_dir, z_cutoff))

    # Each QC job uses 2 CPUs for IQ-TREE -> max_workers = max_cpus // 2 (= 7, so 7*2 = 14 CPUs)
    n_workers = max(1, max_cpus // 2)
    print(f"[STEP 5/5] Aligning, single-gene tree QC, and BMGE/ClipKIT trimming for {len(qc_jobs)} markers ({n_workers} x 2 = {n_workers*2} CPUs) ...")
    qc_results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(align_trim_single_gene_qc, qc_jobs):
            qc_results.append(res)
            print(
                f"  [{res['marker']:6s}] raw={res.get('n_raw',0):3d} clean={res.get('n_clean',0):3d} "
                f"(mito={res.get('n_mito_clean',0):2d}, pruned={res.get('n_outliers_pruned',0):2d}) "
                f"bmge={res.get('bmge_len',0):4d}aa clip={res.get('clipkit_len',0):4d}aa "
                f"mito_mono={res.get('mito_monophyletic_qc')}"
            )

    qc_df = pd.DataFrame(qc_results)
    qc_df["category"] = qc_df["marker"].map(lambda m: marker_meta.get(m, {}).get("category", "other"))
    qc_df["complex"] = qc_df["marker"].map(lambda m: marker_meta.get(m, {}).get("complex", "other"))
    qc_df["occupancy"] = qc_df["n_clean"] / len(taxon_files)

    # Decide which markers pass QC for the core supermatrix
    qc_df["passed_qc"] = (
        (qc_df["status"] == "ok")
        & (qc_df["occupancy"] >= min_occ_gene)
        & (qc_df["n_mito_clean"] >= min_mito_gene)
        & (qc_df["bmge_len"] >= min_trim_len)
    )
    Path("results/qc").mkdir(parents=True, exist_ok=True)
    qc_df = qc_df.sort_values(["passed_qc", "category", "marker"], ascending=[False, True, True])
    qc_df.to_csv("results/qc/marker_qc_summary.tsv", sep="\t", index=False)

    kept_markers = qc_df[qc_df["passed_qc"]]["marker"].tolist()
    print(f"\n[QC] Retained {len(kept_markers)}/{len(qc_df)} markers for supermatrix assembly.")

    # Compute per-taxon occupancy across kept markers
    taxon_gene_presence: Dict[str, Set[str]] = defaultdict(set)
    bmge_files: Dict[str, Path] = {}
    clip_files: Dict[str, Path] = {}
    for mk in kept_markers:
        bf = trim_dir / "bmge" / f"{mk}.bmge.faa"
        cf = trim_dir / "clipkit" / f"{mk}.clipkit.faa"
        bmge_files[mk] = bf
        clip_files[mk] = cf
        for r in SeqIO.parse(bf, "fasta"):
            taxon_gene_presence[r.id].add(mk)

    taxon_occ_rows = []
    kept_taxa = []
    for tid in sorted(taxon_files.keys()):
        n_g = len(taxon_gene_presence[tid])
        occ = n_g / len(kept_markers) if kept_markers else 0.0
        # Allow slightly lower occupancy for slow-evolving non-jakobid eukaryotes (naturally fewer mtDNA genes)
        min_req = 0.28 if tid.startswith("MIT_") else min_occ_taxon
        keep = occ >= min_req
        if keep:
            kept_taxa.append(tid)
        taxon_occ_rows.append({"taxon_id": tid, "n_genes": n_g, "n_total_genes": len(kept_markers), "occupancy": round(occ, 4), "kept": keep})

    occ_df = pd.DataFrame(taxon_occ_rows)
    occ_df.to_csv("results/qc/taxon_occupancy.tsv", sep="\t", index=False)
    print(f"[QC] Retained {len(kept_taxa)}/{len(taxon_files)} taxa ({sum(1 for t in kept_taxa if t.startswith('MIT_'))} mitochondria, {sum(1 for t in kept_taxa if not t.startswith('MIT_'))} prokaryotes).")

    # Assemble supermatrices: Full BMGE, Full ClipKIT, and Biophysical Partitions
    supermatrices = [
        ("supermatrix_bmge", bmge_files, True),
        ("supermatrix_clipkit", clip_files, False),
        (
            "supermatrix_soluble",
            {m: bmge_files[m] for m in kept_markers if marker_meta[m]["category"] in ("ribosomal", "respiratory_soluble", "transcription")},
            False,
        ),
        (
            "supermatrix_transmembrane",
            {m: bmge_files[m] for m in kept_markers if marker_meta[m]["category"] in ("respiratory_transmembrane", "secretion")},
            False,
        ),
        (
            "supermatrix_ribosomal",
            {m: bmge_files[m] for m in kept_markers if marker_meta[m]["category"] == "ribosomal"},
            False,
        ),
        (
            "supermatrix_respiratory",
            {m: bmge_files[m] for m in kept_markers if marker_meta[m]["category"].startswith("respiratory")},
            False,
        ),
    ]

    summary_rows = []
    for name, gfiles, write_phy in supermatrices:
        if not gfiles:
            continue
        # For subset supermatrices, only include taxa that have at least 1 gene present in that subset
        sub_taxa = []
        for t in kept_taxa:
            if any(t in taxon_gene_presence and m in taxon_gene_presence[t] for m in gfiles):
                sub_taxa.append(t)
        out_faa = trim_dir / f"{name}.faa"
        out_part = trim_dir / f"{name}.partitions.txt"
        out_phy = (trim_dir / f"{name}.phy") if write_phy else None
        ntax, nsites, comp = write_supermatrix(gfiles, sub_taxa, out_faa, out_part, out_phy)
        print(f"  [MATRIX] {name:26s}: {len(gfiles):2d} genes | {ntax:3d} taxa | {nsites:5d} aa | {comp*100:5.1f}% non-gap")
        summary_rows.append(
            {"matrix": name, "n_genes": len(gfiles), "n_taxa": ntax, "n_sites": nsites, "completeness_pct": round(comp * 100, 2)}
        )

    Path("results/qc").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summary_rows).to_csv("results/qc/supermatrix_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
