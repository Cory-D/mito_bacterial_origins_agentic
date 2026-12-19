#!/usr/bin/env python3
"""
14_validate_magnetococcia_csis.py
=================================
Validates the two candidate post-Magnetococcia Conserved Signature Indels
(nad11 8-aa deletion and rps4 2-aa insertion) across ALL 56 GTDB v232
c__Magnetococcia species representatives (not just the 5 in the core panel!),
plus our 23 Mitochondria, 87 Crown Alphaproteobacteria, and 15 Outgroups.

Produces:
  - Exact presence/absence frequencies across all 56 Magnetococcia genomes.
  - Visual ASCII alignment slices (10 flanking conserved residues on each side)
    for direct manual inspection to rule out alignment/gap artifacts.
  - results/qc/magnetococcia_56_csi_validation.tsv
  - results/qc/magnetococcia_56_csi_alignment_slices.txt
"""

from __future__ import annotations

import concurrent.futures
import re
import shutil
import subprocess
import zipfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from resource_guard import load_compute_limits, low_prio_env


def run_prodigal_one(args: Tuple[Path, Path, str]) -> Tuple[str, bool]:
    fna, faa, acc = args
    r = subprocess.run(["prodigal", "-i", str(fna), "-a", str(faa), "-q"], capture_output=True, text=True)
    return (acc, r.returncode == 0 and faa.exists())


def hmmsearch_one(args: Tuple[str, Path, Path, Path]) -> Tuple[str, Optional[str]]:
    """Return best hit protein_id in faa for a single marker HMM (E < 1e-10)."""
    acc, faa, hmm_p, tbl = args
    subprocess.run(
        ["hmmsearch", "--cpu", "1", "--noali", "-E", "1e-10", "--tblout", str(tbl), str(hmm_p), str(faa)],
        capture_output=True, text=True,
    )
    if not tbl.exists():
        return (acc, None)
    best_id, best_score = None, -1.0
    for ln in tbl.read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        pid, score = p[0], float(p[5])
        if score > best_score:
            best_score = score
            best_id = pid
    return (acc, best_id)


def fetch_all_56_magnetococcia_proteomes(out_dir: Path, max_cpus: int) -> pd.DataFrame:
    """Download all 56 GTDB v232 c__Magnetococcia species representatives."""
    out_dir.mkdir(parents=True, exist_ok=True)
    prot_dir = out_dir / "proteomes"
    prot_dir.mkdir(parents=True, exist_ok=True)

    cols = ["accession", "checkm2_completeness", "checkm2_contamination", "gc_percentage", "gtdb_representative", "gtdb_taxonomy", "ncbi_organism_name"]
    df = pd.read_csv("data/gtdb/bac120_metadata.tsv.gz", sep="\t", usecols=cols, low_memory=False)
    mag = df[(df["gtdb_representative"] == "t") & (df["gtdb_taxonomy"].str.contains("c__Magnetococcia", na=False))].copy()
    mag["ncbi_acc"] = mag["accession"].str.replace(r"^(RS_|GB_)", "", regex=True)
    mag["family"] = mag["gtdb_taxonomy"].str.extract(r"(f__[^;]+)")
    mag["genus"] = mag["gtdb_taxonomy"].str.extract(r"(g__[^;]+)")
    mag = mag.reset_index(drop=True)
    print(f"[INFO] Found {len(mag)} GTDB v232 c__Magnetococcia species representatives across {mag['family'].nunique()} families.")

    missing = [r["ncbi_acc"] for _, r in mag.iterrows() if not (prot_dir / f"{r['ncbi_acc']}.faa").exists()]
    if missing:
        acc_f = out_dir / "mag56_accs.txt"
        zip_f = out_dir / "mag56.zip"
        acc_f.write_text("\n".join(missing) + "\n")
        print(f"[INFO] Downloading {len(missing)} Magnetococcia genomes via NCBI Datasets CLI ...")
        res = subprocess.run(
            ["datasets", "download", "genome", "accession", "--inputfile", str(acc_f), "--include", "protein,genome", "--filename", str(zip_f), "--no-progressbar"],
            capture_output=True, text=True,
        )
        if res.returncode != 0 or not zip_f.exists():
            raise RuntimeError(f"Datasets download failed: {res.stderr[-400:]}")
        with zipfile.ZipFile(zip_f, "r") as zf:
            zf.extractall(out_dir / "extracted")

    data_root = out_dir / "extracted" / "ncbi_dataset" / "data"
    prod_jobs = []
    for _, r in mag.iterrows():
        acc = r["ncbi_acc"]
        faa_out = prot_dir / f"{acc}.faa"
        if faa_out.exists() and faa_out.stat().st_size > 500:
            continue
        acc_dir = data_root / acc
        if (acc_dir / "protein.faa").exists() and (acc_dir / "protein.faa").stat().st_size > 500:
            shutil.copy2(acc_dir / "protein.faa", faa_out)
        elif acc_dir.exists():
            fnas = sorted(acc_dir.glob("*.fna"))
            if fnas:
                prod_jobs.append((fnas[0], faa_out, acc))

    if prod_jobs:
        print(f"[INFO] Running Prodigal on {len(prod_jobs)} unannotated Magnetococcia MAGs (<= {max_cpus} CPUs) ...")
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(max_cpus, len(prod_jobs))) as ex:
            list(ex.map(run_prodigal_one, prod_jobs))

    mag["proteome_ok"] = mag["ncbi_acc"].map(lambda a: (prot_dir / f"{a}.faa").exists() and (prot_dir / f"{a}.faa").stat().st_size > 500)
    print(f"[INFO] Magnetococcia proteomes ready: {mag['proteome_ok'].sum()}/{len(mag)}")
    return mag


def inspect_marker_csi(
    mk: str,
    mag_df: pd.DataFrame,
    mag_prot_dir: Path,
    work_dir: Path,
    max_cpus: int,
) -> Tuple[List[Dict[str, object]], str]:
    """Extract marker across all 56 Magnetococcia, align with core panel, and audit CSIs visually."""
    hmm_p = Path(f"data/markers/round2_hmms/{mk}.r2.hmm")
    core_clean = Path(f"data/alignments/{mk}.clean.faa")

    tbl_dir = work_dir / f"tbl_{mk}"
    tbl_dir.mkdir(parents=True, exist_ok=True)
    jobs = [
        (r["ncbi_acc"], mag_prot_dir / f"{r['ncbi_acc']}.faa", hmm_p, tbl_dir / f"{r['ncbi_acc']}.tbl")
        for _, r in mag_df[mag_df["proteome_ok"]].iterrows()
    ]
    hits: Dict[str, Optional[str]] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_cpus) as ex:
        for acc, pid in ex.map(hmmsearch_one, jobs):
            hits[acc] = pid

    # Load existing cleaned core sequences (excluding the 5 MAG_ reps so we replace cleanly with all 56 MAG56_!)
    core_recs = [r for r in SeqIO.parse(core_clean, "fasta") if not r.id.startswith("MAG_")]
    med_len = float(np.median([len(r.seq) for r in core_recs]))

    mag_recs = []
    for _, r in mag_df.iterrows():
        acc = r["ncbi_acc"]
        pid = hits.get(acc)
        if not pid:
            continue
        for rec in SeqIO.parse(mag_prot_dir / f"{acc}.faa", "fasta"):
            if rec.id == pid:
                s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", str(rec.seq).upper())
                if 0.45 * med_len <= len(s) <= 2.2 * med_len:
                    fam = str(r["family"]).replace("f__", "")[:12]
                    mag_recs.append(SeqRecord(Seq(s), id=f"MAG56_{fam}_{acc.replace('.', '_')}", description=f"{r['gtdb_taxonomy']}"))
                break

    print(f"\n=== [{mk}] Extracted ortholog from {len(mag_recs)}/56 Magnetococcia + {len(core_recs)} core taxa ===")
    comb_faa = work_dir / f"{mk}_all56mag.faa"
    aln_faa = work_dir / f"{mk}_all56mag.aln.faa"
    SeqIO.write(core_recs + mag_recs, comb_faa, "fasta")
    with open(aln_faa, "w") as out_fh:
        subprocess.run(
            ["nice", "-n", "10", "mafft", "--thread", str(max_cpus), "--localpair", "--maxiterate", "1000", "--quiet", str(comb_faa)],
            stdout=out_fh, stderr=subprocess.DEVNULL, env=low_prio_env(max_cpus),
        )

    recs = list(SeqIO.parse(aln_faa, "fasta"))
    arr = np.array([list(str(r.seq).upper()) for r in recs])
    ids = [r.id for r in recs]
    is_gap = (arr == "-")
    n_col = arr.shape[1]

    idx_mito = [i for i, t in enumerate(ids) if t.startswith("MIT_")]
    idx_alp = [i for i, t in enumerate(ids) if t.startswith("ALP_")]
    idx_mag = [i for i, t in enumerate(ids) if t.startswith("MAG56_")]
    idx_out = [i for i, t in enumerate(ids) if t.startswith("OUT_")]

    gap_f = is_gap.mean(axis=0)
    flank_ok = gap_f < 0.15

    csi_rows = []
    slice_lines = [f"================ {mk} (n_mito={len(idx_mito)}, n_alpha={len(idx_alp)}, n_mag56={len(idx_mag)}, n_out={len(idx_out)}) ================"]

    c = 3
    while c < n_col - 5:
        if not all(flank_ok[c - 3 : c]):
            c += 1
            continue
        if 0.08 <= gap_f[c] <= 0.92:
            end = c
            while end < n_col - 3 and 0.08 <= gap_f[end] <= 0.92:
                end += 1
            wlen = end - c
            if 2 <= wlen <= 20 and all(flank_ok[end : end + 3]):
                win_pres = (~is_gap[:, c:end]).mean(axis=1) >= 0.5
                p_mit = float(win_pres[idx_mito].mean())
                p_alp = float(win_pres[idx_alp].mean())
                p_mag = float(win_pres[idx_mag].mean()) if idx_mag else np.nan
                p_out = float(win_pres[idx_out].mean())

                if max(abs(p_mit - p_out), abs(p_alp - p_out)) >= 0.55:
                    csi_rows.append(
                        {
                            "marker": mk,
                            "col_start": c + 1,
                            "col_end": end,
                            "indel_len_aa": wlen,
                            "n_mito": len(idx_mito),
                            "n_alpha": len(idx_alp),
                            "n_mag56": len(idx_mag),
                            "n_out": len(idx_out),
                            "pres_mito": round(p_mit, 3),
                            "pres_alpha": round(p_alp, 3),
                            "pres_mag56": round(p_mag, 3),
                            "pres_outgroup": round(p_out, 3),
                        }
                    )
                    # Build visual ASCII alignment slice (10 aa left + [INDEL] + 10 aa right)
                    l0 = max(0, c - 10)
                    r0 = min(n_col, end + 10)
                    slice_lines.append(
                        f"\n--- {mk} cols {c+1}-{end} (len={wlen} aa) | Mito={p_mit:.3f} | Alpha={p_alp:.3f} | Mag56={p_mag:.3f} (n={len(idx_mag)}) | Out={p_out:.3f} ---"
                    )
                    slice_lines.append(f"{'TAXON':38s}  {'LEFT_FLANK':>10s} | {'INDEL':^{wlen}s} | {'RIGHT_FLANK'}")
                    # Show representative rows from each group (all Mito, 6 Outgroups, 12 Mag56, 8 Alpha)
                    sample_idx = idx_mito[:8] + idx_alp[:8] + idx_mag[:14] + idx_out[:8]
                    for i in sample_idx:
                        lf = "".join(arr[i, l0:c])
                        mid = "".join(arr[i, c:end])
                        rf = "".join(arr[i, end:r0])
                        slice_lines.append(f"{ids[i][:38]:38s}  {lf:>10s} | {mid:^{wlen}s} | {rf}")
            c = end + 1
        else:
            c += 1

    return csi_rows, "\n".join(slice_lines)


def main() -> None:
    max_cpus, _, _ = load_compute_limits()
    work_dir = Path("data/mag56_csi_validation")
    work_dir.mkdir(parents=True, exist_ok=True)

    mag_df = fetch_all_56_magnetococcia_proteomes(work_dir, max_cpus)
    all_rows = []
    all_slices = []
    for mk in ["nad11", "rps4"]:
        rows, sl = inspect_marker_csi(mk, mag_df, work_dir / "proteomes", work_dir, max_cpus)
        all_rows.extend(rows)
        all_slices.append(sl)

    out_tsv = Path("results/qc/magnetococcia_56_csi_validation.tsv")
    out_txt = Path("results/qc/magnetococcia_56_csi_alignment_slices.txt")
    df_out = pd.DataFrame(all_rows)
    df_out.to_csv(out_tsv, sep="\t", index=False)
    out_txt.write_text("\n\n".join(all_slices) + "\n")

    print("\n=== ALL-56 MAGNETOCOCCIA CSI VALIDATION TABLE ===")
    print(df_out.to_string(index=False))
    print("\n" + "\n\n".join(all_slices))


if __name__ == "__main__":
    main()
