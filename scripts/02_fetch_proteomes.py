#!/usr/bin/env python3
"""
02_fetch_proteomes.py
=====================
Downloads prokaryotic proteomes (via NCBI Datasets CLI, with automatic Prodigal
ORF prediction for unannotated GenBank MAGs) and eukaryotic mitochondrial
GenBank records + translated CDS proteomes (via NCBI Entrez E-utilities).

Preserves full mitochondrial GenBank files so downstream scripts can inspect
both protein sequences AND conserved operon synteny (e.g., jakobid ribosomal
operons).

Respects the CPU limit specified in config/config.yaml (<= 14 CPUs).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import shutil
import subprocess
import time
import zipfile
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd
import requests
import yaml
from Bio import SeqIO


def run_prodigal_task(args: Tuple[Path, Path, str]) -> Tuple[str, bool, int]:
    """Run Prodigal gene prediction on an unannotated bacterial genome FASTA."""
    fna_path, faa_out, taxon_id = args
    cmd = ["prodigal", "-i", str(fna_path), "-a", str(faa_out), "-q"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not faa_out.exists():
        return (taxon_id, False, 0)
    n_seq = sum(1 for _ in SeqIO.parse(faa_out, "fasta"))
    return (taxon_id, True, n_seq)


def fetch_prokaryotic_proteomes(
    prok_df: pd.DataFrame,
    out_dir: Path,
    max_cpus: int,
) -> pd.DataFrame:
    """Download bacterial proteomes via NCBI Datasets CLI; run Prodigal if needed."""
    raw_dir = out_dir / "downloads"
    prot_dir = out_dir / "proteomes"
    raw_dir.mkdir(parents=True, exist_ok=True)
    prot_dir.mkdir(parents=True, exist_ok=True)

    # Identify accessions not yet extracted
    missing_rows = []
    for _, row in prok_df.iterrows():
        faa_path = prot_dir / f"{row['taxon_id']}.faa"
        if not (faa_path.exists() and faa_path.stat().st_size > 1000):
            missing_rows.append(row)

    if missing_rows:
        acc_list_file = raw_dir / "accessions.txt"
        acc_list = [r["ncbi_accession"] for r in missing_rows]
        acc_list_file.write_text("\n".join(acc_list) + "\n")

        zip_path = raw_dir / "prok_genomes.zip"
        print(f"[INFO] Downloading {len(acc_list)} prokaryotic genomes via NCBI Datasets CLI ...")
        # Download protein + genome (genome needed for Prodigal fallback on unannotated MAGs)
        cmd = [
            "datasets",
            "download",
            "genome",
            "accession",
            "--inputfile",
            str(acc_list_file),
            "--include",
            "protein,genome",
            "--filename",
            str(zip_path),
            "--no-progressbar",
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[WARN] Bulk datasets download returned {res.returncode}: {res.stderr[:500]}")
            # Retry in smaller batches if needed
            batch_size = 25
            for i in range(0, len(acc_list), batch_size):
                batch = acc_list[i : i + batch_size]
                bf = raw_dir / f"batch_{i}.txt"
                bz = raw_dir / f"batch_{i}.zip"
                bf.write_text("\n".join(batch) + "\n")
                r2 = subprocess.run(
                    [
                        "datasets", "download", "genome", "accession",
                        "--inputfile", str(bf),
                        "--include", "protein,genome",
                        "--filename", str(bz),
                        "--no-progressbar",
                    ],
                    capture_output=True,
                    text=True,
                )
                if r2.returncode == 0 and bz.exists():
                    with zipfile.ZipFile(bz, "r") as zf:
                        zf.extractall(raw_dir / "extracted")
        else:
            print("[INFO] Extracting downloaded archive ...")
            with zipfile.ZipFile(zip_path, "r") as zf:
                zf.extractall(raw_dir / "extracted")

    # Map extracted files to taxon_ids
    data_root = raw_dir / "extracted" / "ncbi_dataset" / "data"
    prodigal_jobs: List[Tuple[Path, Path, str]] = []
    status_rows = []

    for _, row in prok_df.iterrows():
        tid = row["taxon_id"]
        acc = row["ncbi_accession"]
        faa_out = prot_dir / f"{tid}.faa"
        source = "cached"

        if not (faa_out.exists() and faa_out.stat().st_size > 1000):
            acc_dir = data_root / acc
            prot_src = acc_dir / "protein.faa" if acc_dir.exists() else None
            if prot_src and prot_src.exists() and prot_src.stat().st_size > 1000:
                shutil.copy2(prot_src, faa_out)
                source = "ncbi_protein"
            elif acc_dir.exists():
                fnas = sorted(acc_dir.glob("*.fna"))
                if fnas:
                    prodigal_jobs.append((fnas[0], faa_out, tid))
                    source = "prodigal_pending"
                else:
                    source = "missing"
            else:
                source = "missing"
        status_rows.append({"taxon_id": tid, "ncbi_accession": acc, "source": source})

    if prodigal_jobs:
        workers = min(max_cpus, len(prodigal_jobs))
        print(f"[INFO] Running Prodigal ORF prediction on {len(prodigal_jobs)} unannotated MAGs using {workers} CPUs ...")
        prod_results: Dict[str, Tuple[bool, int]] = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            for tid, ok, nseq in ex.map(run_prodigal_task, prodigal_jobs):
                prod_results[tid] = (ok, nseq)
        for srow in status_rows:
            if srow["source"] == "prodigal_pending":
                ok, _ = prod_results.get(srow["taxon_id"], (False, 0))
                srow["source"] = "prodigal" if ok else "prodigal_failed"

    # Count sequences per proteome
    for srow in status_rows:
        faa = prot_dir / f"{srow['taxon_id']}.faa"
        if faa.exists():
            srow["n_proteins"] = sum(1 for _ in SeqIO.parse(faa, "fasta"))
        else:
            srow["n_proteins"] = 0

    return pd.DataFrame(status_rows)


def fetch_mitochondrial_proteomes(
    mito_df: pd.DataFrame,
    out_dir: Path,
) -> pd.DataFrame:
    """Download complete mitochondrial GenBank records and extract CDS translations."""
    gbk_dir = out_dir / "genbank"
    prot_dir = out_dir / "proteomes"
    gbk_dir.mkdir(parents=True, exist_ok=True)
    prot_dir.mkdir(parents=True, exist_ok=True)

    efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    status_rows = []

    print(f"[INFO] Fetching {len(mito_df)} mitochondrial GenBank records from NCBI RefSeq ...")
    for _, row in mito_df.iterrows():
        tid = row["taxon_id"]
        acc = row["accession"]
        gbk_path = gbk_dir / f"{tid}.gbk"
        faa_path = prot_dir / f"{tid}.faa"

        if not (gbk_path.exists() and gbk_path.stat().st_size > 1000):
            for attempt in range(3):
                try:
                    r = requests.get(
                        efetch_url,
                        params={
                            "db": "nuccore",
                            "id": acc,
                            "rettype": "gbwithparts",
                            "retmode": "text",
                        },
                        timeout=30,
                    )
                    r.raise_for_status()
                    if "LOCUS" in r.text:
                        gbk_path.write_text(r.text)
                        break
                except Exception as exc:
                    print(f"  [WARN] Retry {attempt + 1} failed for {acc}: {exc}")
                time.sleep(1.0)
            time.sleep(0.4)

        # Parse CDS features from GenBank
        n_cds = 0
        if gbk_path.exists() and gbk_path.stat().st_size > 500:
            lines = []
            for rec in SeqIO.parse(gbk_path, "genbank"):
                for feat in rec.features:
                    if feat.type != "CDS":
                        continue
                    q = feat.qualifiers
                    trans = q.get("translation", [None])[0]
                    if not trans:
                        continue
                    gene = q.get("gene", [q.get("locus_tag", [f"cds{n_cds}"])[0]])[0]
                    prod = q.get("product", ["unknown"])[0].replace("\n", " ")
                    prot_id = q.get("protein_id", [f"{acc}_cds{n_cds}"])[0]
                    clean_gene = gene.replace(" ", "_")
                    header = f">{prot_id} gene={clean_gene} [{row['species']}] {prod}"
                    lines.append(header)
                    lines.append(trans.strip("*"))
                    n_cds += 1
            faa_path.write_text("\n".join(lines) + "\n")
            print(f"  [OK] {row['species']:28s} ({acc}): {n_cds:3d} CDS proteins")
        else:
            print(f"  [FAIL] {row['species']:28s} ({acc})")

        status_rows.append(
            {
                "taxon_id": tid,
                "species": row["species"],
                "accession": acc,
                "n_proteins": n_cds,
            }
        )
    return pd.DataFrame(status_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch bacterial and mitochondrial proteomes.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    max_cpus = min(int(cfg["compute"]["max_cpus"]), 10)
    Path("results/qc").mkdir(parents=True, exist_ok=True)

    prok_df = pd.read_csv("data/selected_prokaryotes.tsv", sep="\t")
    prok_status = fetch_prokaryotic_proteomes(prok_df, Path("data/genomes"), max_cpus)
    prok_status.to_csv("results/qc/prokaryote_download_status.tsv", sep="\t", index=False)

    mito_df = pd.read_csv("data/selected_mitochondria.tsv", sep="\t")
    mito_status = fetch_mitochondrial_proteomes(mito_df, Path("data/mitochondria"))
    mito_status.to_csv("results/qc/mitochondria_download_status.tsv", sep="\t", index=False)

    n_prok_ok = (prok_status["n_proteins"] > 500).sum()
    n_mito_ok = (mito_status["n_proteins"] >= 10).sum()
    print("\n=== DOWNLOAD SUMMARY ===")
    print(f"Prokaryotes with >500 proteins: {n_prok_ok}/{len(prok_status)}")
    print(prok_status["source"].value_counts().to_string())
    print(f"Mitochondria with >=10 CDS:     {n_mito_ok}/{len(mito_status)}")


if __name__ == "__main__":
    main()
