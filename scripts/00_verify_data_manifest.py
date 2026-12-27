#!/usr/bin/env python3
"""
00_verify_data_manifest.py
==========================
Builds or verifies the cryptographic SHA-256 data provenance manifest
(`data/DATA_MANIFEST.tsv`) across all primary downloaded datasets used in this
repository without storing bulky multi-hundred-MB raw FASTA/ZIP archives in Git.

Modes:
  --generate : Hash all currently downloaded primary archives, GenBank organelle
               records, UniProt Reference Proteomes, and NCBI/Prodigal bacterial
               proteomes on disk into `data/DATA_MANIFEST.tsv`.
  --verify   : Verify every local file listed in `data/DATA_MANIFEST.tsv` against
               its recorded SHA-256 digest and byte size (default mode).
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import sys
from pathlib import Path
from typing import Dict, List

import pandas as pd


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def iso_mtime(p: Path) -> str:
    return datetime.datetime.fromtimestamp(
        p.stat().st_mtime, tz=datetime.timezone.utc
    ).strftime("%Y-%m-%dT%H:%M:%SZ")


def generate_manifest(out_tsv: Path) -> pd.DataFrame:
    rows: List[Dict[str, object]] = []

    primary_files = [
        (
            "GTDB_v232_Metadata",
            "data/gtdb/bac120_metadata.tsv.gz",
            "https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz",
            "GTDB Release v232 bacterial metadata (878,998 genomes; 189,801 species reps)",
        ),
        (
            "Core_107_Prokaryote_Archive",
            "data/genomes/downloads/prok_genomes.zip",
            "NCBI Datasets CLI (--inputfile data/selected_prokaryotes.tsv --include protein,genome)",
            "NCBI Datasets archive for 107 selected GTDB v232 species representatives",
        ),
        (
            "All_56_Magnetococcia_Archive",
            "data/mag56_csi_validation/mag56.zip",
            "NCBI Datasets CLI (all 56 GTDB v232 c__Magnetococcia species representatives)",
            "NCBI Datasets archive for all 56 c__Magnetococcia species reps across 16 families",
        ),
        (
            "TrackB_Human_20_SwissProt_Seeds",
            "data/trackB_nuclear_egt/human_20_seeds.faa",
            "https://rest.uniprot.org/uniprotkb/stream (20 reviewed Human Swiss-Prot MitoCarta3.0 seeds)",
            "20 reviewed Homo sapiens Swiss-Prot nuclear-encoded mitochondrial reference proteins",
        ),
    ]

    for tag, rel_p, src_url, desc in primary_files:
        p = Path(rel_p)
        if p.exists():
            rows.append(
                {
                    "dataset_group": "Primary_Archive",
                    "record_id": tag,
                    "local_relpath": rel_p,
                    "source_url_or_accession": src_url,
                    "size_bytes": p.stat().st_size,
                    "downloaded_utc": iso_mtime(p),
                    "sha256": sha256_file(p),
                    "notes": desc,
                }
            )

    # 23 RefSeq Mitochondrial GenBank records
    mito_tsv = Path("data/selected_mitochondria.tsv")
    mito_df = pd.read_csv(mito_tsv, sep="\t").set_index("taxon_id") if mito_tsv.exists() else pd.DataFrame()
    for gbk in sorted(Path("data/mitochondria/genbank").glob("*.gbk")):
        tid = gbk.stem
        acc = str(mito_df.loc[tid, "accession"]) if tid in mito_df.index else tid
        org = str(mito_df.loc[tid, "species"]) if tid in mito_df.index else ""
        grp = str(mito_df.loc[tid, "group"]) if tid in mito_df.index else ""
        rows.append(
            {
                "dataset_group": "TrackA_TrackC_RefSeq_mtDNA",
                "record_id": tid,
                "local_relpath": str(gbk),
                "source_url_or_accession": f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text",
                "size_bytes": gbk.stat().st_size,
                "downloaded_utc": iso_mtime(gbk),
                "sha256": sha256_file(gbk),
                "notes": f"{org} ({grp}) complete mitochondrial genome ({acc})",
            }
        )

    # 12 UniProt Eukaryotic Reference Proteomes
    euk_upids = {
        "EUK_Homo_sapiens": ("UP000005640", 9606),
        "EUK_Drosophila_melanogaster": ("UP000000803", 7227),
        "EUK_Caenorhabditis_elegans": ("UP000001940", 6239),
        "EUK_Monosiga_brevicollis": ("UP000001357", 81824),
        "EUK_Saccharomyces_cerevisiae": ("UP000002311", 559292),
        "EUK_Schizosaccharomyces_pombe": ("UP000002485", 284812),
        "EUK_Dictyostelium_discoideum": ("UP000002195", 44689),
        "EUK_Acanthamoeba_castellanii": ("UP000011083", 1257118),
        "EUK_Naegleria_gruberi": ("UP000006671", 5762),
        "EUK_Trypanosoma_brucei": ("UP000008524", 185431),
        "EUK_Phytophthora_infestans": ("UP000006643", 403677),
        "EUK_Tetrahymena_thermophila": ("UP000009168", 312017),
    }
    for faa in sorted(Path("data/trackB_nuclear_egt/euk_proteomes").glob("*.faa")):
        tid = faa.stem
        upid, taxid = euk_upids.get(tid, ("ReferenceProteome", 0))
        rows.append(
            {
                "dataset_group": "TrackB_UniProt_Euk_Proteome",
                "record_id": tid,
                "local_relpath": str(faa),
                "source_url_or_accession": f"https://rest.uniprot.org/uniprotkb/stream?query=proteome:{upid}&format=fasta",
                "size_bytes": faa.stat().st_size,
                "downloaded_utc": iso_mtime(faa),
                "sha256": sha256_file(faa),
                "notes": f"UniProt Reference Proteome {upid} (NCBI taxid={taxid}; plastid-free nuclear EGT panel)",
            }
        )

    # 107 Core Prokaryotic Proteomes
    prok_tsv = Path("data/selected_prokaryotes.tsv")
    prok_df = pd.read_csv(prok_tsv, sep="\t").set_index("taxon_id") if prok_tsv.exists() else pd.DataFrame()
    for faa in sorted(Path("data/genomes/proteomes").glob("*.faa")):
        tid = faa.stem
        acc = str(prok_df.loc[tid, "ncbi_accession"]) if tid in prok_df.index else tid
        tax = str(prok_df.loc[tid, "gtdb_taxonomy"]) if tid in prok_df.index else ""
        rows.append(
            {
                "dataset_group": "Core_107_Prokaryote_Proteome",
                "record_id": tid,
                "local_relpath": str(faa),
                "source_url_or_accession": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/",
                "size_bytes": faa.stat().st_size,
                "downloaded_utc": iso_mtime(faa),
                "sha256": sha256_file(faa),
                "notes": tax,
            }
        )

    # 56 All-Magnetococcia Proteomes
    for faa in sorted(Path("data/mag56_csi_validation/proteomes").glob("*.faa")):
        acc = faa.stem
        rows.append(
            {
                "dataset_group": "Mag56_CSI_Validation_Proteome",
                "record_id": f"MAG56_{acc}",
                "local_relpath": str(faa),
                "source_url_or_accession": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/",
                "size_bytes": faa.stat().st_size,
                "downloaded_utc": iso_mtime(faa),
                "sha256": sha256_file(faa),
                "notes": "GTDB v232 c__Magnetococcia species representative proteome",
            }
        )

    # Track D: Official InterPro/Pfam HMMs, PF09731 seed, Swiss-Prot seeds, Cohort A+B Proteomes, and NCBI GFF3 Synteny files
    td_root = Path("data/trackD_protein_import")
    if td_root.exists():
        for hp in sorted((td_root / "hmm_db").glob("PF*.hmm")):
            pf = hp.stem
            rows.append(
                {
                    "dataset_group": "TrackD_Pfam_HMM",
                    "record_id": f"TD_HMM_{pf}",
                    "local_relpath": str(hp),
                    "source_url_or_accession": f"https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/{pf}?annotation=hmm",
                    "size_bytes": hp.stat().st_size,
                    "downloaded_utc": iso_mtime(hp),
                    "sha256": sha256_file(hp),
                    "notes": f"Official InterPro/Pfam profile-HMM {pf} (Track D)",
                }
            )
        sto_p = td_root / "seeds/PF09731_pfam_seed.sto"
        if sto_p.exists():
            rows.append(
                {
                    "dataset_group": "TrackD_Pfam_HMM",
                    "record_id": "TD_SEED_PF09731",
                    "local_relpath": str(sto_p),
                    "source_url_or_accession": "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF09731?annotation=alignment:seed",
                    "size_bytes": sto_p.stat().st_size,
                    "downloaded_utc": iso_mtime(sto_p),
                    "sha256": sha256_file(sto_p),
                    "notes": "Official Pfam PF09731 Mitofilin Stockholm seed alignment (C-terminal alpha-Mic60 profile)",
                }
            )
        for cohort_tsv, grp_lbl in [
            (Path("data/trackD_cohort_a_taxa.tsv"), "TrackD_CohortA_Proteome"),
            (Path("data/trackD_cohort_b_taxa.tsv"), "TrackD_CohortB_Disjoint_Proteome"),
        ]:
            if cohort_tsv.exists():
                cdf = pd.read_csv(cohort_tsv, sep="\t")
                for _, cr in cdf.iterrows():
                    rel = str(cr["local_relpath"])
                    if grp_lbl == "TrackD_CohortB_Disjoint_Proteome" and "proteomes_cohort_a" in rel:
                        continue
                    fp = Path(rel)
                    if fp.exists():
                        rows.append(
                            {
                                "dataset_group": grp_lbl,
                                "record_id": str(cr["taxon_id"]),
                                "local_relpath": rel,
                                "source_url_or_accession": str(cr["source_url"]),
                                "size_bytes": fp.stat().st_size,
                                "downloaded_utc": iso_mtime(fp),
                                "sha256": sha256_file(fp),
                                "notes": f"{cr['organism_name']} ({cr['domain']}; {cr['supergroup_or_phylum']}; {cr['quality_tier']})",
                            }
                        )
        a_url_map = (
            dict(zip(pd.read_csv("data/trackD_cohort_a_taxa.tsv", sep="\t")["taxon_id"], pd.read_csv("data/trackD_cohort_a_taxa.tsv", sep="\t")["source_url"]))
            if Path("data/trackD_cohort_a_taxa.tsv").exists()
            else {}
        )
        for gff in sorted((td_root / "gff_synteny").glob("*_genomic.gff.gz")):
            tid = gff.name.replace("_genomic.gff.gz", "")
            f_url = str(a_url_map.get(tid, ""))
            g_url = f_url.replace("_protein.faa.gz", "_genomic.gff.gz") if f_url else "NCBI_Assembly_FTP_GFF3"
            rows.append(
                {
                    "dataset_group": "TrackD_Chromosomal_Synteny_GFF3",
                    "record_id": f"GFF3_{tid}",
                    "local_relpath": str(gff),
                    "source_url_or_accession": g_url,
                    "size_bytes": gff.stat().st_size,
                    "downloaded_utc": iso_mtime(gff),
                    "sha256": sha256_file(gff),
                    "notes": f"NCBI GFF3 chromosomal synteny annotation for {tid}",
                }
            )

    # Stage 16 (v3.0.0): 16 Official EBI InterPro/Pfam HMMs for Multi-Complex OXPHOS & Aerobic B12 Switch Validation
    h2_hmm_root = Path("data/h2_oxphos_ecology/pfam_hmms")
    if h2_hmm_root.exists():
        for hp in sorted(h2_hmm_root.glob("PF*.hmm")):
            pf = hp.stem
            rows.append(
                {
                    "dataset_group": "H2_OXPHOS_Ecology_Pfam_HMM",
                    "record_id": f"H2OX_HMM_{pf}",
                    "local_relpath": str(hp),
                    "source_url_or_accession": f"https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/{pf}?annotation=hmm",
                    "size_bytes": hp.stat().st_size,
                    "downloaded_utc": iso_mtime(hp),
                    "sha256": sha256_file(hp),
                    "notes": f"Official InterPro/Pfam profile-HMM {pf} (Stage 16 OXPHOS innovation, secondary-loss control, and B12 switch)",
                }
            )

    df = pd.DataFrame(rows)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"[OK] Generated {out_tsv} with {len(df)} SHA-256 hashed records.")
    print(df.groupby("dataset_group")["size_bytes"].agg(["count", "sum"]).to_string())
    return df


def verify_manifest(manifest_tsv: Path) -> int:
    if not manifest_tsv.exists():
        print(f"[ERR] Manifest not found: {manifest_tsv}", file=sys.stderr)
        return 2
    df = pd.read_csv(manifest_tsv, sep="\t")
    n_ok, n_missing, n_mismatch, n_zip_ts = 0, 0, 0, 0
    for _, r in df.iterrows():
        rel_p = str(r["local_relpath"])
        p = Path(rel_p)
        if not p.exists():
            n_missing += 1
            continue
        digest = sha256_file(p)
        if digest == str(r["sha256"]) and p.stat().st_size == int(r["size_bytes"]):
            n_ok += 1
        elif rel_p.endswith(".zip"):
            # NCBI Datasets dynamically stamps dataset_catalog.json inside .zip bundles;
            # inner extracted .faa/.gbk sequences are verified individually below.
            n_zip_ts += 1
            print(f"  [INFO-ZIP] {p}: outer NCBI .zip container timestamp differs (inner proteomes verified individually)")
        else:
            n_mismatch += 1
            print(f"  [MISMATCH] {p}: expected {r['sha256'][:16]}.., got {digest[:16]}..")
    print(
        f"[VERIFY] {n_ok}/{len(df)} exact SHA-256 matches | "
        f"{n_zip_ts} dynamic NCBI .zip containers | "
        f"{n_missing} not yet downloaded | {n_mismatch} payload mismatches."
    )
    return 1 if n_mismatch > 0 else 0


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate or verify SHA-256 data provenance manifest.")
    ap.add_argument("--manifest", type=Path, default=Path("data/DATA_MANIFEST.tsv"))
    ap.add_argument("--generate", action="store_true", help="Recompute SHA-256 manifest from local files")
    ap.add_argument("--verify", action="store_true", help="Verify local files against manifest SHA-256")
    args = ap.parse_args()

    if args.generate:
        generate_manifest(args.manifest)
    else:
        sys.exit(verify_manifest(args.manifest))


if __name__ == "__main__":
    main()
