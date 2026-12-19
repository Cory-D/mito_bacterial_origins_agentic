#!/usr/bin/env python3
"""
01_select_taxa.py
=================
Selects a phylogenetically balanced, high-quality, non-redundant dataset of:
  1. Prokaryotic genomes from GTDB v232 covering ALL 31 named orders of
     Alphaproteobacteria, key deep/uncultured alphaproteobacterial orders
     (including MarineAlpha/HIMB59/UBA/TMED clades), Iodidimonas (Geiger et al.
     2023), Magnetococcia, deep Pseudomonadota class c__MNWR01, and diverse
     Gammaproteobacteria (incl. former Betaproteobacteria) + Zetaproteobacteria
     outgroups.
  2. Slow-evolving, gene-rich eukaryotic mitochondrial genomes from NCBI RefSeq
     Organelles, anchored heavily on Jakobids (Andalucia godoyi, Reclinomonas
     americana, etc.) and deep representatives across eukaryotic supergroups.

Outputs:
  - data/selected_prokaryotes.tsv
  - data/selected_mitochondria.tsv
"""

from __future__ import annotations

import argparse
import re
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import requests
import yaml


# Target slow-evolving, gene-rich eukaryotic mitochondrial genomes across all
# major eukaryotic supergroups (avoiding fast-evolving bilaterian/fungal mtDNAs).
EUKARYOTE_TARGETS = [
    # Discoba - Jakobida (most bacterial-like, slow-evolving mtDNAs known)
    ("Andalucia godoyi", "Jakobida", "Discoba"),
    ("Reclinomonas americana", "Jakobida", "Discoba"),
    ("Jakoba libera", "Jakobida", "Discoba"),
    ("Jakoba bahamiensis", "Jakobida", "Discoba"),
    ("Seculamonas ecuadoriensis", "Jakobida", "Discoba"),
    ("Histiona aroides", "Jakobida", "Discoba"),
    ("Ophirina amphinema", "Jakobida", "Discoba"),
    # Discoba - Tsukubamonadida & Heterolobosea
    ("Tsukubamonas globosa", "Tsukubamonadida", "Discoba"),
    ("Naegleria gruberi", "Heterolobosea", "Discoba"),
    # Malawimonadida (deep-branching, gene-rich mtDNA)
    ("Malawimonas jakobiformis", "Malawimonadida", "Malawimonada"),
    # CRuMs / Collodictyonida (deep-branching, gene-rich mtDNA)
    ("Diphylleia rotans", "Diphylleida", "CRuMs"),
    # Diaphoretickes - Cryptista, Archaeplastida, Stramenopiles
    ("Rhodomonas salina", "Cryptista", "Diaphoretickes"),
    ("Hemiselmis andersenii", "Cryptista", "Diaphoretickes"),
    ("Cyanophora paradoxa", "Glaucophyta", "Archaeplastida"),
    ("Porphyra purpurea", "Rhodophyta", "Archaeplastida"),
    ("Chondrus crispus", "Rhodophyta", "Archaeplastida"),
    ("Marchantia polymorpha", "Streptophyta", "Archaeplastida"),
    ("Phytophthora infestans", "Oomycota", "Stramenopiles"),
    ("Cafeteria roenbergensis", "Bicosoecida", "Stramenopiles"),
    # Amorphea - Amoebozoa, Choanoflagellata, basal Fungi
    ("Acanthamoeba castellanii", "Amoebozoa", "Amorphea"),
    ("Dictyostelium discoideum", "Amoebozoa", "Amorphea"),
    ("Monosiga brevicollis", "Choanoflagellata", "Opisthokonta"),
    ("Allomyces macrogynus", "Blastocladiomycota", "Opisthokonta"),
]


# Key uncultured/deep alphaproteobacterial orders (including Martijn et al. 2018
# MarineAlpha / HIMB59 / UBA / TMED / Rs-D84 / RF32 clades).
UNCULTURED_PRIORITY_ORDERS = [
    "o__HIMB59",
    "o__Rs-D84",
    "o__RF32",
    "o__ATCC43930",
    "o__UBA8366",
    "o__CAAHEQ01",
    "o__MPNO01",
    "o__UBA9219",
    "o__RS24",
    "o__UBA3830",
    "o__TMED109",
    "o__UBA6615",
    "o__MED-G09",
    "o__UBA828",
    "o__RUG11792",
    "o__Bin95",
    "o__UBA2136",
    "o__UBA9655",
    "o__SMXS01",
    "o__MC1",
]


def parse_taxonomy_ranks(df: pd.DataFrame) -> pd.DataFrame:
    """Extract GTDB taxonomic ranks into explicit columns."""
    out = df.copy()
    for prefix, col in [
        ("p__", "phylum"),
        ("c__", "class"),
        ("o__", "order"),
        ("f__", "family"),
        ("g__", "genus"),
        ("s__", "species"),
    ]:
        out[col] = out["gtdb_taxonomy"].str.extract(rf"({prefix}[^;]+)")
    return out


def score_genome_quality(df: pd.DataFrame) -> pd.Series:
    """Compute a composite quality score favoring complete, clean RefSeq genomes."""
    comp = df["checkm2_completeness"].fillna(0.0)
    contam = df["checkm2_contamination"].fillna(10.0)
    contigs = df["contig_count"].fillna(1000).clip(lower=1)
    is_refseq = df["accession"].str.startswith("RS_").astype(float)
    is_complete = (df["ncbi_assembly_level"] == "Complete Genome").astype(float)
    return (
        comp
        - 5.0 * contam
        - 2.0 * np.log10(contigs)
        + 4.0 * is_refseq
        + 3.0 * is_complete
    )


def pick_diverse_reps(
    sub: pd.DataFrame,
    n_reps: int,
    min_comp: float = 88.0,
    min_comp_fallback: float = 75.0,
    max_contam: float = 3.0,
) -> pd.DataFrame:
    """
    Pick up to n_reps high-quality genomes from a clade, maximizing family
    and GC% diversity (e.g., capturing both AT-rich and GC-rich Rickettsiales).
    """
    filt = sub[
        (sub["checkm2_completeness"] >= min_comp)
        & (sub["checkm2_contamination"] <= max_contam)
    ].copy()
    if len(filt) < n_reps:
        filt = sub[
            (sub["checkm2_completeness"] >= min_comp_fallback)
            & (sub["checkm2_contamination"] <= max_contam + 1.5)
        ].copy()
    if len(filt) == 0:
        filt = sub.copy()
    if len(filt) == 0:
        return filt

    filt["quality_score"] = score_genome_quality(filt)
    filt = filt.sort_values("quality_score", ascending=False)

    if n_reps == 1 or len(filt) <= n_reps:
        return filt.head(n_reps)

    # First pick best representative per distinct family to maximize phylogenetic spread
    chosen_indices: List[int] = []
    seen_families = set()
    # Keep top candidates across families, prioritizing GC extremes if n_reps >= 3
    fam_best = filt.drop_duplicates(subset=["family"], keep="first")

    if len(fam_best) >= n_reps and n_reps >= 3:
        # Always include highest quality overall, lowest GC, and highest GC among high-quality families
        top_pool = fam_best.head(max(n_reps * 3, 12))
        idx_best = top_pool.index[0]
        idx_low_gc = top_pool["gc_percentage"].idxmin()
        idx_high_gc = top_pool["gc_percentage"].idxmax()
        for idx in [idx_best, idx_low_gc, idx_high_gc]:
            if idx not in chosen_indices:
                chosen_indices.append(idx)
                seen_families.add(filt.loc[idx, "family"])

    for idx, row in fam_best.iterrows():
        if len(chosen_indices) >= n_reps:
            break
        if idx not in chosen_indices:
            chosen_indices.append(idx)
            seen_families.add(row["family"])

    # Fill remainder from top quality genomes if fewer families than n_reps
    for idx, _ in filt.iterrows():
        if len(chosen_indices) >= n_reps:
            break
        if idx not in chosen_indices:
            chosen_indices.append(idx)

    return filt.loc[chosen_indices]


def make_clean_taxon_id(prefix: str, gtdb_acc: str, label: str) -> str:
    """Create a short, filesystem/Newick/PHYLIP-safe unique taxon ID."""
    # Strip RS_/GB_ prefix and keep clean accession core
    acc_core = re.sub(r"^(RS_|GB_)", "", gtdb_acc).replace(".", "_")
    clean_lbl = re.sub(r"[^A-Za-z0-9]+", "_", label).strip("_")[:18]
    return f"{prefix}_{clean_lbl}_{acc_core}"


def select_prokaryotes(metadata_path: Path, cfg: dict) -> pd.DataFrame:
    """Select phylogenetically balanced GTDB v232 prokaryotic taxa."""
    cols = [
        "accession",
        "checkm2_completeness",
        "checkm2_contamination",
        "contig_count",
        "gc_percentage",
        "genome_size",
        "gtdb_representative",
        "gtdb_taxonomy",
        "ncbi_organism_name",
        "ncbi_assembly_level",
        "ncbi_genbank_assembly_accession",
    ]
    print(f"[INFO] Loading GTDB metadata from {metadata_path} ...")
    df = pd.read_csv(metadata_path, sep="\t", usecols=cols, low_memory=False)
    reps = df[df["gtdb_representative"] == "t"].copy()
    pseudo = reps[reps["gtdb_taxonomy"].str.contains("p__Pseudomonadota", na=False)].copy()
    pseudo = parse_taxonomy_ranks(pseudo)

    selected_frames: List[pd.DataFrame] = []
    samp_cfg = cfg["data"]["sampling"]
    min_comp = float(samp_cfg["min_completeness"])
    min_comp_rare = float(samp_cfg["min_completeness_rare_order"])
    max_contam = float(samp_cfg["max_contamination"])

    # 1. c__Alphaproteobacteria: ALL 31 named orders
    alpha = pseudo[pseudo["class"] == "c__Alphaproteobacteria"].copy()
    named_orders = sorted(
        alpha[alpha["order"].str.match(r"o__[A-Z][a-z]+ales", na=False)]["order"].unique()
    )
    order_quotas = {
        "o__Rickettsiales": 6,
        "o__Pelagibacterales": 4,
        "o__Holosporales": 3,
        "o__Paracaedibacterales": 2,
        "o__Caedimonadales": 2,
        "o__Rhodospirillales": 3,
        "o__Rhizobiales": 3,
        "o__Rhodobacterales": 3,
        "o__Caulobacterales": 2,
        "o__Sphingomonadales": 2,  # Iodidimonas added explicitly below!
        "o__Acetobacterales": 2,
        "o__Azospirillales": 2,
        "o__Geminicoccales": 2,
        "o__Minwuiales": 2,
        "o__Kiloniellales": 2,
        "o__Micavibrionales": 2,
        "o__Puniceispirillales": 2,
        "o__Elsterales": 2,
        "o__Tistrellales": 2,
    }

    for order in named_orders:
        sub = alpha[alpha["order"] == order]
        n_q = order_quotas.get(order, 1)
        picked = pick_diverse_reps(sub, n_q, min_comp, min_comp_rare, max_contam)
        picked = picked.copy()
        picked["selection_group"] = "Alphaproteobacteria_named"
        picked["clade_tag"] = order.replace("o__", "")
        selected_frames.append(picked)

    # 2. Explicitly include Iodidimonas (Geiger et al. 2023 Science Advances hypothesis)
    iodidi = alpha[
        alpha["gtdb_taxonomy"].str.contains("g__Iodidimonas", na=False)
        | alpha["ncbi_organism_name"].str.contains("Iodidimonas", case=False, na=False)
    ]
    picked_iod = pick_diverse_reps(iodidi, 3, min_comp=90.0, min_comp_fallback=85.0, max_contam=3.0)
    picked_iod = picked_iod.copy()
    picked_iod["selection_group"] = "Alphaproteobacteria_Iodidimonas"
    picked_iod["clade_tag"] = "Iodidimonas"
    selected_frames.append(picked_iod)

    # 3. Key uncultured/deep alphaproteobacterial orders (MarineAlpha, HIMB59, UBA, TMED, etc.)
    for order in UNCULTURED_PRIORITY_ORDERS:
        sub = alpha[alpha["order"] == order]
        if len(sub) == 0:
            continue
        n_q = 2 if order in ("o__HIMB59", "o__Rs-D84", "o__RF32", "o__TMED109", "o__UBA8366") else 1
        picked = pick_diverse_reps(sub, n_q, min_comp, min_comp_rare, max_contam)
        picked = picked.copy()
        picked["selection_group"] = "Alphaproteobacteria_uncultured"
        picked["clade_tag"] = order.replace("o__", "")
        selected_frames.append(picked)

    # 4. c__Magnetococcia (basal sister/root clade of Alphaproteobacteria)
    mag = pseudo[pseudo["class"] == "c__Magnetococcia"].copy()
    picked_mag = pick_diverse_reps(mag, 5, min_comp, min_comp_rare, max_contam)
    picked_mag = picked_mag.copy()
    picked_mag["selection_group"] = "Magnetococcia"
    picked_mag["clade_tag"] = "Magnetococcales"
    selected_frames.append(picked_mag)

    # 5. c__MNWR01 (deep uncultured Pseudomonadota class in GTDB v232)
    mnwr = pseudo[pseudo["class"] == "c__MNWR01"].copy()
    if len(mnwr) > 0:
        mnwr = mnwr.copy()
        mnwr["quality_score"] = score_genome_quality(mnwr)
        mnwr["selection_group"] = "Outgroup_MNWR01"
        mnwr["clade_tag"] = "MNWR01"
        selected_frames.append(mnwr)

    # 6. Outgroups: Zetaproteobacteria (3) + diverse Gammaproteobacteria (incl. former Beta, 11)
    zeta = pseudo[pseudo["class"] == "c__Zetaproteobacteria"].copy()
    picked_zeta = pick_diverse_reps(zeta, 3, min_comp, min_comp_rare, max_contam)
    picked_zeta = picked_zeta.copy()
    picked_zeta["selection_group"] = "Outgroup_Zetaproteobacteria"
    picked_zeta["clade_tag"] = "Zetaproteobacteria"
    selected_frames.append(picked_zeta)

    gamma = pseudo[pseudo["class"] == "c__Gammaproteobacteria"].copy()
    gamma_orders = [
        ("o__Burkholderiales", 3),        # Former Betaproteobacteria
        ("o__Acidiferrobacterales", 1),   # Deep Gammaproteobacteria
        ("o__Chromatiales", 1),
        ("o__Methylococcales", 1),
        ("o__Pseudomonadales", 1),
        ("o__Enterobacterales", 1),
        ("o__Xanthomonadales", 1),
        ("o__Thiotrichales", 1),
        ("o__Legionellales", 1),
    ]
    for g_ord, n_q in gamma_orders:
        sub = gamma[gamma["order"] == g_ord]
        if len(sub) == 0:
            continue
        picked = pick_diverse_reps(sub, n_q, min_comp=95.0, min_comp_fallback=88.0, max_contam=2.0)
        picked = picked.copy()
        picked["selection_group"] = "Outgroup_Gammaproteobacteria"
        picked["clade_tag"] = g_ord.replace("o__", "")
        selected_frames.append(picked)

    combined = pd.concat(selected_frames, ignore_index=True)
    # Deduplicate by accession (keeping explicit Iodidimonas tag if duplicated)
    combined = combined.sort_values(
        by="selection_group",
        key=lambda s: s.map(lambda x: 0 if "Iodidimonas" in x else 1),
    )
    combined = combined.drop_duplicates(subset=["accession"], keep="first").reset_index(drop=True)

    # Assign clean NCBI accession (remove GTDB RS_/GB_ prefix) and unique taxon IDs
    combined["ncbi_accession"] = combined["accession"].str.replace(r"^(RS_|GB_)", "", regex=True)
    taxon_ids = []
    for _, row in combined.iterrows():
        if row["selection_group"].startswith("Outgroup"):
            pfx = "OUT"
        elif row["selection_group"] == "Magnetococcia":
            pfx = "MAG"
        else:
            pfx = "ALP"
        taxon_ids.append(make_clean_taxon_id(pfx, row["accession"], row["clade_tag"]))
    combined["taxon_id"] = taxon_ids

    return combined


def query_ncbi_mito_refseq(species: str) -> Optional[Dict[str, str]]:
    """Query NCBI Entrez E-utilities for a RefSeq complete mitochondrial genome."""
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    esummary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

    queries = [
        f'"{species}"[Organism] AND mitochondrion[Filter] AND refseq[Filter] AND "complete genome"[Title]',
        f'"{species}"[Organism] AND mitochondrion[Filter] AND refseq[Filter]',
        f'"{species}"[Organism] AND mitochondrion[Filter] AND "complete genome"[Title]',
    ]
    for q in queries:
        try:
            r = requests.get(
                esearch_url,
                params={"db": "nuccore", "term": q, "retmode": "json", "retmax": 5},
                timeout=20,
            )
            r.raise_for_status()
            idlist = r.json().get("esearchresult", {}).get("idlist", [])
            if not idlist:
                time.sleep(0.35)
                continue
            time.sleep(0.35)
            rs = requests.get(
                esummary_url,
                params={"db": "nuccore", "id": ",".join(idlist), "retmode": "json"},
                timeout=20,
            )
            rs.raise_for_status()
            res = rs.json().get("result", {})
            # Prefer NC_ RefSeq entries with largest genome length
            best = None
            for uid in idlist:
                doc = res.get(uid)
                if not doc:
                    continue
                acc = doc.get("accessionversion", "")
                slen = int(doc.get("slen", 0))
                title = doc.get("title", "")
                if slen < 12000:
                    continue
                is_nc = acc.startswith("NC_")
                score = (1 if is_nc else 0, slen)
                if best is None or score > best[0]:
                    best = (score, {"nuccore_uid": uid, "accession": acc, "length_bp": slen, "title": title})
            if best is not None:
                return best[1]
        except Exception as exc:
            print(f"[WARN] NCBI query failed for {species}: {exc}")
        time.sleep(0.35)
    return None


def select_mitochondria() -> pd.DataFrame:
    """Resolve NCBI RefSeq mitochondrial accessions for slow-evolving eukaryotes."""
    rows = []
    print(f"[INFO] Querying NCBI Entrez for {len(EUKARYOTE_TARGETS)} slow-evolving eukaryotic mtDNAs ...")
    for species, group, supergroup in EUKARYOTE_TARGETS:
        hit = query_ncbi_mito_refseq(species)
        if hit is None:
            print(f"  [MISS] {species}")
            continue
        short_sp = re.sub(r"[^A-Za-z0-9]+", "_", species)[:18]
        tid = f"MIT_{short_sp}_{hit['accession'].replace('.', '_')}"
        print(f"  [OK]   {species:28s} -> {hit['accession']:14s} ({hit['length_bp']:,} bp)")
        rows.append(
            {
                "taxon_id": tid,
                "species": species,
                "group": group,
                "supergroup": supergroup,
                "accession": hit["accession"],
                "nuccore_uid": hit["nuccore_uid"],
                "length_bp": hit["length_bp"],
                "title": hit["title"],
            }
        )
        time.sleep(0.35)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Select balanced GTDB v232 prokaryotes and slow-evolving eukaryotic mtDNAs.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    meta_path = Path(cfg["data"]["gtdb_metadata_local"])
    prok_df = select_prokaryotes(meta_path, cfg)
    out_prok = Path("data/selected_prokaryotes.tsv")
    out_prok.parent.mkdir(parents=True, exist_ok=True)
    prok_df.to_csv(out_prok, sep="\t", index=False)

    print(f"\n[SUMMARY] Selected {len(prok_df)} prokaryotic genomes -> {out_prok}")
    print(prok_df["selection_group"].value_counts().to_string())
    print(f"Distinct Alphaproteobacteria orders covered: {prok_df[prok_df['class']=='c__Alphaproteobacteria']['order'].nunique()}")

    mito_df = select_mitochondria()
    out_mito = Path("data/selected_mitochondria.tsv")
    mito_df.to_csv(out_mito, sep="\t", index=False)
    print(f"\n[SUMMARY] Selected {len(mito_df)} eukaryotic mitochondrial genomes -> {out_mito}")


if __name__ == "__main__":
    main()
