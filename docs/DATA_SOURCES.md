# Data Sources, Timestamps & Cryptographic Provenance

To keep this repository lightweight while guaranteeing **100% bit-level independent reproducibility**, raw multi-hundred-MB FASTA, GenBank, and ZIP archives are **excluded from Git** (`.gitignore`) and instead pinned via:
1. **Exact versioned public accessions & download scripts** ([`scripts/01_select_taxa.py`](../scripts/01_select_taxa.py), [`scripts/02_fetch_proteomes.py`](../scripts/02_fetch_proteomes.py), [`scripts/10_trackB_nuclear_egt.py`](../scripts/10_trackB_nuclear_egt.py), [`scripts/14_validate_magnetococcia_csis.py`](../scripts/14_validate_magnetococcia_csis.py)).
2. **A 202-record SHA-256 cryptographic manifest with UTC ISO-8601 download timestamps** ([`data/DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv)) verified automatically via [`scripts/00_verify_data_manifest.py`](../scripts/00_verify_data_manifest.py).

---

## 1. Primary Datasets & Master Archive SHA-256 Digests

| Dataset Group | Exact Version / Count | Downloaded (UTC) | Total Size | Master Archive / Anchor SHA-256 | Source Repository |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **GTDB Bacterial Metadata** | **Release v232** (878,998 genomes; 189,801 species reps; Apr 2026) | `2026-12-18T00:02:00Z` | `289.1 MB` |*(see [`DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv) row 1)* | https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz `[49, 50]` |
| **Core 107 Prokaryotic Genomes & Proteomes** (Tracks A, B, C) | **107 species reps** (31 named Alpha orders, 20 uncultured orders, *Iodidimonas*, 5 *Magnetococcia*, `c__MNWR01`, 14 Beta/Gamma/Zeta outgroups) | `2026-12-18T00:05:34Z` | `151.9 MB` (`.zip`) / `132.3 MB` (`107 .faa`) | *(108 per-archive & per-proteome SHA-256 digests in [`DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv))* | NCBI Datasets CLI `[51]` + Prodigal v2.6.3 `[60]` on unannotated MAGs ([`selected_prokaryotes.tsv`](../data/selected_prokaryotes.tsv)) |
| **23 Slow-Evolving Eukaryotic mtDNAs** (Tracks A & C) | **23 complete RefSeq organelles** anchored on **7 Jakobid protists** (`NC_021124.1` *Andalucia*, `NC_001823.1` *Reclinomonas*, *Jakoba*, *Ophirina*, etc.) | `2026-12-18T00:05:52Z` | `3.29 MB` (`23 .gbk`) | *(23 per-accession `.gbk` SHA-256 digests in [`DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv))* | NCBI RefSeq Organelle / E-utilities `gbwithparts` ([`selected_mitochondria.tsv`](../data/selected_mitochondria.tsv)) `[7]` |
| **Track B Nuclear-EGT Proteomes & MitoCarta Seeds** | **20 Human Swiss-Prot seeds** + **12 plastid-free Eukaryotic Reference Proteomes** (`UP000005640`..`UP000011083` across 5 supergroups) | `2026-12-19T03:50:26Z` – `03:53:45Z` | `239.9 MB` (`12 .faa` + `12 KB` seeds) | *(13 per-proteome SHA-256 digests in [`DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv))* | UniProt REST API (`proteome:UP000*`) `[52]` & MitoCarta 3.0 `[53]` |
| **All-56 *Magnetococcia* Whole-Class CSI Panel** | **All 56 GTDB v232 `c__Magnetococcia` species reps** across **16 families** (`44` NCBI annotated + `12` Prodigal-translated MAGs) | `2026-12-19T20:40:19Z` | `98.3 MB` (`.zip`) / `83.0 MB` (`56 .faa`) | *(57 per-archive & per-proteome SHA-256 digests in [`DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv))* | GTDB v232 `[49]` + NCBI Datasets CLI `[51]` + Prodigal v2.6.3 `[60]` |

---

## 2. How Independent Researchers Verify Local Downloads

After cloning this repository and running the data acquisition steps (or `./run_pipeline.sh`), run:

```bash
python3 scripts/00_verify_data_manifest.py --verify
```

This checks every local file in `data/` against its recorded byte size and 256-bit SHA-256 hash in [`data/DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv).
*(Note: NCBI `datasets download` dynamically packages a `dataset_catalog.json` inside `.zip` bundles whose zip-container hash can vary by download timestamp even when the extracted `.fna`/`.faa` files are byte-identical; therefore, [`data/DATA_MANIFEST.tsv`](../data/DATA_MANIFEST.tsv) hashes **every individual extracted/translated `.faa` and `.gbk` sequence file** [198 sequence files + 4 primary bundles = 202 records] so sequence-level bit identity is verifiable independent of zip container timestamps.)*

---

## 3. Additional Data Sources for Future Extensions

| Repository | Scope | Recommended Extension | URL |
| :--- | :--- | :--- | :--- |
| **EukProt v3+** | ~1,000+ curated eukaryotic proteomes | Expanding Track B from 12 plastid-free Reference Proteomes to 200+ deep protist nuclear proteomes for `ALE`/`GeneRax` DTL reconciliation | https://evocellbio.com/eukprot/ |
| **SPIRE** (EMBL) | >1M uniformly binned MAGs from ~100k global metagenomes | Mining unsampled oxic–anoxic transition zone (OATZ) basal Alphaproteobacteria & *Magnetococcia* relatives | https://spire.embl.de/ |
| **ProGenomes 3** | Consistently annotated prokaryotic `specI` clusters & habitat tags | Cross-checking ecological habitat / oxygen / temperature annotations across basal Pseudomonadota | https://progenomes.embl.de/ |
| **JGI IMG/M & GEM** | Global marine, sediment & hydrothermal MAG catalogs | Targeting deep marine sediment lineages around the *Magnetococcia*–crown Alphaproteobacteria bifurcation | https://genome.jgi.doe.gov/GEMs |
