# Data Sources & Provenance

This study draws directly from primary, version-pinned public genomic repositories so that every taxon, accession, and sequence is 100% reproducible.

## 1. Primary Sources Used Directly in This Pipeline

| Source | Version / Snapshot | Role in This Investigation | Access URL |
| :--- | :--- | :--- | :--- |
| **GTDB** (Genome Taxonomy Database) | **Release v232** (Apr 15, 2026; 878,998 bacterial genomes, 189,801 species reps) | Standardized phylogenomic sampling across all 31 named `c__Alphaproteobacteria` orders, 20 major uncultured alphaproteobacterial orders, *Iodidimonas*, `c__Magnetococcia`, `c__MNWR01`, and `c__Zetaproteobacteria`/`c__Gammaproteobacteria` outgroups | https://data.gtdb.ecogenomic.org/releases/latest/ |
| **NCBI Datasets / RefSeq & GenBank** | Queried Dec 18, 2026 | Bacterial proteomes (`protein.faa`) and genomic contigs (`*.fna`, translated with Prodigal v2.6.3 when unannotated) for all 107 selected GTDB species representatives | https://www.ncbi.nlm.nih.gov/datasets/ |
| **NCBI RefSeq Organelle Genomes** | Queried Dec 18, 2026 | Complete mitochondrial GenBank records (`gbwithparts`) and CDS translations for 23 slow-evolving eukaryotes, anchored on 7 Jakobid protists (*Andalucia godoyi*, *Reclinomonas americana*, *Jakoba libera*, *Jakoba bahamiensis*, *Seculamonas ecuadoriensis*, *Histiona aroides*, *Ophirina amphinema*) | https://www.ncbi.nlm.nih.gov/genome/organelle/ |

Full per-taxon accession tables, CheckM2 completeness/contamination values, and download logs are stored in:
* [`data/selected_prokaryotes.tsv`](../data/selected_prokaryotes.tsv)
* [`data/selected_mitochondria.tsv`](../data/selected_mitochondria.tsv)
* [`results/qc/prokaryote_download_status.tsv`](../results/qc/prokaryote_download_status.tsv)
* [`results/qc/mitochondria_download_status.tsv`](../results/qc/mitochondria_download_status.tsv)

---

## 2. Additional Recommended Sources for Future Expansion

Beyond **ProGenomes**, **NCBI RefSeq**, **UniProt**, and **GTDB**, researchers extending this repository (e.g., to nuclear-encoded mitochondrial proteomes or deeper environmental MAG mining) should consider:

| Repository | Scope | Best Use Case | URL |
| :--- | :--- | :--- | :--- |
| **SPIRE** (EMBL) | >1M uniformly binned MAGs from ~100k global metagenomes | Mining novel deep-branching uncultured alphaproteobacterial MAGs not yet cataloged in GTDB | https://spire.embl.de/ |
| **JGI IMG/M & GEM** | Global catalog of uncultivated MAGs from marine, sediment, and hydrothermal ecosystems | Sampling anoxic–oxic interface Alphaproteobacteria (ecologically relevant to eukaryogenesis) | https://genome.jgi.doe.gov/GEMs |
| **EMBL-EBI MGnify** | Biome-organized MAG catalogs (marine, aquatic, host-associated) | Targeted mining of microaerophilic/host-associated marine Alphaproteobacteria | https://www.ebi.ac.uk/metagenomics |
| **Tara Oceans / TOPAZ** | Global ocean planktonic & particle-associated MAG catalogs | Breaking long marine branches (*MarineAlpha*, *Pelagibacterales*, *HIMB59*) | https://www.ebi.ac.uk/ena |
| **EukProt (v3+)** | ~1,000+ curated proteomes spanning every eukaryotic supergroup | Expanding from mtDNA-encoded markers (~30 genes) to **nuclear-encoded** mitochondrial proteins (~150–300 genes) for DTL reconciliation (`ALE`/`GeneRax`) | https://evocellbio.com/eukprot/ |
| **MitoCarta 3.0 / MitoCoP** | Experimentally validated mitochondrial proteomes | Separating genuine endosymbiont-derived nuclear genes from cytosolic paralogs | https://www.broadinstitute.org/mitocarta |
| **ProGenomes 3** | Consistently annotated prokaryotic genomes clustered into specI species clusters | Standardized bacterial gene-family orthology & habitat metadata | https://progenomes.embl.de/ |
