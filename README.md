# Tracing the Bacterial Origin of Mitochondria

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25550937.svg)](https://doi.org/10.5281/zenodo.25550937)

As a fun experience, and following on the spirit of the recent Claude Conjectures release (https://www.anthropic.com/conjectures), I 'conjured up' a transparent, end-to-end reproducible, strictly **CPU-only** phylogenomic, Bayesian, statistical-physics, and rare-genomic-change investigation into the bacterial ancestry of the mitochondrion (~1.6–2.0 billion years ago).

Note that while I have worked on mitochondria in the past, and deployed phylogenetic methodologies in some of my previous studies, I cannot speak in detail on some of the ways that models and software packages were deployed here. This is **exploratory, proof-of-principal work testing the limits of agentic approaches when exploring interesting questions and surveying the literature**, and it is not necessarily something that would pass peer review. That said, I do not have reason to doubt, currently, the correctness of the conclusions and workflows.

* **Interactive Offline HTML Reports (Open Directly in Any Browser):**
  * **[`docs/index.html`](docs/index.html)** — Concise Overview Portal & study graphical abstract
  * **[`docs/general_report.html`](docs/general_report.html)** — Jargon-free General Audience Report (college biology level)
  * **[`docs/technical_report.html`](docs/technical_report.html)** — Full Technical Manuscript (9 specialist figures, tables & 53 citations)
  * **[`docs/validation_appendix.html`](docs/validation_appendix.html)** — Validation & Reproducibility Appendix (clean-room audit, SHA-256 provenance & 4 `SKILL.md` modules)
  * **[`docs/full_compendium.html`](docs/full_compendium.html)** — All-in-One Printable / Full-PDF Compendium combining every report & appendix
* **Markdown Reports:** **[`SUMMARY.md`](SUMMARY.md)** &middot; **[`RESULTS.md`](RESULTS.md)** &middot; **[`docs/AUDIT_AND_LIMITATIONS.md`](docs/AUDIT_AND_LIMITATIONS.md)**
* **60 Programmatically Verified Citations (CrossRef / PubMed):** **[`docs/REFERENCES.md`](docs/REFERENCES.md)**
* **208-Record SHA-256 Cryptographic Data Manifest:** **[`data/DATA_MANIFEST.tsv`](data/DATA_MANIFEST.tsv)** & **[`docs/DATA_SOURCES.md`](docs/DATA_SOURCES.md)**

![Two-Stage Conserved Indel Bracket and Multi-Track Convergence on H2](results/figures/fig10_two_stage_csi_bracket.png)

---

## Core Conclusion at a Glance

1. **Modern derived alphaproteobacterial orders are decisively falsified:** Across **Track A** (38 mtDNA proteins, `10,955 aa`, anchored on 7 jakobid protists `[7]`), **Track B** (15 nuclear-encoded soluble EGT proteins, `6,325 aa`, zero mtDNA overlap `[11, 53]`), and **Track C** (`16S + 23S` rRNA DNA, `3,549 nt`), monophyletic *Rickettsiales* (`H4`), *Pelagibacterales* (`H5`), *HIMB59* (`H6`), *Holosporales* (`H7`), *Rhodospirillales* (`H9`), and *Iodidimonas* (`H8` `[4]`) are rejected in favor of the deep base of Alphaproteobacteria around *Magnetococcia* (`H1`/`H2`) `[1, 2]`.
2. **Why standard models fail:** `86.2%` of taxa fail $\chi^2$ compositional stationarity ($p < 0.001$) `[21]`. Stationary models (`LG+F+G4`, `LG+C60`, `ELM+C60`) **split *Rickettsiales* in half by GC content**—pairing mitochondria only with AT-rich *Rickettsiales* (`30–35%` GC) while pushing GC-neutral *Rickettsiales* (`51.8%` GC) into *Acetobacterales* (`Fig. 6`). Even Bayesian `PhyloBayes-MPI CAT-GTR+G4` `[56]` (which breaks mitochondria out of *Rickettsiales* at `PP = 0.84`) fails posterior predictive compositional homogeneity (`Z = +32.78`).
3. **A two-stage Conserved Signature Indel (CSI) bracket across all 56 GTDB v232 *Magnetococcia* genomes pins the origin to `H2` (immediately post-*Magnetococcia*, sister to all crown Alphaproteobacteria):**
   * **Stage 1 (Pre-*Magnetococcia* stem):** Three deletions (`atp1 −11 aa`, `cob −3 aa`, `atp6 −2 aa`) unite ***Magnetococcia* + Crown Alphaproteobacteria + Mitochondria** (`98.8–100%`) against Beta/Gammaproteobacteria outgroups `[14–17]`.
   * **Stage 2 (Post-*Magnetococcia* stem, `H2`):** Validating `nad11` (Complex I NuoG) and `rps4` (ribosomal uS4) across **all 56 GTDB v232 `c__Magnetococcia` species representatives (16 families)** confirms that **100% of complete *Magnetococcia* orthologs retain the ancestral outgroup state** (`52/55` raw = `52/52` complete orthologs retain the `nad11` 8-aa deletion region [`6-aa` core window in `magnetococcia_56_csi_validation.tsv`], after excluding 3 truncated/frameshifted MAG contigs; `0/49` carry the `rps4` `+2-aa YP` or `+1-aa N` insertions), whereas **Mitochondria and Crown Alphaproteobacteria share all derived indels** (`94.7–100%`).
4. **Pure 2-body residue coevolution (`Zero-Sum Potts DCA`):** Projecting bacterial multi-subunit Potts couplings into the 20-state zero-sum gauge `[35, 36]` removes all 1-site AT/GC bias mathematically; jakobid mitochondria preserve strong bacterial 2-body epistasis (`Z = +71.6` to `+108.2`), and AT-rich parasites (*Rickettsiales*, *Pelagibacterales*, *Holosporales*, *Rs-D84*) drop well below free-living crown Alphaproteobacteria.

---

## Repository Architecture

```text
.
├── SUMMARY.md                       # Narrative claim-evidence-limitations-provenance report
├── RESULTS.md                       # Full quantitative tables across all phases & tracks
├── README.md                        # Repository landing page & quickstart
├── CITATION.cff                     # GitHub / Zenodo citation metadata
├── .zenodo.json                     # Zenodo DOI archive metadata descriptor
├── LICENSE                          # MIT License
├── environment.yml                  # Cross-platform conda-forge + bioconda specification
├── environment.lock.yml             # Exact audited package versions (IQ-TREE 3.1.4, etc.)
├── run_pipeline.sh                  # Complete 15-stage CPU-only pipeline (<=10 CPUs, <=24 GiB RAM)
├── config/
│   └── config.yaml                  # CPU/RAM caps, GTDB taxon quotas, 39 core markers, seeds
├── docs/
│   ├── index.html                   # Concise offline Overview Portal + splash graphical abstract
│   ├── general_report.html          # Standalone offline General Audience Report (4 bespoke figures)
│   ├── technical_report.html        # Standalone offline Full Technical Manuscript (9 figures)
│   ├── validation_appendix.html     # Standalone Validation, SHA-256 & 4-Skill Appendix
│   ├── full_compendium.html         # All-in-One Printable / Full-PDF Compendium
│   ├── AUDIT_AND_LIMITATIONS.md     # Software/data/figure audit log & methodological caveats
│   ├── DATA_SOURCES.md              # Primary repositories, timestamps & verification instructions
│   ├── METHODOLOGY.md               # Theoretical pitfalls & multi-track experimental design
│   └── REFERENCES.md                # 60 CrossRef/PubMed-verified citations with DOIs
├── skills/                          # Reusable modular protocols for researchers & AI agents
│   ├── deep-time-phylogenomics-qc/SKILL.md
│   ├── nonstationary-gfmix-and-2dgfmix/SKILL.md
│   ├── zero-sum-potts-epistasis/SKILL.md
│   └── conserved-signature-indel-bracket/SKILL.md
├── scripts/
│   ├── resource_guard.py            # Hard OS RLIMIT_AS (24 GiB) & thread/nice enforcement
│   ├── 00_verify_data_manifest.py   # Generate or verify 208 SHA-256 dataset digests
│   ├── 01_select_taxa.py            # Balanced GTDB v232 sampling (51 Alpha orders) + 23 mtDNAs
│   ├── 02_fetch_proteomes.py        # NCBI Datasets CLI + Prodigal v2.6.3 MAG translation
│   ├── 03_extract_align_qc.py       # 2-round competitive HMMER3, MAFFT L-INS-i, ML MAD QC, BMGE
│   ├── 04_diagnostics_and_bias.py   # GARP/FYMINK, RCFV, chi2, AA-PCA, site-stripping, recoding
│   ├── 05_phylogenomic_inference.py # Flagship ML trees (LG, iter-PMSF C60, ELM+C60, GHOST, ClipKIT)
│   ├── 05b_robustness_suite.py      # 29-run 3-axis robustness suite (gene sets, clades, taxa)
│   ├── 06_hypothesis_tests_gfmix.py # Constrained H1-H10 AU tests (C60, GHOST) + 1D-GFmix
│   ├── 07_simulation_and_rgc.py     # Saturation curves, AliSim simulations, CSI scan, synteny
│   ├── 08_plot_trees_and_summary.py # 35-run stability matrix & stationary-trap phylogram
│   ├── 09_frontier_methods.py       # NONREV Rootstrap, 2D-GFmix (GC x Hydro), Zero-Sum Potts DCA
│   ├── 10_trackB_nuclear_egt.py     # Track B: Nuclear-encoded mitochondrial EGT proteome
│   ├── 11_trackC_rrna_dna.py        # Track C: 16S + 23S rRNA non-coding DNA inference & AU tests
│   ├── 12_model_pressure_tests.py   # 5-model graft surgery, ASTRAL-IV, PhyloBayes CAT-GTR + PPS
│   ├── 13_ancestral_thermometer.py  # Exploratory ASR paleothermometry (CvP, IVYWREL_resid, rRNA GC)
│   ├── 14_validate_magnetococcia_csis.py # Whole-class CSI validation across all 56 Magnetococcia
│   ├── 15_generate_hero_csi_figure.py    # Unified figure studio (fig1-10, gen_fig1-5 & splash)
│   ├── 16_compare_cleanroom_v1_v2.py     # Independent 4-tier clean-room replication comparator
│   ├── 17_build_html_reports.py          # Build all 4 self-contained offline HTML reports
│   └── 18_programmatic_consistency_audit.py # Zero-tolerance 110+ check programmatic audit gate
├── data/
│   ├── DATA_MANIFEST.tsv            # 208 SHA-256 digests, byte sizes, URLs & UTC timestamps
│   ├── selected_prokaryotes.tsv     # 107 core GTDB v232 accessions & CheckM2 metrics
│   └── selected_mitochondria.tsv    # 23 slow-evolving eukaryotic mtDNA RefSeq accessions
└── results/
    ├── figures/                     # 16 visually audited figures (specialist, generalist & splash)
    ├── qc/                          # Marker QC, synteny, & all-56 Magnetococcia CSI slices
    ├── diagnostics/                 # Compositional stats, site chi2 scores & saturation
    ├── trees/                       # Flagship Newick treefiles & 35-run comparison table
    ├── hypothesis_tests/            # Stationary AU, GHOST AU & 1D-GFmix tables
    ├── frontier/                    # Outgroup-free NONREV, 2D-GFmix & Zero-Sum Potts tables
    ├── trackB_nuclear_egt/          # Nuclear-EGT origin QC, models & GFmix/AU results
    ├── trackC_rrna_dna/             # 16S+23S rRNA GC stats, models & AU results
    ├── pressure_tests/              # Graft surgery, gCF/sCF, ASTRAL-IV & PhyloBayes CAT-GTR+PPS
    └── thermometer/                 # Extant & ML-ASR molecular thermometer tables
```

---

## Independent Replication Quickstart

Raw multi-hundred-MB genome archives are **not** stored in Git; `./run_pipeline.sh` fetches them directly from pinned GTDB v232, NCBI Datasets/RefSeq, and UniProt endpoints and verifies SHA-256 checksums against [`data/DATA_MANIFEST.tsv`](data/DATA_MANIFEST.tsv):

```bash
# 1. Create the exact locked CPU-only Conda environment (bypasses Anaconda defaults ToS)
conda create -y -n mito_origin --override-channels -c conda-forge -c bioconda \
  $(awk '/^dependencies:/{f=1;next} f && /^  - /{sub(/^  - /,""); print}' environment.lock.yml)
conda activate mito_origin

# 2. Clone & compile GFmix C engine (handled automatically by run_pipeline.sh if absent)
git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
(cd tools/gfmix && git checkout aafc235 && make CC="${CC:-gcc}" CFLAGS="-O3")

# 3. Execute the full 15-stage pipeline (strictly capped at <=10 CPUs, <=24 GiB RAM)
./run_pipeline.sh config/config.yaml

# 4. Verify SHA-256 integrity of all 208 tracked manifest records
python3 scripts/00_verify_data_manifest.py --verify
```

---

## Verified Figures Gallery

* [`fig10_two_stage_csi_bracket.png`](results/figures/fig10_two_stage_csi_bracket.png) — **Hero Overview:** Two-stage CSI bracket cladogram, frequencies across all 56 *Magnetococcia*, and `nad11`/`rps4` sequence alignments.
* [`fig1_compositional_landscape.png`](results/figures/fig1_compositional_landscape.png) — Amino-acid PCA & lineage-specific `GARP/FYMINK` compositional bias.
* [`fig2_gene_biophysics_and_qc.png`](results/figures/fig2_gene_biophysics_and_qc.png) — Per-gene compositional divergence across soluble vs. transmembrane compartments.
* [`fig3_hypothesis_tests_stationary_vs_gfmix.png`](results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png) — Stationary `LG+C60+F+G4` AU tests vs. non-stationary `1D-GFmix` (`H0`–`H10`).
* [`fig4_saturation_and_simulations.png`](results/figures/fig4_saturation_and_simulations.png) — Deep-time amino-acid saturation curves & `AliSim` parametric LBA recovery benchmark.
* [`fig5_perturbation_stability_matrix.png`](results/figures/fig5_perturbation_stability_matrix.png) — Mitochondrial placement & branch support across all 35 models and 3-axis perturbations.
* [`fig6_best_phylogeny_cladogram.png`](results/figures/fig6_best_phylogeny_cladogram.png) — Demonstration of the stationary-model trap (`LG+C60+F+G4 PMSF`) splitting *Rickettsiales* by GC%.
* [`fig7_frontier_convergence_divergence.png`](results/figures/fig7_frontier_convergence_divergence.png) — Frontier 1 (`NONREV`), Frontier 2 (`2D-GFmix`), and Frontier 3 (`Zero-Sum Potts DCA`).
* [`fig8_phase2_pressure_tests.png`](results/figures/fig8_phase2_pressure_tests.png) — Cross-track synthesis: 5-model graft surgery (Track A), nuclear-EGT proteome (Track B), and `16S+23S` rRNA (Track C).
* [`fig9_ancestral_thermometer.png`](results/figures/fig9_ancestral_thermometer.png) — Exploratory extant & ML-ASR molecular thermometers (`CvP`, GC-residualized `IVYWREL`, `16S+23S` rRNA GC%).

---

## Citation & Archival DOI

* **Release `v1.0.0` (Zenodo Archive):** [`https://doi.org/10.5281/zenodo.25550937`](https://doi.org/10.5281/zenodo.25550937)
* **All Versions (Zenodo Concept DOI):** [`https://doi.org/10.5281/zenodo.25550936`](https://doi.org/10.5281/zenodo.25550936)
* Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff) (ORCID [`0000-0003-2393-5944`](https://orcid.org/0000-0003-2393-5944)).
