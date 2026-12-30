# Tracing the Bacterial Origin of Mitochondria

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25550936.svg)](https://doi.org/10.5281/zenodo.25550936)

As a fun experience, and following on the spirit of the recent Claude Conjectures release (https://www.anthropic.com/conjectures), I 'conjured up' a transparent, end-to-end reproducible, strictly **CPU-only** maximum-likelihood and Bayesian phylogenomic, statistical-physics, and rare-genomic-change investigation into the bacterial ancestry of the mitochondrion (~1.6–2.0 billion years ago).

Note that while I have worked on mitochondria in the past, and deployed phylogenetic methodologies in some of my previous studies, I cannot speak in detail on some of the ways that models and software packages were deployed here. Because this investigation was executed agentically (with Antigravity, Google DeepMind) under my scientific direction and iterative critique, **not every script, model deployment, workflow step, or intermediate outcome was manually verified by human eyes**—quality control relied primarily on automated programmatic consistency gates, firewalled clean-room re-execution, and independent read-only AI review subagents rather than line-by-line human inspection. This is **exploratory, proof-of-principle work testing the limits of agentic approaches when exploring interesting questions and surveying the literature**, and it has not undergone formal peer review. That said, I do not have reason to doubt, currently, the correctness of the conclusions and workflows.

* **Read Online (Live Interactive Website):** **[`https://cory-d.github.io/mito_bacterial_origins_agentic/`](https://cory-d.github.io/mito_bacterial_origins_agentic/)**
* **Interactive Offline HTML Reports (Open Directly in Any Browser):**
  * **[`docs/index.html`](docs/index.html)** — Concise Overview Portal and study graphical abstract
  * **[`docs/general_report.html`](docs/general_report.html)** — Jargon-free General Audience Report (6 bespoke figures, college biology level)
  * **[`docs/technical_report.html`](docs/technical_report.html)** — Full Technical Manuscript (12 specialist figures, 13 tables, and 83 appearance-ordered citations)
  * **[`docs/validation_appendix.html`](docs/validation_appendix.html)** — Validation and Reproducibility Appendix (clean-room audit, SHA-256 provenance, and 6 `SKILL.md` modules)
  * **[`docs/full_compendium.html`](docs/full_compendium.html)** — All-in-One Printable / Full-PDF Compendium combining every report and appendix
* **Markdown Reports:** **[`SUMMARY.md`](SUMMARY.md)** &middot; **[`RESULTS.md`](RESULTS.md)** &middot; **[`docs/AUDIT_AND_LIMITATIONS.md`](docs/AUDIT_AND_LIMITATIONS.md)**
* **91 Programmatically Verified Citations (CrossRef / PubMed):** **[`docs/REFERENCES.md`](docs/REFERENCES.md)**
* **563-Record SHA-256 Cryptographic Data Manifest:** **[`data/DATA_MANIFEST.tsv`](data/DATA_MANIFEST.tsv)** and **[`docs/DATA_SOURCES.md`](docs/DATA_SOURCES.md)**
* *Validation Status:* Full 17-stage firewalled clean-room replication (`cleanroom_v6`, `32h 56m` end-to-end from scratch) is completed and verified for `v3.0.0` (`561/561` bit-identical SHA-256 biological payloads, `18/18` clean-room audit checkpoints passing; see [`docs/validation_appendix.html`](docs/validation_appendix.html)).

![Study At a Glance: Six Independent Lines of Evidence Corroborating a Post-Magnetococcia Origin of Mitochondria](results/figures/splash_overview.png)

---

## Core Conclusion at a Glance

Building on landmark studies by Martijn, Ettema, Muñoz-Gómez, Susko, Roger, and colleagues `[1, 2, 67, 69]`—which dismantled the *Rickettsiales* parasite hypothesis, favored mitochondria as sister to core Alphaproteobacteria to the exclusion of class *Magnetococcia* (`H2`) using `MAM60 + GFmix`, and noted bacterial `Mic60`'s absence in sampled *Magnetococcia*—**this study provides independent, model-free and proteome-scale corroboration of that post-*Magnetococcia* (`H2`) placement** across all 56 GTDB v232 *Magnetococcia* species, orthogonal mitochondrial protein-import/`MPP` machinery (`324` proteomes), nuclear EGT, and zero-sum Potts 3D coevolution:

1. **A two-stage Conserved Signature Indel (CSI) bracket across all 56 GTDB v232 *Magnetococcia* genomes pins the origin to `H2` (immediately post-*Magnetococcia*, sister to all crown Alphaproteobacteria):**
   * **Stage 1 (Pre-*Magnetococcia* stem):** Three deletions (`atp1 −11 aa`, `cob −3 aa`, `atp6 −2 aa`) unite ***Magnetococcia* + Crown Alphaproteobacteria + Mitochondria** (`98.8–100%`) against Beta/Gammaproteobacteria outgroups `[14–17]`.
   * **Stage 2 (Post-*Magnetococcia* stem, `H2`):** Validating `nad11` (Complex I NuoG) and `rps4` (ribosomal uS4) across **all 56 GTDB v232 class *Magnetococcia* species representatives (16 families)** confirms that **100% of complete *Magnetococcia* orthologs retain the ancestral outgroup state** (`52/55` raw = `52/52` complete orthologs retain the `nad11` 8-aa deletion region [`6-aa` core window in `magnetococcia_56_csi_validation.tsv`], after excluding 3 truncated/frameshifted MAG contigs; `0/49` carry the `rps4` `+2-aa YP` or `+1-aa N` insertions), whereas **Mitochondria and Crown Alphaproteobacteria share all derived indels** (`94.7–100%`).
2. **Independent confirmation from bacterial-derived protein-import and processing machinery (`324` cellular proteomes including `103` taxon-disjoint Cohort B proteomes `[61–73]`):**
   * **Second two-step genomic and chromosomal-synteny staircase (`TimA -> α-Mic60`):** `TimA/Tim44` (`PF04280`) is conserved pre-*Magnetococcia* (`33/34` Tier-1 Mag, `17/18` Cohort B holdout, `36/36` Crown Alpha) inside the `mltA–timA–Fe-S` operon (`8/8` Mag, `6/8` Crown Alpha vs. `0/6` outgroup HGTs), whereas authentic `α-Mic60` (`HH-suite3 >= 70% + N-TM` gate) is found in **`0/55` Cohort A and `0/18` Cohort B *Magnetococcia*** (`0/40` and `0/19` outgroups) yet conserved in **`22/36` Cohort A and `17/24` Cohort B Crown Alphaproteobacteria** inside the `hemC/D–α-Mic60–hemY` locus (`8/8`).
   * **Feeder-decontaminated `Core6_Clean` (`84` taxa × `2,702` aa) and strictly marker-disjoint `Core5_NoHsp70` (`0%` overlap with the mtDNA, nuclear metabolic EGT, and rRNA panels):** After verifying `mtHsp70` paralog purity (`369.6`-bit competing-HMM separation; `0/7` in amitochondriate *Monocercomonoides* `[71]`) and quarantining 4 co-culture bacterial symbiont transcripts (*Anaeramoeba ignava* `YidC`/`GrpE`/`DnaK`, *Nutomonas longa* `DnaK`), `Core6_Clean` recovers **exact `H2`** under unconstrained `LG+C60` PMSF (`99.9/100`), `Dayhoff-6` (`93.9/95`), 2-chain `PhyloBayes CAT-GTR` (`PP = 1.00`), `6/6` leave-one-gene-out jackknifes, and harmonized `H1`–`H8` AU tests (`H2` #1 ML, `p_AU = 1.000`; `H1` `p = 0.0041`, `H3` `p = 0.0089`). Strictly marker-disjoint `Core5_NoHsp70` likewise ranks `H2` #1 (`p_AU = 1.000`) while rejecting `H1`, `H4_Rickettsiales` (`p = 0.0478`), `H5`, `H6`, and `H7`.
   * **Matrix Processing Peptidase (`MPP`, `M16AB`, `0/31` Archaea) and Disjoint Cohort B (`103` proteomes):** All `66/66` mitochondrial `MPPα/β` sequences unite exclusively with Crown Alphaproteobacteria (`96.3/97`), excluding all `20/20` *Magnetococcia* (`0/20` inside), and every protein-import and processing endpoint replicates out-of-sample on `103` base-genus-disjoint Cohort B proteomes (disjoint `Core6` retains `H2` at `p_AU = 0.568` and rejects `H4/H6/H7` at `p < 0.05`).
3. **Refuting wholesale secondary gene loss in *Magnetococcia* via 7 multi-complex OXPHOS innovations, 4 aerobic secondary-loss controls, and an oxygen-driven vitamin B₁₂ ecological switch (`16` official EBI Pfam-A HMMs + `11` single-gene `IQ-TREE 3` PMSF `LG+C20+F+G4` trees across `324` Cohort A/B proteomes `[79–91]`):**
   * **Class I (7 Post-*Magnetococcia* OXPHOS Innovations, complementing `α-Mic60`):** `NDUFS1` C-term, `NDUFA12`, `NDUFS4` (CI), `ATP12` (CV), `HIGD1A` (CIII–IV), `COQ9` (CoQ₁₀), and `SDHAF4` (CII) are found in **`0/55` *Magnetococcia*, `0/31` Archaea, and `0/1` *Monocercomonoides***—with 5/7 strictly **`0/59` bacterial outgroups** and 2/7 at `1/59`—versus `71–100%` in Crown Alphaproteobacteria (`p <= 2.3 × 10⁻⁶` in disjoint Cohort B) and `17–31` major eukaryotic phyla and supergroup lineages (`10/11` single-gene trees confirmed Crown Alpha + Mito; `0/11` Non-Alpha HGT).
   * **Class II (4 Aerobic Secondary-Loss Controls):** `COX2_TM`, `COX11`, `SURF1`, and `SDHC` show what genuine loss in microaerophilic *Magnetococcia* looks like (`0/34` Tier-1 Mag vs. `79–100%` Crown Alpha, YET **`10–55%` across bacterial outgroup phyla**).
   * **Class III (Bacterial Ecological Switch):** Ancestral anaerobic B₁₂ (`CbiG_mid`: `35/55 = 63.6%` Mag A, `12/18 = 66.7%` Mag B, `13/59` outgroups) is lost on the `H2` stem (`1/36` Alpha A, `0/24` Alpha B) and replaced by switching to aerobic B₁₂ (`CobT`/`CobS_N`) and gaining F₁-ATPase inhibitor `ζ` and `GcrA` (`0/55` Mag, `0–1/59` Out → `69–92%` Crown Alpha).
4. **Full consistency with prior work excluding modern crown orders across mtDNA, nuclear metabolic EGT, and rRNA, plus an internal GC-neutral diagnostic control:** Across the **mtDNA proteome** (38 mtDNA proteins, `10,955 aa`, anchored on 7 jakobid protists `[7]`), **nuclear-encoded metabolic EGT proteome** (15 nuclear-encoded soluble EGT proteins, `6,325 aa`, zero mtDNA overlap `[11, 53]`, ranking `H2` #1), and **mitochondrial `16S + 23S` rRNA DNA** (`3,549 nt`), our expanded GTDB v232 dataset confirms prior exclusions `[1, 2]` of monophyletic *Rickettsiales* (`H4`), *Pelagibacterales* (`H5`), *HIMB59* (`H6`), *Holosporales* (`H7`), *Rhodospirillales* (`H9`), and *Iodidimonas* (`H8` `[4]`). On the mtDNA proteome, `86.2%` of taxa fail $\chi^2$ stationarity ($p < 0.001$) `[21]`: stationary models (`LG+F+G4`, `LG+C60`, `ELM+C60`) **split *Rickettsiales* in half by GC content**—pairing mitochondria only with AT-rich *Rickettsiales* (`30–35%` GC) while pushing newly cataloged GC-neutral *Rickettsiales* (`51.8%` GC) as sister to *Acetobacterales* (`Fig. 3`)—whereas isolating the 25 water-soluble mtDNA genes (`G02_soluble`) shifts unconstrained `LG+C20` PMSF directly to `H2` (`89.0%` SH-aLRT). Even Bayesian `PhyloBayes-MPI CAT-GTR+G4` `[56]` (which unites Mitochondria + Crown Alpha at `PP = 1.00` and separates mitochondria from *Rickettsiales* at `Non-Rick PP = 0.84` in primary chains and recovers direct `H2` at `PP = 0.52` in clean-room chains) fails posterior predictive compositional homogeneity (`Z = +32.78`).
5. **Pure 2-body residue coevolution (`Zero-Sum Potts DCA`):** Projecting bacterial multi-subunit Potts couplings into the 20-state zero-sum gauge `[35, 36]` removes all 1-site AT/GC bias mathematically; jakobid mitochondria preserve strong bacterial 2-body epistasis (`Z = +71.6` to `+108.2`), and AT-rich parasites (*Rickettsiales*, *Pelagibacterales*, *Holosporales*, *Rs-D84*) drop well below free-living crown Alphaproteobacteria.

---

## Repository Architecture

```text
.
├── SUMMARY.md                       # Narrative claim-evidence-limitations-provenance report
├── RESULTS.md                       # Full quantitative tables across all genomic compartments
├── README.md                        # Repository landing page and quickstart
├── CITATION.cff                     # GitHub / Zenodo citation metadata
├── .zenodo.json                     # Zenodo DOI archive metadata descriptor
├── LICENSE                          # MIT License
├── environment.yml                  # Cross-platform conda-forge + bioconda specification
├── environment.lock.yml             # Exact audited package versions (IQ-TREE 3.1.4, etc.)
├── run_pipeline.sh                  # Complete 17-stage CPU-only pipeline (configurable threads/RAM)
├── config/
│   └── config.yaml                  # Configurable CPU/RAM settings, GTDB taxon quotas, 39 core markers, seeds
├── docs/
│   ├── index.html                   # Concise offline Overview Portal + splash graphical abstract
│   ├── general_report.html          # Standalone offline General Audience Report (6 bespoke figures)
│   ├── technical_report.html        # Standalone offline Full Technical Manuscript (12 figures)
│   ├── validation_appendix.html     # Standalone Validation, SHA-256, and 6-Skill Appendix
│   ├── full_compendium.html         # All-in-One Printable / Full-PDF Compendium
│   ├── AUDIT_AND_LIMITATIONS.md     # Software/data/figure audit log and methodological caveats
│   ├── DATA_SOURCES.md              # Primary repositories, timestamps, and verification instructions
│   ├── METHODOLOGY.md               # Theoretical pitfalls and multi-compartment experimental design
│   └── REFERENCES.md                # 91 CrossRef/PubMed-verified citations with DOIs/URLs
├── skills/                          # Reusable modular protocols for researchers and AI agents
│   ├── deep-time-phylogenomics-qc/SKILL.md
│   ├── nonstationary-gfmix-and-2dgfmix/SKILL.md
│   ├── zero-sum-potts-epistasis/SKILL.md
│   ├── conserved-signature-indel-bracket/SKILL.md
│   ├── orthogonal-protein-import-h2-validation/SKILL.md
│   └── oxphos-innovation-and-loss-control-validation/SKILL.md
├── scripts/
│   ├── resource_guard.py            # Configurable CPU thread/nice and RLIMIT_AS memory guardrails
│   ├── 00_verify_data_manifest.py   # Generate or verify 563 SHA-256 dataset digests
│   ├── 01_select_taxa.py            # Balanced GTDB v232 sampling (51 Alpha orders) + 23 mtDNAs
│   ├── 02_fetch_proteomes.py        # NCBI Datasets CLI + Prodigal v2.6.3 MAG translation
│   ├── 03_extract_align_qc.py       # 2-round competitive HMMER3, MAFFT L-INS-i, ML MAD QC, BMGE
│   ├── 04_diagnostics_and_bias.py   # GARP/FYMINK, RCFV, chi2, AA-PCA, site-stripping, recoding
│   ├── 05_phylogenomic_inference.py # Flagship ML trees (LG, iter-PMSF C60, ELM+C60, GHOST, ClipKIT)
│   ├── 05b_robustness_suite.py      # 29-run 3-axis robustness suite (gene sets, clades, taxa)
│   ├── 06_hypothesis_tests_gfmix.py # Constrained H1-H10 AU tests (C60, GHOST) + 1D-GFmix
│   ├── 07_simulation_and_rgc.py     # Saturation curves, AliSim simulations, CSI scan, synteny
│   ├── 08_plot_trees_and_summary.py # 35-run stability matrix and stationary-trap phylogram
│   ├── 09_frontier_methods.py       # NONREV Rootstrap, 2D-GFmix (GC x Hydro), Zero-Sum Potts DCA
│   ├── 10_trackB_nuclear_egt.py     # Nuclear-encoded mitochondrial metabolic EGT proteome
│   ├── 11_trackC_rrna_dna.py        # 16S + 23S rRNA non-coding DNA inference and AU tests
│   ├── 12_model_pressure_tests.py   # Frozen-backbone graft surgery (3 models), ASTRAL-IV, PhyloBayes CAT-GTR + PPS
│   ├── 13_ancestral_thermometer.py  # Archived exploratory v1 script (excluded from published reports)
│   ├── 14_validate_magnetococcia_csis.py # Whole-class CSI validation across all 56 Magnetococcia
│   ├── 14b_trackD_protein_import_h2_validation.py # Protein-import synteny, Core6/5, MPP, and Cohort B
│   ├── 14c_h2_oxphos_and_ecology_validation.py # Multi-complex OXPHOS, loss controls, B12 switch, 11 ML trees
│   ├── 15_generate_hero_csi_figure.py    # Unified figure studio (fig1-13, gen_fig1-6, and splash)
│   ├── 16_compare_cleanroom_v1_v2.py     # Independent 4-tier clean-room replication comparator
│   ├── 17_build_html_reports.py          # Build all 5 self-contained offline HTML/PDF reports
│   └── 18_programmatic_consistency_audit.py # Zero-tolerance programmatic audit gate
├── data/
│   ├── DATA_MANIFEST.tsv            # 563 SHA-256 digests, byte sizes, URLs, and UTC timestamps
│   ├── selected_prokaryotes.tsv     # 107 core GTDB v232 accessions and CheckM2 metrics
│   ├── selected_mitochondria.tsv    # 23 slow-evolving eukaryotic mtDNA RefSeq accessions
│   ├── trackD_cohort_a_taxa.tsv     # 221 Cohort A cellular proteomes (protein-import and OXPHOS panel)
│   └── trackD_cohort_b_taxa.tsv     # 103 disjoint Cohort B proteomes (replication panel)
└── results/
    ├── figures/                     # 19 published figures (12 specialist, 6 general-audience, 1 splash)
    ├── qc/                          # Marker QC, synteny, and all-56 Magnetococcia CSI slices
    ├── diagnostics/                 # Compositional stats, site chi2 scores, and saturation
    ├── trees/                       # Flagship Newick treefiles and 35-run comparison table
    ├── hypothesis_tests/            # Stationary AU, GHOST AU, and 1D-GFmix tables
    ├── frontier/                    # Outgroup-free NONREV, 2D-GFmix, and Zero-Sum Potts tables
    ├── trackB_nuclear_egt/          # Nuclear-EGT origin QC, models, and GFmix/AU results
    ├── trackC_rrna_dna/             # 16S+23S rRNA GC stats, models, and AU results
    ├── trackD_protein_import/       # Protein-import validation: TimA/Mic60 synteny, Core6/5, MPP, Cohort B
    ├── h2_oxphos_ecology/           # Multi-complex OXPHOS innovations, loss controls, B12 switch, 11 ML trees
    ├── pressure_tests/              # Graft surgery (3 models), ASTRAL-IV, and PhyloBayes CAT-GTR+PPS
    └── thermometer/                 # Archived exploratory v1 outputs (excluded from published reports)
```

---

## Independent Replication Quickstart

Raw multi-hundred-MB genome archives are **not** stored in Git; `./run_pipeline.sh` fetches them directly from pinned GTDB v232, NCBI Datasets/RefSeq, and UniProt endpoints and verifies SHA-256 checksums against [`data/DATA_MANIFEST.tsv`](data/DATA_MANIFEST.tsv). By default, [`config/config.yaml`](config/config.yaml) uses the modest workstation ceiling (`max_cpus: 10`, `max_ram_gb: 24`; peak actual usage ~10–14 GiB) employed in our primary and clean-room validation runs, and you may freely lower or raise these settings for laptops or larger multi-core servers without altering biological conclusions:

```bash
# 1. Create the exact locked CPU-only Conda environment (bypasses Anaconda defaults ToS)
conda create -y -n mito_origin --override-channels -c conda-forge -c bioconda \
  $(awk '/^dependencies:/{f=1;next} f && /^  - /{sub(/^  - /,""); print}' environment.lock.yml)
conda activate mito_origin

# 2. Clone and compile GFmix C engine (handled automatically by run_pipeline.sh if absent)
git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
(cd tools/gfmix && git checkout aafc235 && make CC="${CC:-gcc}" CFLAGS="-O3")

# 3. Execute the full 17-stage pipeline (adjust compute.max_cpus / max_ram_gb in config/config.yaml if desired)
./run_pipeline.sh config/config.yaml

# 4. Verify SHA-256 integrity of all 563 tracked manifest records
python3 scripts/00_verify_data_manifest.py --verify
```

---

## Verified Figures Gallery

* [`fig10_two_stage_csi_bracket.png`](results/figures/fig10_two_stage_csi_bracket.png) — **Hero Overview:** Two-stage CSI bracket cladogram, frequencies across all 56 *Magnetococcia*, and `nad11`/`rps4` sequence alignments.
* [`fig11_trackD_import_synteny_and_core6.png`](results/figures/fig11_trackD_import_synteny_and_core6.png) — **Protein-Import Validation Part 1:** Two-step `TimA -> α-Mic60` chromosomal-synteny staircase and `Core6_Clean`/`Core5_NoHsp70` harmonized `H1`–`H8` AU tests.
* [`fig12_trackD_mpp_and_cohort_b.png`](results/figures/fig12_trackD_mpp_and_cohort_b.png) — **Protein-Import Validation Part 2:** `MPP` (`M16AB`) exclusion of all 20/20 *Magnetococcia*, `mtHsp70` paralog purity, and 103-proteome disjoint Cohort B replication.
* [`fig13_h2_oxphos_and_ecology_validation.png`](results/figures/fig13_h2_oxphos_and_ecology_validation.png) — **Multi-Complex OXPHOS Innovations, Secondary-Loss Controls, and B₁₂ Switch:** 16-marker Cohort A and B prevalence heatmap plus 11 single-gene `IQ-TREE 3` PMSF `LG+C20+F+G4` trees.
* [`fig1_compositional_landscape.png`](results/figures/fig1_compositional_landscape.png) — Amino-acid PCA and lineage-specific `GARP/FYMINK` compositional bias.
* [`fig2_gene_biophysics_and_qc.png`](results/figures/fig2_gene_biophysics_and_qc.png) — Per-gene compositional divergence across soluble vs. transmembrane compartments.
* [`fig3_hypothesis_tests_stationary_vs_gfmix.png`](results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png) — Stationary `LG+C60+F+G4` AU tests vs. non-stationary `1D-GFmix` (`H0`–`H10`).
* [`fig4_saturation_and_simulations.png`](results/figures/fig4_saturation_and_simulations.png) — Deep-time amino-acid saturation curves and `AliSim` parametric LBA recovery benchmark.
* [`fig5_perturbation_stability_matrix.png`](results/figures/fig5_perturbation_stability_matrix.png) — Mitochondrial placement and branch support across all 35 models and 3-axis perturbations.
* [`fig6_best_phylogeny_cladogram.png`](results/figures/fig6_best_phylogeny_cladogram.png) — Demonstration of the stationary-model trap (`LG+C60+F+G4 PMSF`) splitting *Rickettsiales* by GC%.
* [`fig7_frontier_convergence_divergence.png`](results/figures/fig7_frontier_convergence_divergence.png) — Frontier 1 (`NONREV`), Frontier 2 (`2D-GFmix`), and Frontier 3 (`Zero-Sum Potts DCA`).
* [`fig8_phase2_pressure_tests.png`](results/figures/fig8_phase2_pressure_tests.png) — Cross-compartment synthesis: 5-model mtDNA graft surgery, nuclear-encoded metabolic EGT proteome, and `16S+23S` rRNA.

---

## Citation and Archival DOI

* **All Versions (Zenodo Concept DOI — always resolves to the latest archived release):** [`https://doi.org/10.5281/zenodo.25550936`](https://doi.org/10.5281/zenodo.25550936)
* **Tagged GitHub Releases (`v1.0.0`, `v2.0.0`, `v3.0.0`):** [`https://github.com/Cory-D/mito_bacterial_origins_agentic/releases`](https://github.com/Cory-D/mito_bacterial_origins_agentic/releases)
* Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff) (ORCID [`0000-0003-2393-5944`](https://orcid.org/0000-0003-2393-5944)).
