# Investigating the Bacterial Origin of Mitochondria

A transparent, reproducible, **CPU-only** phylogenomic and statistical-physics investigation into the bacterial ancestry of the mitochondrion (~1.6–2.0 billion years ago), built using **GTDB v232** (April 2026) and **23 slow-evolving eukaryotic mitochondrial genomes** (anchored on 7 Jakobid protists).

Designed to be readable by both **evolutionary genomics experts** and **generalists**, this repository treats mitochondrial placement not as a single-tree inference problem, but as a **systematic-error falsification experiment** testing where classical, non-stationary, heterotachous, outgroup-free, rare-genomic-change, and epistatic-coevolution methods **converge** or **diverge**.

---

## Executive Summary of Key Findings

1. **Severe Compositional Non-Stationarity Underlies Classic *Rickettsiales* Placement:**
   * **86.2% of taxa (112/130)** fail $\chi^2$ amino-acid stationarity ($p < 0.001$). Non-Jakobid mitochondria (`GARP/FYMINK = 0.528`) and Jakobid mitochondria (`0.689`) converge sharply with AT-rich *Pelagibacterales*/*HIMB59* (`0.697`) and *Rickettsiales* (`0.781`), far from GC-rich *Magnetococcia* (`1.038`), *Iodidimonas* (`1.070`), and free-living Alphaproteobacteria (`1.079`).
   * Stationary full-matrix models (`LG+F+G4`, iterative `LG+C60+F+G4` PMSF, `ELM+C60+G4` PMSF, `ClipKIT`) all group Mitochondria with **only the 5 AT-rich *Rickettsiales*** (30–35% GC) at 95–100% support—while splitting out the 1 GC-neutral *Rickettsiales* (`GCA_035765535.1`, 51.8% GC) into GC-rich Alphaproteobacteria.
2. **Four Independent Lines of Evidence Break *Rickettsiales* and Point Outside Crown Orders:**
   * **Biophysical Partitioning (`G02_soluble` vs. `G03_transmembrane`):** Excluding the 13 hydrophobic transmembrane OXPHOS subunits causes the **25-gene soluble proteome (7,257 aa)** to jump completely out of *Rickettsiales* to become **sister to ALL crown Alphaproteobacteria (post-*Magnetococcia*, 89.0% SH-aLRT)**.
   * **Heterotachy (`GHOST LG+FO*H4`):** Accounting for endosymbiosis-induced site-rate shifts collapses *Rickettsiales* support entirely (unresolved 45.1% SH-aLRT next to `Rs-D84`; mitochondrial stem length halves from `0.746 → 0.327`).
   * **Constrained Hypothesis Testing (`LG+C60+F+G4`, `GHOST`, `1D-GFmix`, `2D-GFmix`):** Across all 10 explicit biological hypotheses (`H1`–`H10`), **Stem-Alphaproteobacteria (`H1`: sister to all Alphaproteobacteria + *Magnetococcia*)** and **Post-*Magnetococcia* (`H2`: sister to all crown Alphaproteobacteria)** rank **#1 and #2 across every single framework**, beating monophyletic *Rickettsiales* (`H4`) by **+930 lnL in `GFmix`** and beating *Iodidimonas* (`H8`, Geiger et al. 2023) by **+1,397 lnL (dead last)**.
   * **Conserved Signature Indels (CSIs):** Two clean, discrete indels (`nad11` 8-aa deletion; `rps4` 2-aa insertion) are shared by **Mitochondria + ALL crown Alphaproteobacteria** (95–100%) to the exclusion of **both *Magnetococcia* and Outgroups** (0–7%), providing an orthogonal non-Markov synapomorphy for `H2` (post-*Magnetococcia*).
3. **Zero-Sum Potts Direct Coupling Analysis (Frontier 3):**
   * Jakobid mitochondria retain massive 2-body bacterial epistasis (`Z = +108.2` Complex I; `Z = +104.6` OXPHOS CII–CV; `Z = +71.6` Ribosome).
   * Once 1-site AT/GC composition is mathematically projected out via zero-sum gauge, **AT-rich *Rickettsiales*, *Pelagibacterales*, *Holosporales*, and *Rs-D84* drop to the bottom of Alphaproteobacteria in epistatic compatibility**, whereas free-living, non-streamlined Alphaproteobacteria (including *Dongiales*, *Kiloniellales*, *Iodidimonas*, *Geminicoccales*, *Azospirillales*, *Minwuiales*) and *Magnetococcia* (highest excess 2-body conservation) best preserve the ancestral bacterial coevolutionary network.

See [`RESULTS.md`](RESULTS.md) for full quantitative tables, statistical tests, and visual figures.

---

## Repository Structure

```
.
├── README.md                     # Project overview & quickstart
├── RESULTS.md                    # Complete empirical synthesis & convergence/divergence analysis
├── environment.yml               # Reproducible conda-forge + bioconda CPU environment
├── run_pipeline.sh               # Master end-to-end pipeline script (<=10 CPUs, nice -n 10)
├── config/
│   └── config.yaml               # Central parameters (CPU cap, taxon quotas, 39 core markers, QC)
├── docs/
│   ├── METHODOLOGY.md            # Deep-time phylogenetic pitfalls & experimental controls
│   ├── DATA_SOURCES.md           # GTDB v232, NCBI RefSeq Organelles & external MAG repositories
│   └── REFERENCES.md             # 33 verified citations with DOIs
├── scripts/
│   ├── 01_select_taxa.py         # Balanced GTDB v232 sampling (51 Alpha orders) + 23 slow mtDNAs
│   ├── 02_fetch_proteomes.py     # NCBI Datasets CLI + Prodigal fallback for unannotated MAGs
│   ├── 03_extract_align_qc.py    # 2-round competitive HMMER3, MAFFT L-INS-i, ML QC, BMGE/ClipKIT
│   ├── 04_diagnostics_and_bias.py# GARP/FYMINK, RCFV, chi2, AA-PCA, site-stripping, SR4/Dayhoff-6
│   ├── 05_phylogenomic_inference.py # Flagship models (LG, iter-PMSF C60, ELM+C60, GHOST, ClipKIT)
│   ├── 05b_robustness_suite.py   # 29-run 3-axis robustness suite (gene sets, clades, organisms)
│   ├── 06_hypothesis_tests_gfmix.py # Constrained H1–H10 AU tests (C60, GHOST) + 1D-GFmix
│   ├── 07_simulation_and_rgc.py  # Saturation curves, AliSim simulations, CSI scan, Jakobid synteny
│   ├── 08_plot_trees_and_summary.py # Perturbation stability matrix & color-coded phylogram
│   └── 09_frontier_methods.py    # Frontier 1 (NONREV+Rootstrap), 2 (2D-GFmix), 3 (Zero-Sum Potts)
├── data/                         # Taxon manifests, cleaned alignments, and trimmed supermatrices
├── results/
│   ├── qc/                       # Download status, marker QC, occupancy, CSIs, Jakobid synteny
│   ├── diagnostics/              # Per-taxon/gene/site bias tables & saturation statistics
│   ├── trees/                    # Flagship ML trees & master 35-tree comparison table
│   ├── perturbation/             # 29-run 3-axis robustness trees
│   ├── hypothesis_tests/         # Constrained H1–H10 trees, AU tests, GFmix likelihoods
│   ├── simulations/              # AliSim parametric simulation recovery benchmark
│   ├── frontier/                 # Frontier 1–3 outputs (NONREV, 2D-GFmix, Potts DCA)
│   └── figures/                  # Publication-ready figures (fig1–fig7)
└── tools/gfmix/                  # Official TheBrownLab/gfmix source & compiled C binaries
```

---

## Quickstart (Reproducing From Scratch)

```bash
# 1. Create the CPU-only Conda environment (conda-forge + bioconda only)
conda env create -f environment.yml
conda activate mito_origin

# 2. Adjust CPU cap if desired in config/config.yaml (defaults to max_cpus: 10)
# 3. Run the entire 9-stage pipeline (downloads GTDB v232 + NCBI proteomes automatically)
./run_pipeline.sh config/config.yaml
```

All scripts are modular, idempotent (caching completed trees and downloads), and documented with CLI `--help` flags so individual stages can be inspected or re-run independently.

---

## Key Figures

* [`results/figures/fig1_compositional_landscape.png`](results/figures/fig1_compositional_landscape.png) — Amino-acid composition PCA & GARP/FYMINK shift across clades.
* [`results/figures/fig2_gene_biophysics_and_qc.png`](results/figures/fig2_gene_biophysics_and_qc.png) — Per-gene compositional divergence across soluble vs. transmembrane compartments.
* [`results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png`](results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png) — Stationary `LG+C60+F+G4` AU tests vs. Non-stationary `GFmix` across `H0`–`H10`.
* [`results/figures/fig4_saturation_and_simulations.png`](results/figures/fig4_saturation_and_simulations.png) — Deep-time amino-acid saturation curves & `AliSim` parametric recovery benchmark.
* [`results/figures/fig5_perturbation_stability_matrix.png`](results/figures/fig5_perturbation_stability_matrix.png) — Mitochondrial placement stability across all 35 models & 3-axis robustness tests.
* [`results/figures/fig6_best_phylogeny_cladogram.png`](results/figures/fig6_best_phylogeny_cladogram.png) — Color-coded GTDB v232 Pseudomonadota + Mitochondria phylogram (`LG+C60+F+G4` PMSF).
* [`results/figures/fig7_frontier_convergence_divergence.png`](results/figures/fig7_frontier_convergence_divergence.png) — Synthesis of Frontier Methods 1 (`NONREV`), 2 (`2D-GFmix`), and 3 (`Zero-Sum Potts DCA`).

---

## Citation & Provenance

If you reuse these scripts or results, please cite the primary datasets and software listed in [`docs/REFERENCES.md`](docs/REFERENCES.md), especially **GTDB** (Parks et al. 2022, v232), **IQ-TREE 3** (Wong et al. 2026), **GFmix** (Muñoz-Gómez, Susko & Roger 2022), and the foundational mitochondrial phylogenomics studies (Burger et al. 2013; Martijn et al. 2018; Fan et al. 2020; Geiger et al. 2023).
