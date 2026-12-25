# Comprehensive Technical Audit, Verification Log, and Methodological Limitations

*Audit Date:* `2026-12-24T07:30:00Z`  
*Scope:* End-to-end verification of all 16 pipeline stages (`00`–`18`, including `14b_trackD_protein_import_h2_validation.py`), compiled C binaries, Conda environment lockfile, 547 SHA-256-verified primary genomic/HMM/GFF3 files, 73 CrossRef/PubMed-verified references, 19 programmatic figures, 5 reusable `SKILL.md` modules, and statistical conclusions.

---

## 1. Software and Compute Environment Audit

All analyses run **strictly on CPUs** (`<= 10` threads, `nice -n 10`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`) under a hard **24 GiB virtual address-space cap** (`RLIMIT_AS` via [`scripts/resource_guard.py`](../scripts/resource_guard.py) and `iqtree3 -mem 20G`) so a standard 32–64 GiB Linux/macOS workstation can reproduce every step without GPU hardware or out-of-memory instability.

| Software / Package | Audited Exact Version | Role in Pipeline | Verification Status |
| :--- | :--- | :--- | :--- |
| **Python** | `3.11.18` (CPython) | Orchestration, diagnostics, 2D-GFmix tilting, Zero-Sum Potts DCA, CSI scanner | Locked in [`environment.lock.yml`](../environment.lock.yml) |
| **IQ-TREE 3** | `3.1.4` (Linux x86_64, Sep 29 2026) | `LG+C60`, `ELM+C60`, `Q.pfam+C60+F+R6`, `EX_EHO`, `GHOST`, `NONREV`/Rootstrap, `AliSim`, `AU` tests, `-asr` | Verified `[54, 55]` |
| **GFmix (C + R engine)** | Git commit `aafc235` (`gcc -O3`, R `4.5.3`) | Non-stationary `1D-GFmix` and `2D-GFmix` Felsenstein mixture likelihood (`alpha_est_mix_rt`, `treecns`, `rert`) | Compiled and verified `[1, 60]` |
| **PhyloBayes-MPI** | `1.9` (`OpenMPI 4.1.6`, `pb_mpi`, `readpb_mpi`) | Infinite-mixture Bayesian `CAT-GTR+G4` MCMC (2 chains × 5 MPI ranks) + Posterior Predictive Simulations (`-comp`, `-div`) | Verified `[56]` |
| **ASTER / ASTRAL-IV** | `v1.25.4.8` (with integrated CASTLES-2) | Quartet-based multi-gene species-tree summary on mtDNA (38 genes) and nuclear metabolic EGT (15–17 genes) | Verified `[57]` |
| **MAFFT** | `v7.526` (`--localpair --maxiterate 1000`) | High-accuracy L-INS-i iterative multiple sequence alignment | Verified `[58]` |
| **HMMER** | `3.4` (Aug 2023) | Competitive two-round `hmmbuild` / `hmmsearch` / `phmmer` ortholog extraction | Verified `[59]` |
| **HH-suite3** | `3.3.0` (`hhmake`, `hhalign`) | Exhaustive C-terminal mitofilin profile-profile remote homology audit (`α-Mic60`) in the protein-import panel | Verified `[73]` |
| **BMGE** / **ClipKIT** | `1.12` (`BLOSUM30`) / `2.17.0` (`smart-gap`) | Entropy-based block trimming vs. parsimony-informative site retention | Verified `[60]` |
| **Prodigal** | `v2.6.3` | Deterministic bacterial ORF translation for unannotated GTDB MAGs | Verified `[60]` |
| **Barrnap** | `1.10.5` (conda build `1.10.6`) | Hidden-Markov `16S` and `23S` rRNA coordinate and sequence extraction | Verified `[60]` |

---

## 2. Dataset and Cryptographic SHA-256 Audit

Every primary archive, Pfam HMM, GFF3 annotation, and extracted proteome/GenBank record on disk (`~1.84 GB` across `547` files) was hashed with SHA-256 and verified (`547/547` bit-exact matches, `0` corrupt or missing files) via [`scripts/00_verify_data_manifest.py`](../scripts/00_verify_data_manifest.py):

* **Primary bundles (`4` records, `539.3 MB`):** `data/gtdb/bac120_metadata.tsv.gz` (GTDB v232), `data/genomes/downloads/prok_genomes.zip` (107 core bacteria), `data/mag56_csi_validation/mag56.zip` (all 56 class *Magnetococcia* species reps), and `data/trackB_nuclear_egt/human_20_seeds.faa`.
* **23 RefSeq mitochondrial GenBank records (`3.29 MB`):** `7` jakobids + `16` slow-evolving eukaryotes across major supergroups (`data/mitochondria/genbank/*.gbk`).
* **12 Plastid-free UniProt Reference Proteomes (`239.9 MB`):** `UP000005640` (*Homo sapiens*) through `UP000011083` (*Acanthamoeba castellanii*) (`data/trackB_nuclear_egt/euk_proteomes/*.faa`).
* **107 Core GTDB v232 bacterial proteomes (`132.3 MB`):** `data/genomes/proteomes/*.faa`.
* **62 All-*Magnetococcia* + Distant-Phyla CSI proteomes (`93.4 MB`):** `data/mag56_csi_validation/proteomes/*.faa` across all 16 GTDB *Magnetococcia* families + 6 non-Pseudomonadota phyla.
* **339 Protein-import and processing validation files (`838.5 MB`):** `221` Cohort A cellular proteomes, `85` unique taxon-disjoint Cohort B proteomes (`103` total with 18 holdout Tier-1 *Magnetococcia*), `11` official InterPro/Pfam HMMs and `PF09731` seed, and `22` NCBI GFF3 chromosomal annotations (`data/trackD_protein_import/`).

---

## 3. Discrepancies Caught and Fixed During This Audit

To ensure zero gap between scripts, tables, figures, and prose, the following issues were caught and resolved during this audit:

1. **Deterministic regeneration of all post-*Magnetococcia* CSIs (`scripts/14_validate_magnetococcia_csis.py`):** The initial automated loop in `14_validate_magnetococcia_csis.py` required `>=2 aa` length and `<15%` gaps in the 3 immediately adjacent columns, which caused `rps4` (`+2 aa YP` flanked by single-species mitochondrial loop insertions, and `+1 aa N` of length 1) to require post-hoc inspection. Updating `14_validate_magnetococcia_csis.py` to scan 1–20 aa synapomorphic windows (`>=85%` polarity concordance) anchored on nearest `>=50%`-occupancy conserved blocks now deterministically outputs **all 5 post-*Magnetococcia* synapomorphies** (`nad11` cols `1093`, `1373–1378`, `1726`; `rps4` cols `366` and `1254–1255`) in a single run.
2. **Pipeline completeness (`run_pipeline.sh`) and stray artifacts:** Updated [`run_pipeline.sh`](../run_pipeline.sh) to the complete **16-stage end-to-end pipeline** (`01`–`15` including protein-import validation `14b`, strictly `<=10` CPUs), removed unused `trimal` from `environment.yml`, exported exact versions to `environment.lock.yml` (stripping `- defaults` to avoid Conda ToS errors), and deleted stray `barrnap.bed`.
3. **Visual Figure Audit Fixes (`fig2`, `fig3`, `fig5`, `fig6`, `fig7`, `fig9`, `fig10`, `fig11`, `fig12`, `gen_fig5`, `splash_overview`):**
   * **`fig5_perturbation_stability_matrix.png`:** Previously plotted `UFBoot` only, leaving 31 of 35 perturbation bars with zero visible width (`UFBoot=NA` on fast PMSF runs). Fixed in [`scripts/08_plot_trees_and_summary.py`](../scripts/08_plot_trees_and_summary.py) to plot `UFBoot` where computed and `SH-aLRT` across all PMSF runs so all 35 bars are rendered clearly.
   * **`fig6_best_phylogeny_cladogram.png`:** Retitled explicitly as the *Stationary-Model Compositional Trap (`LG+C60+F+G4 PMSF`)* so generalist readers do not confuse the split-*Rickettsiales* AT-artifact tree with our final `H2` conclusion.
   * **`fig2`, `fig3`, `fig7`, `fig9`:** Eliminated label/axis collisions (`p-AU=4.9e-44` on `H8` in `fig3`, crowded top-right GC-rich clade names in `fig7`, and legend-over-bar overlap in `fig9` Panel A).
   * **`fig10`, `fig11`, `fig12`, `gen_fig5`, `splash_overview`:** Created and visually verified all overview, CSI-bracket, and protein-import/processing figures via direct image inspection to ensure zero overlapping labels or clipped margins.
4. **CrossRef and PubMed Verification of All 73 Citations (`docs/REFERENCES.md`):** Every single DOI (`71/73`) was verified live against `api.crossref.org/works/<DOI>` and non-DOI entries against NCBI PubMed (`PMID: 15011142` for Farias and Bonato 2003) and GitHub (`GFmix`, `Barrnap`).

---

## 4. Unvarnished Methodological Limitations and Nuances

Every researcher building on these results should keep seven explicit methodological nuances in view:

1. **Fixed-Topology `GFmix` vs. Full Non-Stationary Tree Search:** Following Muñoz-Gómez et al. (2022) `[1]`, both `1D-GFmix` and our `2D-GFmix` evaluate branch-heterogeneous likelihoods across **candidate topologies (`H0`–`H10`) optimized under constrained `LG+C60+F+G4`**, rather than performing full NNI/SPR tree search under `GFmix`. Consequently, when the *bacterial backbone itself* is frozen to the distorted stationary AT-superclade tree (`H0` / `M2b`) in our Apples-to-Apples Graft Test (`scripts/12_model_pressure_tests.py`), `1D-GFmix` still prefers grafting AT-rich mtDNA onto AT-rich tips (`G4`). True de novo non-stationary tree search remains an important open computational frontier.
2. **Nuclear-EGT Mosaicism (`15` retained markers = `6,325 aa`):** Out of 20 classic MitoCarta 3.0 seeds, single-gene phylogenetic QC properly excluded `atpD` and `clpX` (deep eukaryotic paralogy), `pdhA` (non-alphaproteobacterial HGT `[11, 12]`), and `clpP`/`nuoI` (`<5` clean eukaryotes after MAD pruning). Of the 15 concatenated markers (`115` taxa, `10` eukaryotes), 3 (`iscU`, `nuoE`, `nuoF`) resolve strict single-gene `Alphaproteobacterial_EGT` monophyly on their own, while 12 soluble metabolic/chaperone markers (`dnaK`, `fusA`, `gltA`, `groEL`, `iscS`, `lon`, `lpd`, `mdh`, `pdhB`, `sdhA`, `sucC`, `sucD`) classify as `Mixed_or_Deep_Proteobacterial` on single-gene trees due to limited single-gene resolving power at the deep proteobacterial base `[4, 11]`. While `Q.pfam+C60+F+R6` (`+2,300 lnL` over `LG+C60`), `ASTRAL-IV`, and constrained `H1`–`H9` (`H2` #1) break away from *Rickettsiales*, unconstrained `LG+C60` on the nuclear-EGT panel still shows residual *Rickettsiales* attraction (`83.3%` aLRT).
3. **Potts/DCA Metric Interpretation (`chimeric_potts_coupling_compatibility` vs. `excess_2body_pair_conservation`):**
   * `chimeric_potts_coupling_compatibility` ($\frac{1}{2}[J_{ij}^{\text{ZS}}(m_i, b_j) + J_{ij}^{\text{ZS}}(b_i, m_j)]$) is our primary 2-body metric because the 20×20 zero-sum gauge mathematically strips 1-site amino-acid frequencies; it cleanly demotes AT-rich parasites (*Holosporales*, *Rs-D84*, *Rickettsiales*, *Pelagibacterales*) below free-living crown Alphaproteobacteria and separates all Alphaproteobacteria + *Magnetococcia* above outgroups, though it still reflects bacterial training-set representation (87 crown Alpha vs. 5 *Magnetococcia*) and phylogenetic covariance `[40, 41]`.
   * By contrast, `excess_2body_pair_conservation` ($\mathbb{I}[m_i=b_i \land m_j=b_j] - p_{\text{1-site}}^2$, where *Magnetococcia* ranks #1 at `0.0937` followed by outgroups at `0.068–0.087`) is mathematically sensitive to across-site rate heterogeneity at large divergences ($\mathbb{E}[p_k^2] - \mathbb{E}[p_k]^2 = \text{Var}(p_k) > 0$) and must **not** be treated as a standalone phylogenetic distance.
4. **Bayesian `PhyloBayes-MPI CAT-GTR+G4` Scope and Convergence:** Due to the steep CPU cost of `CAT-GTR`, chains were run on a subsampled balanced core (`38` taxa × `2,500` conserved soluble sites, `600` cycles/chain, `150` burn-in; `bpcomp meandiff = 0.0597`, `maxdiff = 1.0` on a single local bacterial tip rearrangement while mitochondrial exclusion from *Rickettsiales* had `PP = 0.84`). Longer chains (`>5,000` cycles) would tighten local bacterial splits, though posterior predictive tests (`Z = +32.78`) prove `CAT-GTR` remains compositionally misspecified regardless of chain length.
5. **Parametric `AliSim` Simulation Scope (`scripts/07_simulation_and_rgc.py`):** Parametric simulations (`n = 3` replicates each under `H1` and `H4`) were generated under **stationary** `LG+C60+F+G4{0.8}` with the empirical missing-data mask, isolating long-branch + gap-mask attraction (`LG+F+G4` suffered `100%` false stemward pull when `H4` was true, whereas `LG+C60` recovered `H4` `3/3` and `H1` `2/3`) rather than simulating non-stationary GC drift.
6. **ML-ASR Thermostability Bias (`scripts/13_ancestral_thermometer.py`):** Maximum-likelihood ancestral point reconstructions over-represent consensus residues, biasing ancestral `CvP` and `IVYWREL` upward by ~1–3 percentage points `[46]`. Sampling over the full posterior state distribution (or Bayesian `CAT-BP` ASR `[48]`) is required for precision paleothermometry beyond broad regime classification (`~30–50 °C` mesophilic/moderately warm vs. `>75 °C` hyperthermophilic).
7. **Protein-Import Single-Gene Peptidase Scope, Marker Overlap, and Co-Culture Contamination (`scripts/14b_trackD_protein_import_h2_validation.py`):**
   * *Marker overlap disclosure:* Five of the six `Core6` markers (`Sam50/BamA`, `Oxa1/YidC`, `Tim44/TimA`, `Pam18/TimB`, `Mge1/GrpE`), plus `α-Mic60` and `MPP`, have **0% overlap** with the mtDNA, nuclear metabolic EGT, or rRNA datasets; `mtHsp70/DnaK` overlaps 1/20 seeds in the nuclear metabolic EGT panel. Removing `mtHsp70` yields strictly marker-disjoint **`Core5_NoHsp70`** (`2,094 aa`), which independently ranks `H2` #1 (`p_AU = 1.000`) and rejects `H1`, `H4_Rickettsiales` (`p = 0.0478`), `H5`, `H6`, and `H7`.
   * *Co-culture feeder transcripts:* Four bacterial symbiont/feeder transcripts in two Tier-2 anaerobic protists (*Anaeramoeba ignava* `Oxa1`/`Mge1`/`DnaK`, *Nutomonas longa* `DnaK`) caused raw `Core6` to break eukaryotic monophyly and favor `H8_NonAlpha_Outgroup_HGT`; masking solely those 4 sequences (`Core6_Clean`) restores `100/100` eukaryotic monophyly and exact `H2` recovery (`99.9/100` `LG+C60`, `93.9/95` `Dayhoff-6`, `PP = 1.00` `CAT-GTR`, `6/6` leave-one-gene-out `H2 #1`).
   * *Single-gene `MPP` resolution:* The 123-sequence `MPP` (`M16AB`) tree strongly proves *Magnetococcia* exclusion (`0/20` *Magnetococcia* inside the `96.3/97` mitochondrial + Crown Alphaproteobacteria clade) but, as a 362-aa single gene, is paired with multi-gene `Core6`/`Core5`, nuclear metabolic EGT, and mtDNA panels to exclude crown orders like *Rickettsiales*.
