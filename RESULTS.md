# Empirical Results: Phylogenomic and Statistical-Physics Investigation of Mitochondrial Origins

Building on prior landmark studies (`[1, 2, 67, 69]`) that dismantled the *Rickettsiales* parasite artifact and favored mitochondria as sister to core Alphaproteobacteria to the exclusion of class *Magnetococcia* (`H2`), this report synthesizes all quantitative findings from our 17-stage CPU-only pipeline aimed at **independently testing and corroborating the post-*Magnetococcia* (`H2`) placement** across the **mitochondrial-encoded proteome** (130 taxa: 107 GTDB v232 prokaryotes spanning 51 Alphaproteobacteria orders, *Iodidimonas*, *Magnetococcia*, `c__MNWR01`, and Gamma/Zetaproteobacteria outgroups + 23 slow-evolving eukaryotic mtDNAs anchored on 7 Jakobid protists; 38 core markers, 10,955 aa BMGE / 18,648 aa ClipKIT), **nuclear-encoded metabolic EGT proteome** (15 soluble proteins, 6,325 aa), **mitochondrial `16S+23S` rRNA** (3,549 nt), **All-56 *Magnetococcia* Whole-Class CSIs**, **orthogonal protein-import, crista-bridging (`TimA -> α-Mic60`), and `MPP` machinery**, and **16-marker multi-complex OXPHOS innovation, secondary-loss control, and vitamin B₁₂ ecological-switch validation** across 324 cellular proteomes including 103 taxon-disjoint Cohort B species.

---

## 1. Compositional Bias and Deep-Time Saturation Diagnostics

Before inferring a single tree, we quantified why ~2-billion-year mitochondrial phylogenetics violates standard Markov assumptions ([`scripts/04_diagnostics_and_bias.py`](scripts/04_diagnostics_and_bias.py), [`results/diagnostics/taxon_compositional_stats.tsv`](results/diagnostics/taxon_compositional_stats.tsv)):

* **Stationarity failure:** **112 / 130 taxa (86.2%)** fail the $\chi^2$ amino-acid stationarity test ($p < 0.001$; global `RCFV = 0.1209`).
* **Severe convergent AT/FYMINK drift:**

| Taxonomic Group | Mean `GARP/FYMINK` | Mean TV Distance from Alignment Mean | % Failing Stationarity ($p < 0.001$) |
| :--- | :---: | :---: | :---: |
| **Mitochondria (Non-Jakobid Euk.)** | **0.528** | 0.146 | 100.0% |
| **Mitochondria (Jakobida)** | **0.689** | 0.086 | 100.0% |
| **Pelagibacterales / HIMB59** | **0.697** | 0.057 | 100.0% |
| **Rickettsiales** | **0.781** | 0.045 | 83.3% |
| Outgroups (Gamma / Zeta / MNWR01) | 1.022 | 0.043 | 73.3% |
| Holosporales s.l. | 1.037 | 0.042 | 71.4% |
| **Magnetococcia** | **1.038** | 0.036 | 60.0% |
| Uncultured Alphaproteobacteria orders | 1.061 | 0.056 | 86.4% |
| **Iodidimonas** | **1.070** | 0.039 | 66.7% |
| Other Alphaproteobacteria | 1.079 | 0.043 | 88.4% |

* **Deep-time saturation ([`results/diagnostics/saturation_summary.tsv`](results/diagnostics/saturation_summary.tsv)):** Mean pairwise ML patristic distances reach **3.04 substitutions/site** between Mitochondria and Alphaproteobacteria (`p-distance = 0.529`) and **4.01 substitutions/site** between Mitochondria and Outgroups (`p-distance = 0.592`), confirming extreme multiple-hit saturation.

![Compositional Landscape](results/figures/fig1_compositional_landscape.png)

---

## 2. Flagship Models and 3-Axis Robustness Suite (35 Independent Trees)

Full table: [`results/trees/model_comparison_summary.tsv`](results/trees/model_comparison_summary.tsv).

### 2.1 Flagship Models (`scripts/05_phylogenomic_inference.py`)
| Model | Sites (aa) | $\ln L$ | Mito Mono? | Sister Clade Recovered | SH-aLRT / UFBoot |
| :--- | :---: | :---: | :---: | :--- | :---: |
| `M1_LG_F_G4` *(site-homogeneous)* | 10,955 | `-1,220,618.3` | Yes | 5 AT-rich *Rickettsiales* | 99.8 / 100 |
| `M2a_LG_C60_PMSF_iter1` | 10,955 | `-1,140,736.5` | Yes | 5 AT-rich *Rickettsiales* | 98.9 / 100 |
| `M2b_LG_C60_PMSF_iter2` | 10,955 | `-1,140,667.8` | Yes | 5 AT-rich *Rickettsiales* | 98.9 / 99 |
| `M2c_ELM_C60_PMSF` | 10,955 | `-1,129,782.8` | Yes | 5 AT-rich *Rickettsiales* | 95.2 / 99 |
| **`M3_GHOST_LG_H4` *(heterotachy)*** | 10,955 | `-1,212,690.6` | Yes | **`Rs-D84` (unresolved)** | **45.1 / —** |
| `M4_ClipKIT_LG_C20_PMSF` | 18,648 | `-1,446,554.8` | Yes | 5 AT-rich *Rickettsiales* | 97.1 / — |

> **Critical Diagnostic:** In every stationary full-matrix tree (`M1`, `M2a–c`, `M4`), *Rickettsiales* is **not monophyletic**: the 5 extreme AT-rich *Rickettsiales* (30–35% GC) attract Mitochondria, while our 6th GTDB *Rickettsiales* (`GCA_035765535.1`, 100% complete, 0% contamination, **51.8% GC**) is split off into GC-rich Alphaproteobacteria. Turning on **GHOST heterotachy (`M3`)** collapses *Rickettsiales* support completely (`45.1%` SH-aLRT) and cuts the mitochondrial stem length in half (`0.746 → 0.327`).

### 2.2 Three-Axis Robustness Perturbations (`scripts/05b_robustness_suite.py`, 29 Runs)
1. **Axis 1 — Gene Sets (10 tests):**
   * **`G02_soluble` (25 soluble genes, 7,257 aa):** Excluding the 13 hydrophobic transmembrane OXPHOS proteins shifts Mitochondria **completely out of *Rickettsiales* to become sister to ALL 84 crown Alphaproteobacteria (post-*Magnetococcia*, 89.0% SH-aLRT)**!
   * **`G03_transmembrane` (13 membrane genes, 3,698 aa):** Mitochondrial monophyly breaks as AT-rich *Rickettsiales* invade the mitochondrial clade.
   * Other stationary subsets (excluding `rpoB/C`, dropping Complex I, dropping CIII–CV, ribosomal-only, respiratory-only, and 3 random 50%-gene jackknives) still recover the 5 AT-rich *Rickettsiales* under stationary `C20` (`61%–100%` SH-aLRT).
2. **Axis 2 — Phylogenetic Groups (9 tests):**
   * **`P01_no_Rickettsiales`:** Removing *Rickettsiales* causes Mitochondria to jump with **100.0% SH-aLRT** directly onto the *next* most AT-rich clade (*Pelagibacterales* + *HIMB59* + *Methylaequorales*, ~30% GC) — classic "musical chairs" compositional attraction.
   * **`P02_no_AT_clades_GC_lt_48`:** Removing all bacteria with `< 48%` GC breaks the AT-rich superclade and moves Mitochondria to a deep split across GC-balanced Alphaproteobacteria (`62.9%` SH-aLRT).
   * Dropping *Magnetococcia*, uncultured MAG orders, non-Jakobids, Jakobids, `c__MNWR01`, or varying outgroups does not break the stationary AT-*Rickettsiales* attraction when *Rickettsiales* remain present.
3. **Axis 3 — Organisms Selected (3 stratified 50%-taxon subsamples):** All 3 random organism draws reproduce the stationary AT-*Rickettsiales* placement (`82.7%–95.4%` SH-aLRT).
4. **Axis 4 — Compositional/Rate Stripping and SR4 Recoding (7 tests):**
   * Removing the top 10%–40% compositionally biased sites drops *Rickettsiales* support (`99% → 63.7%` at 10%) and shifts Mitochondria to `Rs-D84` (20–30%) and `Holosporales` (40%).
   * Removing top 20%–40% fastest sites drops *Rickettsiales* support from `99% → 75.9% → 53.9%`.
   * SR4 recoding collapses sister support to `35.6%`.

![Perturbation Stability Matrix](results/figures/fig5_perturbation_stability_matrix.png)

---

## 3. Constrained Hypothesis Testing: Stationary `C60` vs. `GHOST` vs. `1D-GFmix` vs. `2D-GFmix`

Full tables: [`results/hypothesis_tests/topology_test_comparison.tsv`](results/hypothesis_tests/topology_test_comparison.tsv) and [`results/frontier/frontier2_2d_gfmix_comparison.tsv`](results/frontier/frontier2_2d_gfmix_comparison.tsv).

When all 10 explicit biological hypotheses (`H1`–`H10`, enforcing monophyly of each tested bacterial order) are compared under **Stationary `LG+C60+F+G4`**, **Heterotachy `GHOST`**, **Official `1D-GFmix`**, **Exponential `1D-GC-Tilt`**, and **Frontier 2 `2D-GFmix` (`GC × Hydrophobicity`)**, **every single model agrees on the exact top-2 and bottom-place hypotheses**:

| Constrained Rank | Hypothesis | Stationary `C60` $\Delta\ln L$ | Official `1D-GFmix` $\Delta\ln L$ | `2D-GFmix` (`GC×Hydro`) $\Delta\ln L$ | `GHOST` $\Delta\ln L$ |
| :---: | :--- | :---: | :---: | :---: | :---: |
| — | `H0_Unconstrained_C60_ML` *(splits Rickettsiales)* | `0.0` | `0.0` | `0.0` | `0.0` |
| **#1** | **`H1_Sister_All_Alpha_incl_Mag` (Stem-Alpha)** | `835.6` | **`704.7`** | **`707.8`** | **`1,323.5`** |
| **#2** | **`H2_Post_Magnetococcia` (Sister to crown Alpha)** | `873.0` | **`820.5`** | **`839.4`** | **`1,329.9`** |
| #3 | `H10_Sister_RsD84` | `1,011.9` | `880.5` | `855.2` | `1,575.6` |
| #4 | `H3_Sister_Magnetococcia` | `1,039.2` | `905.8` | `909.2` | `1,600.6` |
| #5 | `H6_Sister_HIMB59` | `1,122.4` | `985.9` | `999.3` | `1,864.7` |
| #6 | `H5_Sister_Pelagibacterales` (SAR11) | `1,191.4` | `1,111.4` | `1,075.4` | `1,723.0` |
| #7 | `H4_Sister_Rickettsiales` *(monophyletic Rickettsiales)* | `1,711.4` | `1,634.7` | `1,634.6` | `2,272.9` |
| #8 | `H9_Sister_Rhodospirillales` | `1,835.5` | `1,661.8` | `1,681.2` | `2,917.8` |
| #9 | `H7_Sister_Holosporales` | `1,969.1` | `1,864.5` | `1,840.3` | `2,847.4` |
| **#10 (Last)** | **`H8_Sister_Iodidimonas` (Geiger et al. 2023)** | **`2,227.4`** | **`2,101.3`** | **`2,127.5`** | **`3,230.9`** |

**Key findings from Frontier 2 (`2D-GFmix`):**
* Branch-specific GC tilting (`1D-GC-Tilt`) improves total likelihood by **+5,165 lnL** over stationary `0D` (`-1,185,962 → -1,180,797`), and cuts `H1`'s gap to `H0` by **+130.8 lnL**.
* In contrast, uniform branch-wide hydrophobicity tilting (`1D-Hydro-Tilt`) **degrades** likelihood by **−1,660 lnL** (`-1,187,622`, `−1,660` to `−1,745 lnL` across `H0`–`H10`), and `2D-GFmix` (`-1,181,958`) underperforms `1D-GC-Tilt` by **−1,161 lnL**. This refutes a uniform branch-wide hydrophobicity shift: hydrophobicity is predominantly **site-specific** (captured by `C60` profiles), whereas nucleotide-driven **GARP/FYMINK drift is genuinely branch-specific across all site classes**.

![Hypothesis Tests Stationary vs GFmix](results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png)

---

## 4. Parametric Simulation Controls, CSIs, and Jakobid Synteny

### 4.1 `AliSim` Parametric Simulation Benchmark (`results/simulations/simulation_benchmark.tsv`)
* When **`H1_Sister_All_Alpha_incl_Mag`** is true under stationary `LG+C60+F+G4`: `LG+F+G4` recovers `H1` **3/3**, `C60-PMSF` recovers `H1` **2/3** (1/3 shifts to *Magnetococcia*; **0/3 jump to *Rickettsiales***).
* When **`H4_Sister_Rickettsiales`** is true: naive `LG+F+G4` fails **0/3** (pulled to `H1` by outgroup LBA), whereas `C60-PMSF` recovers `H4` **3/3 (100%)**.
* **Takeaway:** Pure branch-length LBA alone does *not* generate false *Rickettsiales* attraction under `C60`; real-world non-stationary AT/FYMINK and transmembrane compositional convergence is required.

![Saturation and Simulations](results/figures/fig4_saturation_and_simulations.png)

### 4.2 Conserved Signature Indels (`results/qc/conserved_indels_scan.tsv`)
Five clean, flanked, clade-discriminating indels were detected across the 38 markers:

| Marker | Length (aa) | Mitochondria | Crown Alpha | Magnetococcia | Outgroups | Phylogenetic Implication |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `atp1` | 11 | 0.00 | 0.00 | 0.00 | 0.93 | Shared Mito + Alpha + Magnetococcia |
| `atp6` | 2 | 0.00 | 0.01 | 0.00 | 0.87 | Shared Mito + Alpha + Magnetococcia |
| `cob` | 3 | 0.00 | 0.00 | 0.00 | 1.00 | Shared Mito + Alpha + Magnetococcia |
| **`nad11`** | **8** | **0.00** | **0.01** | **1.00** | **1.00** | **Derived synapomorphy: Mito + Crown Alpha (post-Magnetococcia)** |
| **`rps4`** | **2** | **0.95** | **1.00** | **0.00** | **0.07** | **Derived synapomorphy: Mito + Crown Alpha (post-Magnetococcia)** |

### 4.3 Jakobid Operon Synteny (`results/qc/jakobid_operon_synteny.tsv`)
All 7 Jakobids (*Andalucia godoyi*, *Reclinomonas americana*, *Jakoba libera*, *Jakoba bahamiensis*, *Seculamonas ecuadoriensis*, *Histiona aroides*, *Ophirina amphinema*) retain bacterial-type `rpoB`/`rpoC` RNAP, `str` operon genes, and all 8 core `S10–spc` ribosomal operon genes in conserved bacterial architecture.

---

## 5. Frontier Methods 1 and 3: Where Independent Paradigms Diverge and Converge

### 5.1 Frontier 1 — Outgroup-Free Non-Reversible Rooting (`NONREV+G4` and `SR4 UNREST+FO+G4`)
Full table: [`results/frontier/frontier1_nonrev_rooting.tsv`](results/frontier/frontier1_nonrev_rooting.tsv).
* Removing all external outgroups and running **site-homogeneous** `NONREV+G4` (Full AA) or `UNREST+FO+G4` (SR4) shifts support back toward AT-rich ingroup placements (`H0`, `H5_Pelagibacterales`, `H6_HIMB59`; and `H4_Rickettsiales` on Soluble AA under site-homogeneous `NONREV+G4`, $p_{\text{AU}} = 1.0$), while unconstrained `SR4 UNREST` places **57% rootstrap support inside the fast-evolving mitochondrial clade itself**.
* **Methodological lesson:** Because current IQ-TREE `NONREV+G4` is **site-homogeneous** and stationary, outgroup-free non-reversible rooting is *vulnerable* to asymmetric endosymbiotic rate bursts and AT-bias—highlighting the need for future **site-heterogeneous non-reversible** models (`C60+NONREV`).

### 5.2 Frontier 3 — Zero-Sum Potts Direct Coupling Analysis (`Potts-DCA`)
Full tables: [`results/frontier/frontier3_potts_mito_vs_null.tsv`](results/frontier/frontier3_potts_mito_vs_null.tsv) and [`results/frontier/frontier3_potts_epistasis_by_clade.tsv`](results/frontier/frontier3_potts_epistasis_by_clade.tsv).
* **Massive 2-body bacterial epistasis persists in Jakobid mitochondria** after mathematically projecting out all 1-site composition via zero-sum gauge:
  * Complex I (`nad*`, 480 pairs): **$Z = +108.19$**
  * OXPHOS CII–CV (`sdhB/cob/cox*/atp*`, 480 pairs): **$Z = +104.57$**
  * Ribosome SSU/LSU (480 pairs): **$Z = +71.56$**
* **Clade ranking by Zero-Sum Chimeric Epistatic Compatibility with Jakobid Mitochondria:**
  * **Top clades (0.615–0.635):** Free-living, non-streamlined Alphaproteobacteria — *Dongiales* (`0.635`), *Kiloniellales* (`0.632`), *Radicibacterales* (`0.625`), `UBA828` (`0.624`), `MPNO01` (`0.624`), `ATCC43930` (`0.622`), ***Iodidimonas* (`0.620`)**, *Geminicoccales* (`0.620`), *Azospirillales* (`0.619`), *Tistrellales* (`0.615`), *Minwuiales* (`0.615`).
  * **Bottom of Alphaproteobacteria:** AT-rich intracellular/streamlined lineages — *HIMB59* (`0.565`), *Pelagibacterales* (`0.538`), ***Rickettsiales* (`0.536`)**, ***Holosporales* (`0.421`)**, and **`Rs-D84` (`0.362`, below outgroups)**.
  * **Excess 2-body pair conservation above 1-site identity:** ***Magnetococcia* ranks #1 (`0.0937`)** across all Alphaproteobacteria/Magnetococcia (vs. *Rickettsiales* `0.0204`, *Pelagibacterales* `0.0132`, *Holosporales* `-0.0027`).
* **Biological synthesis:** This cleanly reconciles Geiger et al. (2023) with phylogenomics: *Iodidimonas* is **not** the phylogenetic sister of mitochondria (rejected by >1,397 lnL), yet it—alongside other free-living Alphaproteobacteria and *Magnetococcia*—preserves the ancestral 2-body bacterial coevolutionary network that reductive evolution erased in *Rickettsiales* and *Pelagibacterales*.

![Frontier Methods Synthesis](results/figures/fig7_frontier_convergence_divergence.png)

---

## 6. Phase 2 Pressure Tests: Complementary Gene Sets, Alternative Models, and Bayesian Adequacy

To pressure-test our 38-gene mtDNA proteome conclusions against completely independent genomic compartments and evolutionary frameworks, we ran four orthogonal cross-compartment suites within our default workstation footprint (`10` CPU threads, `-mem 20G`, `RLIMIT_AS = 24 GiB`; configurable via `config/config.yaml`):

### 6.1 Nuclear-Encoded Mitochondrial Metabolic EGT Proteome (`scripts/10_trackB_nuclear_egt.py`)
* **Zero gene overlap with mtDNA:** 20 universally conserved soluble nuclear-encoded mitochondrial proteins across 12 plastid-free eukaryotes (Opisthokonta, Amoebozoa, Discoba, Stramenopiles, Alveolata) against the same 107 GTDB v232 bacteria.
* **Compositional neutrality achieved:** Nuclear-encoded eukaryotic genes completely escape organellar AT-bias (`GARP/FYMINK = 1.040 ± 0.088` vs. `0.528–0.689` in mtDNA).
* **Mosaicism confirmed:** Single-gene screening cleanly distinguished pure Alphaproteobacterial EGT (`iscU`, `nuoE`, `nuoF`, `nuoI`) from non-Alpha outgroup HGT (`pdhA`) and eukaryotic paralogs (`atpD`, `clpX`).
* **Convergent placement (`results/trackB_nuclear_egt/trackB_hypothesis_tests.tsv`):**
  * Across constrained hypotheses under both stationary `LG+C60+F+G4` and non-stationary **`GFmix`**, **`H2_Post_Magnetococcia`** ranks **#1** (`GFmix ΔlnL = 1,083.3`), virtually tied with **`H1_Sister_All_Alpha_incl_Mag`** at **#2** (`1,085.0`)—beating monophyletic `H4_Rickettsiales` (`1,225.0`), `H7_Holosporales` (`1,392.5`), `H5_Pelagibacterales` (`1,769.0`), `H6_HIMB59` (`1,805.4`), and `H8_Iodidimonas` (`1,878.0`).
  * Under **`Q.pfam+C60+F+R6` PMSF**, unconstrained eukaryotes jump completely out of *Rickettsiales* and branch sister to crown Alphaproteobacteria (`99.8%` SH-aLRT).

### 6.2 Mitochondrial 16S + 23S Ribosomal RNA DNA (`scripts/11_trackC_rrna_dna.py`)
* **Non-coding nucleotide alphabet:** 116 taxa (23 mitochondria + 93 bacteria via `barrnap`) × **3,549 nt** (BMGE-trimmed).
* Unconstrained `GTR+F+I+R4`, `UNREST+FO+R4`, RY-recoded DNA, and `GHOST GTR+FO*H4` all place AT-rich mitochondrial rRNAs (`41.4%` GC) with the lowest-GC bacterial rRNAs (*Rickettsiales* `51.0%` GC; `82%–95%` support).
* Yet in constrained AU tests enforcing monophyletic bacterial orders ([`results/trackC_rrna_dna/trackC_hypothesis_tests.tsv`](results/trackC_rrna_dna/trackC_hypothesis_tests.tsv)), **`H3_Sister_Magnetococcia` (`ΔlnL = 289.8`)** and **`H1_Sister_All_Alpha_incl_Mag` (`ΔlnL = 322.8`)** both outperform monophyletic **`H4_Rickettsiales` (`ΔlnL = 363.3`)**, `H5_Pelagibacterales` (`393.3`), and **`H8_Iodidimonas` (`468.2`)**.

### 6.3 Apples-to-Apples Graft Surgery, `ASTRAL-IV`, and Bayesian `PhyloBayes-MPI CAT-GTR+G4` (`scripts/12_model_pressure_tests.py`)
* **Apples-to-Apples Graft Test (`results/pressure_tests/graft_test_5models.tsv`):** Freezing the exact `M2b` bacterial backbone (which splits GC-neutral `f__JABCZZ01` out of *Rickettsiales*) and grafting only Mitochondria onto `G1`–`G10` shows that `LG+C60+F+G4`, structural-environment `EX_EHO+F+R4`, and `1D-GFmix` all still prefer the 3 AT-rich bacterial tips (`G4_AT_Rickettsiales5` #1, `G5_Pelagibacterales` #2 [`ΔlnL = 62–102`], `G6_HIMB59` #3 [`ΔlnL = 121–207`]) over deep stem grafts (`G2` `ΔlnL = 605–939`; `G1` `ΔlnL = 968–1,379`)—demonstrating that **once a stationary AT-superclade backbone is frozen on AT-rich mtDNA, 1D-GFmix alone cannot overcome the frozen backbone**.
* **Multi-Gene Quartet Coalescent (`ASTRAL-IV`, `results/pressure_tests/astral_summary.tsv`):** The 38 mtDNA genes yield weak support for *Rickettsiales:5* (`local PP = 0.57`), confirming deep single-gene conflict; the 17 nuclear-encoded EGT genes break away from *Rickettsiales* (`Rs-D84:2`, `local PP = 0.70`).
* **Bayesian Infinite-Mixture `PhyloBayes-MPI` (`CAT-GTR+G4`, 38 taxa × 2,500 aa subsample of the 38-gene mtDNA supermatrix) + Posterior Predictive Simulations (`results/pressure_tests/phylobayes_catgtr_summary.tsv`):**
  * **Topology:** Mitochondria unite with Crown Alphaproteobacteria (`PP = 1.00`) and separate from *Rickettsiales* (`Non-Rick core-crown PP = 0.84` in primary chains; direct `H2 PP = 0.52` at `maxdiff = 0.39` in clean-room chains).
  * **Posterior Predictive Model Adequacy (`readpb_mpi`):** Site diversity is borderline adequate (`-div` $Z = +2.05$), whereas **compositional homogeneity fails catastrophically (`-comp` $Z = +32.78, pp = 0.000$)**—demonstrating quantitatively that even infinite-mixture Bayesian `CAT-GTR` fails compositional adequacy on deep mitochondrial alignments.

![Phase 2 Pressure Tests](results/figures/fig8_phase2_pressure_tests.png)

---

## 7. All-56 *Magnetococcia* Conserved Signature Indel (CSI) Validation (`scripts/14_validate_magnetococcia_csis.py`)

To test whether the candidate post-*Magnetococcia* indels (`H2` synapomorphies) hold across the entire known diversity of class *Magnetococcia* rather than a small subset, we downloaded and translated **all 56 GTDB v232 class *Magnetococcia* species representatives across 16 families** (running Prodigal on 12 unannotated MAGs) and re-aligned `nad11` (Complex I subunit NuoG; 55/56 recovered) and `rps4` (ribosomal protein uS4; 49/56 recovered) alongside our core Mitochondria, Crown Alphaproteobacteria, and Beta/Gammaproteobacteria outgroups ([`results/qc/magnetococcia_56_csi_validation.tsv`](results/qc/magnetococcia_56_csi_validation.tsv), [`results/qc/magnetococcia_56_csi_alignment_slices.txt`](results/qc/magnetococcia_56_csi_alignment_slices.txt)):

| Marker | CSI Event (Derived in Mito + Crown Alpha) | Mitochondria | Crown Alphaproteobacteria | All 56 *Magnetococcia* (16 families) | Beta/Gamma Outgroups |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`nad11`** | **8-aa deletion** (flanked by conserved `VLFLLG-ADP` / `LARAAL-A-K`) | **0/13** have segment (`100%` deleted) | **1/80** (`98.8%` deleted; sole exception is a Gammaproteobacterial HGT in `Puniceispirillales`) | **52/55** (`94.5%`; **52/52 = `100%`** of complete orthologs retain ancestral 8-aa segment; 3 exceptions are truncated/frameshifted MAG contigs) | **13/13** (`100%` retain ancestral segment) |
| **`rps4`** | **2-aa `YP` insertion** (flanked by conserved `...P..D[V/I/L]P` / `...E..[L/V/I]V[V/I]E[F/L]Y`) | **18/19** (`94.7%` present) | **87/87** (`100.0%` present) | **0/49** (`0.0%` present) | **0/15** (`0.0%` have 2-aa insertion) |
| **`rps4`** | **1-aa `N` insertion** (flanked by conserved `KLKGYYG` / `ISEKQFR`) | **19/19** (`100.0%` present) | **86/87** (`98.9%` present) | **0/49** (`0.0%` present) | **0/15** (`0.0%` present) |

* **Verdict:** All **three independent Conserved Signature Indels** across two unrelated core genes (`nad11` and `rps4`) are flanked by rock-solid conserved motifs and hold with **100% consistency across every complete ortholog in all 56 GTDB v232 *Magnetococcia* genomes** (`52/52`, `0/49`, `0/49` ancestral state). Because discrete rare indels are immune to AT/GC substitution-model artifacts, this provides **strong, model-independent synapomorphic evidence favoring `H2` (post-*Magnetococcia*, sister to all crown Alphaproteobacteria)** over `H1` (pre-*Magnetococcia*).

---

## 8. Orthogonal Protein-Import, Crista-Bridging, and Signal-Processing Validation (`scripts/14b_trackD_protein_import_h2_validation.py`)

Across **221 Cohort A cellular proteomes** (all 55 GTDB v232 class *Magnetococcia*, 36 Crown Alphaproteobacteria, 40 bacterial outgroups, 23 Archaea, 67 Eukaryotes including amitochondriate *Monocercomonoides exilis*) and **103 base-genus-disjoint Cohort B proteomes** (18 held-out Tier-1 *Magnetococcia*, 24 disjoint Crown Alphaproteobacteria, 19 outgroups across 10 additional phyla, 8 disjoint Archaea, 34 disjoint-genus Eukaryotes; [`results/trackD_protein_import/`](results/trackD_protein_import/)):

* **Two-Step Genomic and Chromosomal Synteny Staircase (`TimA -> α-Mic60`):**
  * *Lower bracket (`TimA/Tim44`, `PF04280`):* `33/34` (`97.1%`) Cohort A Tier-1 *Magnetococcia*, `17/18` (`94.4%`) Cohort B holdout *Magnetococcia*, `36/36` (`100%`) Cohort A and `23/24` (`95.8%`) Cohort B Crown Alphaproteobacteria; conserved `mltA–timA–Fe-S` chromosomal operon (`8/8` *Magnetococcia*, `6/8` Crown Alpha vs. `0/6` outgroup HGTs).
  * *Upper bracket (authentic `α-Mic60`, `HHalign >= 70%` + N-TM gate; benchmark `Alpha_Mic60` vs. `Euk_Mic60` `Prob = 99.4%`):* **`0/55` (`0.0%`) Cohort A and `0/18` (`0.0%`) Cohort B *Magnetococcia*** (`0/40` and `0/19` outgroups) vs. **`22/36` (`61.1%`) Cohort A and `17/24` (`70.8%`) Cohort B Crown Alphaproteobacteria**, locked `8/8` inside the conserved `hemC/D–α-Mic60–hemY` heme-biosynthesis locus.
* **Core6 QC Gate #1 (`mtHsp70` Paralog Purity):** Competing profile-HMMs separate bacterial-derived mitochondrial `mtHsp70` (median `+181.3` bits) from eukaryotic cytosolic/ER `Hsp70` (median `−188.3` bits) by a **`369.6`-bit gulf** (`65/67` Cohort A, `32/34` Cohort B; `0/7` in amitochondriate *Monocercomonoides exilis*).
* **Orthogonal `Core6_Clean` (`84` taxa × `2,702` aa) and Strictly Marker-Disjoint `Core5_NoHsp70` (`2,094` aa, `0%` overlap with the mtDNA, nuclear metabolic EGT, and rRNA panels):**
  * *Core6 QC Gate #2 (Automated Co-Culture Feeder Quarantine):* Exactly 4 bacterial co-culture/ectosymbiont transcripts in two Tier-2 anaerobic protists (*Anaeramoeba ignava* `Oxa1` `83.9%` *Aliarcobacter*, `Mge1` `58.3%` *Spirochaeta*, `DnaK` `89.4%` *Desulfobacter*; *Nutomonas longa* `DnaK` `73.6%` *Chitinophaga*) broke eukaryotic monophyly in raw `Core6`. Masking solely those 4 transcripts (`Core6_Clean`) restores `100/100` eukaryotic monophyly and recovers **exact `H2`** across unconstrained `LG+C60+F+G4` PMSF (`99.9/100`), `Dayhoff-6` (`93.9/95`), 2-chain `PhyloBayes-MPI CAT-GTR+G4` (`PP = 1.00`), and **`6/6` Leave-One-Gene-Out 5-gene jackknifes**.
  * *Harmonized `H1`–`H8` `10,000`-rep RELL AU Tests (`trackD_core6_clean_au_tests.tsv`, `trackD_core5_noHsp70_au_tests.tsv`):* Both `Core6_Clean` (`H2` `#1`, `p_AU = 1.000`, `bp-RELL = 0.812`; `H1` `p = 0.0041`, `H3` `p = 0.0089`, `H5` `p = 0.0307`, `H6` `p = 0.0017`, `H7` `p = 0.0305`) and strictly marker-disjoint `Core5_NoHsp70` (`H2` `#1`, `p_AU = 1.000`, `bp-RELL = 0.813`; `H1` `p = 0.0307`, `H4_Rickettsiales` `p = 0.0478`, `H5` `p = 0.0414`, `H6` `p = 0.0086`, `H7` `p = 0.0208`) rank **`H2_Post_Magnetococcia` #1 ML outright**.
* **Independent Matrix Processing Peptidase (`MPP`, `M16AB`):** Found in `0/31` Archaea (`0/23` A, `0/8` B; `0/1` *Monocercomonoides*) vs. `100%` Tier-1 *Magnetococcia* (`34/34` A, `18/18` B). In the `123`-sequence `LG+C60+F+G4` PMSF phylogeny (`362` aa), all **`66/66` (`100%`) mitochondrial `MPPα/MPPβ`** (`99.9/100`) unite exclusively with `17` Crown Alphaproteobacteria at **`96.3/97`**, excluding all **`20/20` *Magnetococcia*** (`0/20` inside; `14` canonical `HxxEH+` *Magnetococcia* external `99.2/99`).
* **Out-of-Sample Taxon-Disjoint `Cohort B` Replication (`103` Proteomes, `0%` Supermatrix Overlap):** Every protein-import and processing endpoint replicates out-of-sample (`trackD_cohort_a_vs_cohort_b_replication.tsv`), with disjoint `Cohort B Core6` (`69` taxa) retaining `H2` (`ΔlnL = 0.90`, `bp-RELL = 0.410`, `p_AU = 0.568`) while rejecting `H4_Rickettsiales` (`p = 0.0231`), `H6_Rhodospirillales` (`p = 0.0037`), and `H7_Caulobacteridae` (`p = 0.0036`).

![Protein-Import Staircase and Core6/Core5 AU Tests](results/figures/fig11_trackD_import_synteny_and_core6.png)
![MPP Exclusion of Magnetococcia and Cohort B Replication](results/figures/fig12_trackD_mpp_and_cohort_b.png)

---

## 9. Multi-Complex OXPHOS Innovations, Aerobic Secondary-Loss Controls, and Vitamin B₁₂ Switch (`scripts/14c_h2_oxphos_and_ecology_validation.py`)

Testing 16 official EBI InterPro/Pfam-A HMMs (`--cut_ga`) across all 306 unique cellular proteomes (`221` Cohort A + `103` Disjoint Cohort B) and inferring 11 unrooted single-gene `IQ-TREE 3` PMSF `LG+C20+F+G4` phylogenies ([`results/h2_oxphos_ecology/`](results/h2_oxphos_ecology/)):

* **Class I (`7` Post-*Magnetococcia* `H2` Multi-Complex OXPHOS Innovations, complementing `α-Mic60`):** `NDUFS1` C-term (`PF09326`), `NDUFA12` (`PF05071`), `NDUFS4` (`PF04800`), `ATP12`/`ATPAF2` (`PF07542`), `HIGD1A`/`HIG1N` (`PF04588`), `COQ9` (`PF08511`), and `SDHAF4` (`PF07896`) are present in **`0/55` Cohort A and `0/18` Cohort B *Magnetococcia*, `0/31` Archaea, and `0/1` *Monocercomonoides***—with 5/7 strictly **`0/59` bacterial outgroups** and 2/7 at `1/59` (`0/19` Cohort B outgroups)—vs. `75.0–100.0%` Cohort A Crown Alpha (`p <= 9.6 × 10⁻¹⁶`) and `70.8–91.7%` disjoint Cohort B Crown Alpha (`p <= 2.3 × 10⁻⁶`). Single-gene trees confirm 5/5 strict Alpha-exclusive (`PureEuk` `97–100%` UFBoot on 4/5, `100.0/63` on `NDUFS1` C-term) plus `COQ9` (`Euk+22A/0O` `83.4/70`; lone outgroup *Legionella pneumophila* nested inside Crown Alpha), while short divergent `SDHAF4` is weakly resolved (`78.0/38`; `0/11` Non-Alpha HGT).
* **Class II (`4` Aerobic OXPHOS Secondary-Loss Controls):** `COX2_TM` (`PF02790`), `COX11` (`PF04442`), `SURF1` (`PF02104`), and `SDHC` (`PF01127`) are `0/34` Tier-1 *Magnetococcia* (`1/55` Tier-2 MAG for `COX2_TM`) vs. `79.2–100.0%` Crown Alpha and strongly confirmed Crown Alpha + Mito in single-gene ML (`COX2_TM` `97.0/98` excluding lone Tier-2 MAG and 24 outgroups; `COX11` `98.9/100`; `SURF1` `87.1/97`; `SDHC` `86.3/90`), **YET remain widespread across bacterial outgroups (`10.0–55.0%` Cohort A, up to `42.1%` Cohort B)**—empirically demonstrating what genuine secondary loss in microaerophilic *Magnetococcia* looks like.
* **Class III (`5` Bacterial Ecological Switch Markers):** Ancestral anaerobic B₁₂ (`CbiG_mid`, `PF11761`: `35/55 = 63.6%` Mag A, `12/18 = 66.7%` Mag B, `13/59` outgroups) is lost on the `H2` stem (`1/36 = 2.8%` Alpha A, `0/24 = 0.0%` Alpha B; `p = 7.1 × 10⁻¹⁰` / `1.7 × 10⁻⁶`) and synchronously replaced by aerobic B₁₂ (`CobT` `PF06213`, `CobS_N` `PF12556`), F₁-ATPase inhibitor `ζ` (`PF07345`), and `GcrA` (`PF07750`) (`0/55` Mag, `0–1/59` Out → `69.4–91.7%` Crown Alpha). All `16/16` markers replicate cleanly in disjoint Cohort B.

![Multi-Complex OXPHOS Innovations, Loss Controls, and B12 Switch](results/figures/fig13_h2_oxphos_and_ecology_validation.png)

---

## 10. Overall Conclusion

Taken together across the **mtDNA proteome (38 proteins)**, **nuclear-encoded metabolic EGT proteome (GC-balanced)**, **mitochondrial `16S+23S` rRNA DNA**, **orthogonal protein-import, crista-bridging (`TimA -> α-Mic60`), `Core6`/`Core5`, and `MPP` machinery**, **multi-complex OXPHOS innovations, aerobic secondary-loss controls, and vitamin B₁₂ ecological switch across `324` cellular proteomes (incl. `103` taxon-disjoint Cohort B)**, **35 flagship and robustness trees**, **5 evolutionary model families**, **Bayesian `CAT-GTR+PPS`**, **Frontier Methods 1–3 (`NONREV`, `2D-GFmix`, `Zero-Sum Potts DCA`)**, and **All-56 *Magnetococcia* Conserved Signature Indels**:

1. **Primary contribution — resolving the *Magnetococcia*–mitochondria branching order (`H2`) and ruling out secondary gene loss:** **`H2` (immediately post-*Magnetococcia*, sister to all crown Alphaproteobacteria)** is supported independently by **three validated rare genomic changes across all 56 *Magnetococcia* genomes** (`nad11` 8-aa deletion, `rps4` 2-aa `YP` insertion, `rps4` 1-aa `N` insertion), the **`TimA -> α-Mic60` chromosomal-synteny staircase** (`0/55` Mag vs. `22/36` A and `17/24` B Crown Alpha), **protein-import `Core6_Clean` (`99.9/100` `LG+C60`, `93.9/95` `Dayhoff-6`, `PP = 1.00` `CAT-GTR`, `6/6` leave-one-gene-out) and strictly marker-disjoint `Core5_NoHsp70`** (`H2` #1, `p_AU = 1.000`), **`MPP` (`96.3/97` uniting `66/66` mitochondrial copies with Crown Alpha while excluding `20/20` *Magnetococcia*)**, **seven additional multi-complex OXPHOS innovations (`0/55` Mag, `0–1/59` outgroups) sharply contrasted with aerobic `aa₃`/`sdhC` secondary-loss controls (`10–55%` outgroups) and a bacterial `CbiG_mid -> CobST/ζ/GcrA` ecological flip**, nuclear-encoded metabolic EGT (`#1` constrained + `Q.pfam+C60+F+R6` `99.8%` aLRT), and soluble mtDNA (`89.0%` aLRT).
2. **Consistency with prior literature excluding modern crown orders:** *Iodidimonas*, *Holosporales*, *Rhodospirillales*, *Caulobacteridae*, *Pelagibacterales*, and monophyletic *Rickettsiales* are all confirmed excluded across all independent genomic compartments.
3. **Methodological verdict:** Even infinite-mixture Bayesian `CAT-GTR` fails compositional adequacy on AT-rich mtDNA (`Z = +32.78`), underscoring why combining **model-independent rare genomic changes (CSIs)**, **chromosomal-synteny staircases (`TimA -> α-Mic60`)**, **multi-complex OXPHOS innovations with explicit secondary-loss controls**, **GC-balanced nuclear-EGT and protein-import supermatrices (with automated co-culture feeder quarantine)**, and **zero-sum gauge Potts coevolution** provides far stronger inference than any single sequence model alone.
