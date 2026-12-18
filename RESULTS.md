# Empirical Results: Phylogenomic & Statistical-Physics Investigation of Mitochondrial Origins

This report synthesizes all quantitative findings from our 9-stage CPU-only pipeline across **130 taxa** (107 GTDB v232 prokaryotes spanning 51 Alphaproteobacteria orders, *Iodidimonas*, *Magnetococcia*, `c__MNWR01`, and Gamma/Zetaproteobacteria outgroups + 23 slow-evolving eukaryotic mtDNAs anchored on 7 Jakobid protists) and **38 core vertically inherited protein markers (10,955 aa BMGE; 18,648 aa ClipKIT)**.

---

## 1. Compositional Bias & Deep-Time Saturation Diagnostics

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

## 2. Flagship Models & 3-Axis Robustness Suite (35 Independent Trees)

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
4. **Axis 4 — Compositional/Rate Stripping & SR4 Recoding (7 tests):**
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
* In contrast, uniform branch-wide hydrophobicity tilting (`1D-Hydro-Tilt`) **degrades** likelihood by **−1,660 lnL** (`-1,187,622`), and `2D-GFmix` (`-1,181,958`) underperforms `1D-GC-Tilt` by **−1,161 lnL**. This falsifies a uniform branch-wide hydrophobicity shift: hydrophobicity is predominantly **site-specific** (captured by `C60` profiles), whereas nucleotide-driven **GARP/FYMINK drift is genuinely branch-specific across all site classes**.

![Hypothesis Tests Stationary vs GFmix](results/figures/fig3_hypothesis_tests_stationary_vs_gfmix.png)

---

## 4. Parametric Simulation Controls, CSIs & Jakobid Synteny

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

## 5. Frontier Methods 1 & 3: Where Independent Paradigms Diverge & Converge

### 5.1 Frontier 1 — Outgroup-Free Non-Reversible Rooting (`NONREV+G4` & `SR4 UNREST+FO+G4`)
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

## 6. Overall Conclusion

Taken together across all 9 analytical paradigms, our results **strongly falsify** *Iodidimonas*, *Holosporales*, *Rhodospirillales*, and monophyletic *Rickettsiales* as the true sister lineage of mitochondria. The remaining phylogenetic evidence narrows the origin of the protomitochondrion to **the very base of Alphaproteobacteria—either immediately sister to all known Alphaproteobacteria + *Magnetococcia* (`H1`, favored by constrained `C60`, `GHOST`, `1D-GFmix`, and `2D-GFmix`), or branching immediately after *Magnetococcia* as sister to all crown Alphaproteobacteria (`H2`, favored by the 7,257-aa soluble proteome and two clean derived Conserved Signature Indels in `nad11` and `rps4`)**.
