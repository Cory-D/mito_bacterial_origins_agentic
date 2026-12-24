---
name: nonstationary-gfmix-and-2dgfmix
description: Evaluate branch-specific GC/AT (GARP/FYMINK) and 2D (GC x Hydrophobicity) non-stationary profile mixture likelihoods using GFmix and apples-to-apples topological graft surgery.
---

# Non-Stationary `1D-GFmix`, `2D-GFmix`, and Graft Surgery Skill

Use this protocol to test whether competing deep phylogenetic hypotheses owe their stationary likelihood support to **lineage-specific GARP/FYMINK (GC/AT) compositional drift** or **transmembrane hydrophobicity bias**.

## Prerequisites
* Compiled `GFmix` C binaries in `tools/gfmix/` (`alpha_est_mix_rt`, `treecns`, `rert`, commit `aafc235`) + `R >= 4.0` and `IQ-TREE >= 3.0`.
* A full-mixture `LG+C60+F+G4` `.iqtree` report from which Gamma $\alpha$ and the 61 mixture class weights (`C60 + F`) are extracted.

## Step-by-Step Procedure

1. **Clone (Pinned Commit `aafc235`) and Compile `GFmix` C Engine:**
   ```bash
   git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
   (cd tools/gfmix && git checkout aafc235 && make CC="${CC:-gcc}" CFLAGS="-O3")
   ```

2. **Evaluate `1D-GFmix` Across Constrained Candidate Topologies (`scripts/06_hypothesis_tests_gfmix.py`):**
   * Convert the supermatrix to strict 10-character PHYLIP (`T0000`..`Tnnnn`) with a saved taxon ID map (`gfmix_taxon_id_map.tsv`).
   * Root each candidate topology cleanly across the outgroup bipartition (`treecns` / `rert`) and evaluate `C60+F+G4+GFmix` branch-tilted log-likelihoods (`gfmix_results.tsv`).

3. **Evaluate `2D-GFmix` (`GC × Hydrophobicity` Exponential-Family Bregman Tilt, `scripts/09_frontier_methods.py`):**
   * For every branch $b$ and mixture class $c \in \{1..61\}$, solve the strictly convex 2-parameter exponential tilt:
     $$\pi_{bc}(a) \propto \pi_c(a)\exp\!\big(\theta_{b,\text{GC}}\,g(a) + \theta_{b,\text{Hyd}}\,h(a)\big)$$
     matching both the branch's empirical `GARP/FYMINK` ratio and Kyte–Doolittle hydrophobic/polar ratio, then pass the branch-by-class frequency tensor to `alpha_est_mix_rt`.
   * Compare `0D_Stationary`, `1D_GC_Tilt`, `1D_Hydro_Tilt`, and `2D_GC_x_Hydro`. *(Diagnostic signature: if `1D_GC_Tilt` gains thousands of log-likelihood units while `1D_Hydro_Tilt` degrades log-likelihood, GC drift is genome-wide/branch-specific whereas hydrophobicity is site-specific.)*

4. **Apples-to-Apples Topological Graft Surgery (`scripts/12_model_pressure_tests.py`):**
   * To separate **focal clade placement** from **bacterial backbone rearrangements**, detach the focal clade (e.g., Mitochondria) from a fixed reference backbone and re-graft the identical focal subtree onto each candidate sister edge (`G1`..`G10`) without altering a single internal bacterial split.
   * Caveat: Always disclose that fixed-backbone `GFmix` cannot undo compositional distortion already frozen into the bacterial backbone during stationary tree search.
