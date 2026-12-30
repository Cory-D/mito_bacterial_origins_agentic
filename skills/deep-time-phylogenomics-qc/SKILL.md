---
name: deep-time-phylogenomics-qc
description: Execute CPU-safe deep-time phylogenomic ortholog extraction, paralog/contaminant QC, GARP/FYMINK compositional diagnostics, iterative PMSF mixture inference, GHOST heterotachy, and constrained AU topology tests.
---

# Deep-Time Phylogenomics and Compositional Artifact Audit Skill

Use this protocol whenever testing ancient (>1 Gya) endosymbiotic or prokaryotic divergences (e.g., mitochondria, plastids, archaeal host origins, deep bacterial phyla) where **compositional non-stationarity** and **long-branch attraction (LBA)** routinely produce 100%-bootstrapped artifacts.

## Prerequisites and Resource Guardrails
* Environment (ToS-free, exact lockfile):
  ```bash
  conda create -y -n mito_origin --override-channels -c conda-forge -c bioconda \
    $(awk '/^dependencies:/{f=1;next} f && /^  - /{sub(/^  - /,""); print}' environment.lock.yml)
  conda activate mito_origin
  ```
* Configure CPU thread and RAM guardrails via `config/config.yaml` and `scripts/resource_guard.py` (defaulting to `10` CPUs, `OPENBLAS_NUM_THREADS=1`, `iqtree3 -mem 20G`, and OS `RLIMIT_AS = 24 GiB`, and scalable down or up to match available workstation or server resources).

## Step-by-Step Procedure

1. **Balanced Taxon Selection (`scripts/01_select_taxa.py`):**
   * Sample every recognized order in the target class/phylum from GTDB metadata (`checkm2_completeness >= 88%` [`>= 75%` for rare orders] and `checkm2_contamination <= 3%`).
   * **Critical diagnostic control:** Whenever a candidate sister clade is AT-rich (e.g., *Rickettsiales*), deliberately include *both* AT-rich and highest-GC members of that clade. If a substitution model splits a monophyletic order in half by GC%, compositional attraction is occurring.
   * For organelles, anchor on slow-evolving, gene-rich lineages (e.g., jakobid mtDNAs) and exclude ultra-accelerated animal/fungal mtDNAs.

2. **Two-Round Competitive HMMER3 Ortholog Extraction and Single-Gene ML QC (`scripts/03_extract_align_qc.py`):**
   * Concatenate all marker HMMs into a single competitive library (`hmmsearch --tblout`): assign each protein **exclusively** to its highest-bitscore marker to prevent cross-paralog capture (`nad2`/`nad4`/`nad5`, `atpA`/`atpD`, `rpoB`/`rpoC`).
   * Refine Round-1 seed HMMs into Round-2 taxonomically balanced HMMs so high-GC and low-GC clades are extracted with equal sensitivity.
   * Align with `mafft --localpair --maxiterate 1000`, infer single-gene ML trees, prune terminal branch-length outliers using robust dispersion $\sigma = \max(1.4826 \times \text{MAD}, 0.05)$ ($Z > 4.5$ and branch length $> 1.5$ in prokaryotes; $Z > 5.5$ and branch length $> 2.5$ plus $\ge 0.85$ clade purity in mitochondria), and trim with both `BMGE` (`-m BLOSUM30 -h 0.55 -g 0.4`) and `ClipKIT` (`-m smart-gap`).

3. **Compositional and Biophysical Diagnostics (`scripts/04_diagnostics_and_bias.py`):**
   * Compute per-taxon `GARP/FYMINK`, `RCFV`, and $\chi^2$ stationarity $p$-values.
   * Partition concatenated alignments biophysically into **Soluble** vs. **Transmembrane** proteins and generate 10%–40% $\chi^2$ compositionally stripped matrices.

4. **Multi-Model Inference and Constrained AU Testing (`scripts/05_phylogenomic_inference.py`, `scripts/05b_robustness_suite.py`, `scripts/06_hypothesis_tests_gfmix.py`):**
   * Run site-homogeneous `LG+F+G4`, two-iteration `LG+C60+F+G4` (`PMSF` to prevent guide-tree inheritance bias), `Q.pfam+C60+F+R6`, and `GHOST` (`LG+FO*H4`).
   * Construct multifurcating Newick constraints enforcing monophyly of each candidate sister clade (`H1`..`Hk`), optimize under `LG+C60+F+G4`, and evaluate with `iqtree3 -z candidates.trees -zb 10000 -au -zw`.

## Key Verification Check
Inspect whether unconstrained stationary models keep AT-variable orders monophyletic, and compare full-proteome trees against soluble-only (`G02_soluble`) and nuclear-transferred metabolic EGT matrices.
