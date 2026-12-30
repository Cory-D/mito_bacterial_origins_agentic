---
name: oxphos-innovation-and-loss-control-validation
description: Distinguish post-Magnetococcia (H2) multi-complex OXPHOS domain innovations from secondary gene loss in microaerophilic Magnetococcia using 16 official EBI Pfam-A HMMs across 324 Cohort A/B proteomes, aerobic aa3/sdhC secondary-loss controls, the anaerobic-to-aerobic vitamin B12 switch (CbiG -> CobST), and 11 unrooted single-gene IQ-TREE 3 PMSF LG+C20+F+G4 phylogenies.
---

# Multi-Complex OXPHOS Innovation, Secondary-Loss Control, and Aerobic B12 Switch Validation Skill

Use this protocol to test whether absence of derived Crown Alphaproteobacterial + mitochondrial genes in the basal magnetic bacterial class *Magnetococcia* reflects genuine post-*Magnetococcia* (`H2`) innovation rather than secondary loss in microaerophilic *Magnetococcia*.

## Step-by-Step Procedure

1. **Fetch Official EBI InterPro/Pfam-A Profile HMMs (`scripts/14c_h2_oxphos_and_ecology_validation.py`):**
   * Download all `16` target Pfam-A HMMs directly from `https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/<PFxxxxx>?annotation=hmm` and hash them into `data/DATA_MANIFEST.tsv` (`scripts/00_verify_data_manifest.py`):
     * **Class I (`7` Post-*Magnetococcia* `H2` Multi-Complex OXPHOS Innovations):** `PF09326` (*NDUFS1* C-term, CI), `PF05071` (*NDUFA12*/*NDUFAF2*, CI), `PF04800` (*NDUFS4*, CI), `PF07542` (*ATP12*/*ATPAF2*, CV), `PF04588` (*HIGD1A*/*HIG1N*, CIII–IV respirasome), `PF08511` (*COQ9*, CoQ10 delivery), and `PF07896` (*SDHAF4*/*Sdh8*, CII assembly).
     * **Class II (`4` Aerobic OXPHOS Secondary-Loss Controls):** `PF02790` (*COX2_TM*, CIV), `PF04442` (*COX11*/*CtaG*, CIV), `PF02104` (*SURF1*, CIV), and `PF01127` (*SDHC*/*SdhCyt*, CII).
     * **Class III (`5` Bacterial Ecological and Cell-Cycle Switch Markers):** `PF11761` (*CbiG_mid*, ancestral anaerobic B12 lost on the `H2` stem), `PF06213` (*CobT*, aerobic B12), `PF12556` (*CobS_N*, aerobic B12), `PF07345` (*ATPaseInh_Zeta*, F1-ATPase inhibitory subunit zeta), and `PF07750` (*GcrA*, asymmetric cell-cycle regulator).

2. **Exhaustive Pfam `--cut_ga` Scan Across 324 Cellular Proteome Entries (`Cohort A` + `Cohort B`):**
   * Scan all `306` unique cellular proteomes covering `221` Cohort A entries (all `55` GTDB v232 *Magnetococcia* [`34` Tier-1 + `21` Tier-2], `36` Crown Alphaproteobacteria, `40` bacterial outgroups, `23` Archaea, and `67` eukaryotes comprising `59` aerobic mitochondriate eukaryotes, `7` anaerobic reduced-MRO protists, and `1` amitochondriate negative control *Monocercomonoides exilis*) plus `103` Cohort B entries (`18` held-out Tier-1 *Magnetococcia*, `24` base-genus-disjoint Crown Alphaproteobacteria, `19` bacterial outgroups across `10` new phyla, `8` disjoint Archaea, and `34` disjoint-genus eukaryotes).
   * Always pass a real temporary `.faa` file (never stdin `-`) to `hmmsearch --cut_ga` for multi-HMM libraries, assert exit code `0`, and compute two-sided Fisher's exact tests comparing Crown Alphaproteobacteria vs. *Magnetococcia* in both cohorts (`results/h2_oxphos_ecology/h2_oxphos_ecology_cohort_prevalence.tsv`).

3. **Contrast Class I Innovations Against Class II Secondary-Loss Controls and Class III Ecological Polarity:**
   * Verify that genuine secondary loss in microaerophilic *Magnetococcia* (Class II: *COX2_TM*, *COX11*, *SURF1*, *SDHC*) leaves a clear ancestral signature of `10–55%` prevalence across diverse bacterial outgroup phyla.
   * Contrast this with Class I multi-complex OXPHOS innovations: `0/55` *Magnetococcia*, `0/31` Archaea, `0/1` *Monocercomonoides*, and `0/59` bacterial outgroups across all five strictly Alpha-exclusive domains (`PF09326`, `PF05071`, `PF04800`, `PF07542`, `PF04588`) plus `1/59` outgroups for *COQ9* and *SDHAF4*, vs. `71–100%` prevalence in Crown Alphaproteobacteria (`p <= 2.3e-06` in disjoint Cohort B).
   * Confirm the bi-directional bacterial ecological flip (Class III): ancestral anaerobic B12 (*CbiG_mid*) retained in `35/55` (`63.6%`) *Magnetococcia* and `13/59` outgroups but lost on the `H2` stem (`1/36` Cohort A, `0/24` Cohort B Crown Alpha), replaced by switching to aerobic B12 (*CobT*, *CobS_N*) and gaining F1-ATPase inhibitor zeta and *GcrA* (`0/55` *Magnetococcia*, `0–1/59` outgroups vs. `69–92%` Crown Alpha).

4. **Single-Gene `IQ-TREE 3` PMSF `LG+C20+F+G4` Phylogenies with Pure Unrooted `.treefile` Bipartition Audits:**
   * For all `11` mitochondrial Class I + Class II markers, align with `MAFFT --auto`, trim with `BMGE` (`-m BLOSUM30 -h 0.55 -g 0.5`, falling back to `ClipKIT smart-gap` if `< 60` columns), and infer two-step PMSF `LG+C20+F+G4` trees (`1,000` SH-aLRT + `1,000` UFBoot, thread/memory limits read from `config/config.yaml`) via `IQ-TREE 3`.
   * Audit support values strictly as **unrooted bipartitions directly on `.treefile`** (never calling `dendropy.Tree.reroot_at_edge()`, which shifts branch-support labels across rerooted edges) and guard against the unrooted complement-side bug when testing for non-Alphaproteobacterial HGT (`results/h2_oxphos_ecology/h2_oxphos_ml_tree_validation.tsv`).

## Reproducible Execution Command

```bash
conda activate mito_origin
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 python3 scripts/14c_h2_oxphos_and_ecology_validation.py --config config/config.yaml
```
