---
name: orthogonal-protein-import-h2-validation
description: Independently validate a post-Magnetococcia (H2) mitochondrial origin using bacterial-derived protein import/processing machinery (TimA->alpha-Mic60 chromosomal synteny bracket, competing-HMM mtHsp70 purity, feeder-decontaminated Core6/Core5 LG+C60+CAT-GTR AU tests, M16AB MPP phylogeny, and taxon-disjoint Cohort B replication).
---

# Orthogonal Protein Import and Processing Machinery Validation Skill

Use this protocol to independently corroborate deep mitochondrial placement (`H2`: post-*Magnetococcia*, sister to all crown Alphaproteobacteria) using **nuclear-encoded mitochondrial protein import, crista-bridging, and signal-processing machinery** across broad cellular diversity, completely avoiding mitochondrial-encoded (mtDNA) AT mutational drift and testing biological generalizability on an out-of-sample, base-genus-disjoint replication panel.

## Step-by-Step Procedure

1. **Two-Step Genomic and Chromosomal Synteny Bracket (`TimA -> alpha-Mic60`) (`scripts/14b_trackD_protein_import_h2_validation.py`):**
   * *Lower bracket (`TimA/Tim44`, `PF04280`):* Scan all `55` GTDB v232 `c__Magnetococcia` proteomes (`34` Tier-1 + `21` Tier-2), Crown Alphaproteobacteria, and outgroup phyla (domain `i-Evalue <= 1e-5` and length `>= 130` aa); verify chromosomal synteny (`NCBI GFF3`, `±3` flanking CDS) to separate ancestral vertical inheritance (`mltA–timA–Fe-S` operon) from sporadic non-syntenic outgroup HGTs.
   * *Upper bracket (`alpha-Mic60`, C-terminal mitofilin `HH-suite3` + `N-TM` gate):* Build C-terminal mitofilin HMMER3 and `HH-suite3` profiles (`Alpha_Mic60_Cterm.hhm` and `Euk_Mic60_Cterm.hhm`), sweep all bacterial proteomes permissively (`hmmsearch --max -E 25`), and evaluate top candidates with `hhmake` + `hhalign` plus an N-terminal transmembrane helix hydropathy gate (`Kyte-Doolittle >= 1.40` over an 18-aa window, length `>= 220` aa, `HHalign Prob >= 70%`). Confirm `0%` authentic `alpha-Mic60` across all `55` *Magnetococcia* vs. widespread retention in Crown Alphaproteobacteria locked inside the conserved `hemC/D–alpha-Mic60–hemY` heme-biosynthesis locus.

2. **Core6 QC Gate #1 — Competing-Profile `mtHsp70` Paralog Purity and Gupta ~24-aa Diderm CSI:**
   * Align all `PF00012` (`Hsp70/DnaK`) homologs across prokaryotes and eukaryotes, anchor Gupta's (1998) ~24-aa diderm N-terminal ATPase insertion, and train three competing profile-HMMs (`AlphaMag_DnaK`, `CytoER_EukHsp70`, `Cyano_DnaK`).
   * Require authentic mitochondrial `mtHsp70` calls to carry the diderm insertion, score `> +25` bits higher on `AlphaMag_DnaK` than `CytoER_EukHsp70` (excluding plastid `cpHsp70` and C-terminal `EEVD/KDEL/HDEL` retention motifs), and verify `0` authentic hits in the amitochondriate negative control *Monocercomonoides exilis*.

3. **Core6 Supermatrix, Co-Culture Feeder Quarantine (QC Gate #2), Marker-Disjoint `Core5_NoHsp70`, and Harmonized `H1`–`H8` AU Tests:**
   * Concatenate the 6 bacterial-origin import/motor markers (`Sam50/BamA`, `Oxa1/YidC`, `Tim44/TimA`, `Pam18/TimB`, `Mge1/GrpE`, `mtHsp70/DnaK`), keeping C-terminal `Sam50` barrel + 1 POTRA (`430` aa), using Swiss-Prot subfamily disambiguation (`Sam50` vs. plastid `Toc75`; `Oxa1` vs. `Cox18/Alb3`, and `< 610` aa length filtering in Cohort B), and trimming with `ClipKIT` (`-m kpic-gappy -g 0.80`).
   * Audit per-gene `Delta lnL`, Leave-One-Gene-Out 5-gene jackknifes, and automated co-culture feeder-bacterium screening (masking Tier-2 eukaryotic transcriptome sequences exhibiting both `> 55%` trimmed identity [`>= 50` shared sites] to a non-Alphaproteobacterial bacterial outgroup and `> 5` percentage points higher identity to that non-Alphaproteobacterial outgroup than to any Alphaproteobacterium/*Magnetococcia*, e.g., *Aliarcobacter* feeder `YidC` transcripts in anaerobic protist co-cultures).
   * Infer `LG+C60+F+G4` PMSF, `Dayhoff-6` (`-st MORPH -m MK+FQ+G4`), `10,000`-replicate RELL AU topology tests across the harmonized `H1`–`H8` hypothesis set (constrained topologies optimized under `LG+C20+F+G4 -fast` and scored under `LG+C60+F+G4` PMSF), strictly marker-disjoint `Core5_NoHsp70` (`0` marker overlap with the mtDNA, nuclear metabolic EGT, and rRNA panels), and 2-chain `PhyloBayes-MPI CAT-GTR+G4` (`260` cycles, burn-in `70`).

4. **Independent Matrix Processing Peptidase (`MPP`, `M16AB`: `PF00675 + PF05193`) Exclusion of Magnetococcia:**
   * Audit two-domain `M16AB` presence (`320–700` aa) and catalytic `HxxEH` vs. degenerate clamp motifs across Archaea (`0%`), *Magnetococcia* (`100%` Tier-1), Crown Alphaproteobacteria, and Eukaryotes, trimming with `ClipKIT` (`-m kpic-gappy -g 0.85`).
   * Infer the `LG+C60+F+G4` PMSF phylogeny and verify programmatically via `DendroPy` bipartitions that 100% of mitochondrial `MPPalpha/MPPbeta` (and Complex III `Core1/Core2`) sequences unite exclusively with Crown Alphaproteobacteria to the exclusion of all *Magnetococcia* sequences (`0` *Magnetococcia* inside the clade).

5. **Out-of-Sample Taxon-Disjoint `Cohort B` Biological Replication (`103` Proteomes):**
   * Re-execute `TimA`, `alpha-Mic60`, `mtHsp70`, `MPP`, and `Core6` `LG+C60+F+G4` PMSF + harmonized `H1`–`H8` AU tests on an independent biological panel with `0%` supermatrix taxon overlap (`18` held-out Tier-1 *Magnetococcia*, `24` disjoint-genus Crown Alphaproteobacteria, `19` bacteria across `10` new outgroup phyla, `8` disjoint Archaea, and `34` disjoint-genus EukProt v3 Eukaryotes).
