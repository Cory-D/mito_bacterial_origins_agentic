---
name: conserved-signature-indel-bracket
description: Discover and exhaustively validate two-stage Conserved Signature Indels (CSIs) across whole GTDB classes with conserved-flank verification and HGT/truncation exception auditing.
---

# Whole-Class Conserved Signature Indel (CSI) Bracket Skill

Use this protocol (building on Radhey S. Gupta's CSI framework) to obtain **discrete, substitution-model-independent synapomorphies** that bracket a deep evolutionary branching point from *both* sides (pre-split Stage-1 indels + post-split Stage-2 indels), followed by **exhaustive validation across 100% of known species representatives** in the pivotal basal clade.

## Step-by-Step Procedure

1. **Initial Supermatrix-Panel CSI Discovery (`scripts/07_simulation_and_rgc.py`):**
   * Scan full-length, untrimmed `MAFFT L-INS-i` single-gene alignments (`*.clean.aln.faa`—*never* scan BMGE-trimmed alignments, which strip indel blocks!).
   * Partition taxa into four cladistic sets: `Focal` (e.g., Mitochondria), `Crown_Ingroup` (e.g., Crown Alphaproteobacteria), `Basal_Pivot` (e.g., *Magnetococcia*), and `Outgroups` (e.g., Beta/Gammaproteobacteria).
   * Identify both **Stage-1 synapomorphies** (`Focal + Crown_Ingroup + Basal_Pivot` share derived indel vs. `Outgroups`) and **Stage-2 synapomorphies** (`Focal + Crown_Ingroup` share derived indel while `Basal_Pivot + Outgroups` retain ancestral state).

2. **Whole-Class Exhaustive Validation (`scripts/14_validate_magnetococcia_csis.py`):**
   * Small sampling (`n = 3–5` species) of the `Basal_Pivot` clade can be misled by lineage-specific secondary loss. Extract **every species representative** of the `Basal_Pivot` class/order from GTDB metadata (e.g., all `56` `c__Magnetococcia` species across `16` families).
   * Download all assemblies via `datasets download genome accession`, run `Prodigal` on unannotated MAGs, extract target orthologs using Round-2 HMMs (`E < 1e-10`), and re-align de novo with `mafft --localpair --maxiterate 1000`.

3. **Mandatory Manual Flanking-Sequence and Exception Audit:**
   * Never accept column occupancy percentages blindly. Output ASCII alignment slices showing `>=10–12` nearest conserved (`>=50%` occupancy) flanking residues on both sides (`results/qc/magnetococcia_56_csi_alignment_slices.txt`).
   * Inspect **every single exception** individually:
     * *Truncated MAG contigs* (`---- | -------- | ----` spanning flanks) are missing data, not deletions.
     * *Non-homologous / frameshifted MAG ends* show scrambled flanking motifs and must be excluded from the complete-ortholog denominator.
     * *Inter-class Horizontal Gene Transfers (HGTs)* in single crown species carry unmistakable donor-clade flanking sequences (e.g., a Gammaproteobacterial `GLYVQG-ENPA` flank inside a single *Puniceispirillales* `nad11`).
