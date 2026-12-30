# Methodology and Theoretical Framework

Determining which bacterial lineage gave rise to the mitochondrion (~1.6–2.0 billion years ago) is one of the most challenging deep-time phylogenetic inference problems in evolutionary biology. Over such timescales, standard phylogenetic pipelines routinely converge on **statistically well-supported (100% bootstrap) but biologically wrong topologies** because systematic modeling errors overwhelm the weak historical signal.

This document explains *why* deep mitochondrial phylogenetics is so error-prone, how this pipeline is explicitly engineered to diagnose and falsify artifacts, and how each analytical stage works.

---

## 1. The Five Core Pitfalls Over ~2 Billion Years of Evolution

### 1.1 Compositional Heterogeneity (The GARP vs. FYMINK Trap)
Organismal genomic GC content drives strong amino acid biases in protein-coding genes:
* **GC-rich genomes** (most free-living Alphaproteobacteria, *Magnetococcia*, *Iodidimonas*) enrich for **GARP** amino acids (`G, A, R, P`, encoded by GC-rich codons).
* **AT-rich genomes** (mitochondria, obligate intracellular *Rickettsiales* and *Holosporales*, and streamlined marine *Pelagibacterales*/SAR11 and *HIMB59*) independently enrich for **FYMINK** amino acids (`F, Y, M, I, N, K`, encoded by AT-rich codons).

Standard Markov substitution models (`LG+G4`, `LG+C60+F+G4`, and even Bayesian `CAT-GTR`) assume **stationarity**: equilibrium amino acid frequencies are constant across the entire tree. When two unrelated clades independently drift toward high FYMINK content, stationary models minimize substitutions by falsely grouping them together—producing the classic **Mitochondria + *Rickettsiales*/*Pelagibacterales*** compositional artifact.

### 1.2 Site-Specific Constraints, Saturation, and Long-Branch Attraction (LBA)
Different sites in a protein experience radically different biochemical constraints (e.g., hydrophobic transmembrane cores vs. catalytic pockets vs. surface loops). Site-homogeneous models (`LG+F+G4`) apply the same 20-state stationary frequencies everywhere, underestimating multiple substitutions (homoplasy) at constrained sites and causing rapidly evolving lineages (mitochondria + fast intracellular bacteria + distant outgroups) to attract one another via **Long-Branch Attraction (LBA)**.

### 1.3 Heterotachy (Shift in Site Rates After Endosymbiosis)
When the protomitochondrion transitioned from a free-living bacterium into an obligate eukaryotic organelle, selective pressures changed dramatically across protein sites. Sites that were slow-evolving in free-living bacteria accelerated in mitochondria (and vice versa). Models assuming constant relative site rates across all branches (`+G4`) miss this **heterotachy**, distorting branch lengths and deep splits.

### 1.4 Paralogy, Endosymbiotic Gene Transfer (EGT), and Chimeric MAGs
* **Bacterial paralogs:** Key respiratory and translation markers have ancient paralogs in bacterial genomes (e.g., `aa3`-type `cox1`/`ctaD` vs. `bo3`/`cbb3` oxidases; `atp1`/`atpA` vs. `atpD`/`fliI`; `nad2`/`nad4`/`nad5` antiporter-like Complex I subunits). Accidental paralog mixing destroys deep topology.
* **MAG chimerism:** Uncultivated metagenome-assembled genomes (MAGs) are essential for sampling deep alphaproteobacterial diversity, but low-quality MAGs can be chimeric blends of multiple bacteria.

### 1.5 Eukaryotic Taxon-Sampling Bias
Animals and most fungi have ultra-fast, tiny mitochondrial genomes (~12–13 proteins) with extreme compositional and rate acceleration. Using them as proxies for the ancestral mitochondrion severely inflates LBA. In contrast, **Jakobid protists** (*Andalucia godoyi*, *Reclinomonas americana*, *Jakoba*, *Ophirina*) retain the slowest-evolving, most gene-rich, bacteria-like mitochondrial genomes known (63–84 CDS, bacterial-type RNA polymerase `rpoB`/`rpoC`, and intact bacterial ribosomal operons).

---

## 2. Pipeline Architecture (CPU-Only, Workstation-Ready, Configurable Threads and RAM)

All 17 stages ([`run_pipeline.sh`](../run_pipeline.sh), [`scripts/00`–`15`](../scripts/)) run entirely on standard CPUs without GPU hardware. By default, [`config/config.yaml`](../config/config.yaml) configures the modest workstation safety caps used during our primary and clean-room validation runs (`10` low-priority `nice -n 10` CPU threads, `RLIMIT_AS = 24 GiB` via [`scripts/resource_guard.py`](../scripts/resource_guard.py), and `iqtree3 -mem 20G`; peak actual RAM usage is ~10–14 GiB), while allowing researchers to lower or raise thread counts and memory limits freely for laptops or multi-core servers without altering biological conclusions. Beyond mtDNA supermatrix analyses (`Stages 01–08`), downstream stages extend falsification across Frontier Methods (`Stage 09`: `NONREV` Rootstrap, `2D-GFmix`, `Zero-Sum Potts DCA`), Nuclear-Encoded Metabolic EGT Proteomes (`Stage 10`), Mitochondrial `16S + 23S` rRNA DNA (`Stage 11`), 5-model Graft Surgery + `ASTRAL-IV` + Bayesian `PhyloBayes-MPI CAT-GTR+PPS` (`Stage 12`), archived exploratory v1 ASR thermometry (`Stage 13`, excluded from published reports), Whole-Class CSI Validation across all 56 GTDB v232 class *Magnetococcia* genomes (`Stage 14`), **Orthogonal Protein-Import and Processing Machinery H2 Validation** (`Stage 15`: `14b_trackD_protein_import_h2_validation.py` across 221 Cohort A + 103 taxon-disjoint Cohort B proteomes using `HMMER3`, `HH-suite3`, NCBI GFF3 synteny, `IQ-TREE 3`, and `PhyloBayes-MPI`), and **Multi-Complex OXPHOS Innovation, Aerobic Secondary-Loss Control, and Vitamin B₁₂ Switch Validation** (`Stage 16`: `14c_h2_oxphos_and_ecology_validation.py` scanning 16 official EBI Pfam-A HMMs across all 306 unique proteomes plus 11 unrooted single-gene `IQ-TREE 3` PMSF `LG+C20+F+G4` phylogenies). See [`SUMMARY.md`](../SUMMARY.md) and [`docs/AUDIT_AND_LIMITATIONS.md`](AUDIT_AND_LIMITATIONS.md) for complete stage-by-stage audit logs.

```
GTDB v232 (878,998 bacterial genomes)     NCBI RefSeq Organelles (23 slow eukaryotes, 7 Jakobids)
              │                                                   │
              ▼  [01_select_taxa.py]                              ▼
    Balanced panel covering ALL 31 named               Anchor on slow-evolving, gene-rich
    Alphaproteobacteria orders, 20 major               Jakobids + deep eukaryotic supergroups
    uncultured orders, Iodidimonas, Magnetococcia,
    c__MNWR01, and Gamma/Zeta outgroups
              │                                                   │
              └───────────────────┬───────────────────────────────┘
                                  ▼  [02_fetch_proteomes.py]
               NCBI Datasets CLI + Prodigal fallback for unannotated MAGs
                                  │
                                  ▼  [03_extract_align_qc.py]
            Two-round competitive HMMER3 -> MAFFT L-INS-i -> Single-gene ML QC
            (MAD outlier pruning + mito coherence) -> BMGE (BLOSUM30) and ClipKIT
                                  │
                                  ▼  [04_diagnostics_and_bias.py]
            GARP/FYMINK, RCFV, chi-square stationarity, AA-PCA, per-site comp-het
            stripping (10%–40%), SR4 and Dayhoff-6 recoding, compartment bias plots
                                  │
                                  ▼  [05_phylogenomic_inference.py]
            M1: LG+F+G4  |  M2a/b: LG+C60+F+G4 (Iterative PMSF)  |  M2c: ELM+C60+G4
            M3: GHOST LG+FO*H4 (heterotachy)  |  M4: ClipKIT  |  M5: Biophysical splits
            M6: Comp-strip (10–40%), Fast-strip (20–40%), SR4, Clade jackknifing
                                  │
                                  ▼  [06_hypothesis_tests_gfmix.py]
            Constrained ML optimization (H1–H9) -> IQ-TREE AU/KH/SH/wELW tests
            (Full LG+C60+F+G4 and GHOST) + Non-stationary GFmix (C60+F+G4+GFmix)
                                  │
                                  ▼  [07_simulation_and_rgc.py]
            Saturation curves + AliSim parametric simulation control + CSI scan + Jakobid synteny
                                  │
                                  ▼  [09_frontier_methods.py .. 12_model_pressure_tests.py]
            NONREV Rootstrap + 2D-GFmix + Zero-Sum Potts DCA | Nuclear-EGT | 16S+23S rRNA
            Frozen-Backbone Graft Surgery (3 Models) + ASTRAL-IV + PhyloBayes-MPI CAT-GTR + PPS Adequacy
                                  │
                                  ▼  [14_validate_magnetococcia_csis.py .. 14c_h2_oxphos_and_ecology_validation.py]
            All-56 Magnetococcia CSIs (nad11/rps4) | Protein-Import TimA->Mic60, Core6/5, MPP, Cohort B
            16-HMM Multi-Complex OXPHOS Innovations, Aerobic Loss Controls, and B12 Switch (11 PMSF C20 Trees)
                                  │
                                  ▼  [00_verify_data_manifest.py + 15/17/18]
            563-Record SHA-256 Verification -> 19 Published Figures -> 5 Offline HTML/PDF Reports -> Audit Gate
```

---

## 3. Why Each Control Matters

| Analytical Axis | Method / Tool | Artifact Directly Tested |
| :--- | :--- | :--- |
| **Baseline vs. Mixture** | `LG+F+G4` vs. `LG+C60+F+G4` (iterative PMSF) and `ELM+C60+G4` | Site-specific constraints and LBA; iterative PMSF prevents guide-tree inheritance bias |
| **Non-Stationary Composition** | **GFmix** (`C60+F+G4+GFmix`) | Branch-specific GARP↔FYMINK (GC/AT) compositional drift along every branch |
| **Heterotachy** | **GHOST** (`LG+FO*H4`) | Endosymbiosis-induced shifts in evolutionary rates across protein sites |
| **Compositional Site-Stripping** | Removing top 10%–40% $\chi^2$-divergent sites | Tests whether placement depends on AT/GC-biased columns (Martijn et al. 2018) |
| **Fast-Site Stripping** | Removing top 20%–40% fastest sites (`--rate`) | Tests saturation and rapid-evolution LBA |
| **Alphabet Recoding** | SR4 (`GTR+F+G4`) | Extreme compositional homogenization (interpreted cautiously per Hernandez and Ryan 2021) |
| **Biophysical Partitioning** | Soluble vs. Transmembrane; Ribosomal vs. Respiratory | Tests whether hydrophobic membrane-protein bias drives topology |
| **Clade Jackknifing** | Dropping *Rickettsiales*, all AT-rich clades, non-Jakobid mtDNAs, or *Magnetococcia* | Directly diagnoses pairwise clade attraction traps |
| **Formal Hypothesis Testing** | Constrained ML + AU / KH / SH / wELW + GFmix $\Delta\ln L$ | Quantitatively compares all major literature hypotheses (H1–H9) |
| **Parametric Simulation Control** | IQ-TREE 3 `AliSim` (empirical gap mask) | Measures true-positive recovery and LBA failure rate under controlled ground truth |
| **Orthogonal Non-Sequence Checks** | Conserved Signature Indels (CSIs) and Jakobid operon synteny | Independent discrete genomic markers immune to Markov substitution bias |
