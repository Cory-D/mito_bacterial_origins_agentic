#!/usr/bin/env bash
# End-to-end reproducible CPU-only pipeline for investigating the bacterial
# origin of mitochondria (strictly capped at <= 10 CPUs and <= 24 GiB RAM via
# config/config.yaml and scripts/resource_guard.py).
set -euo pipefail

CONFIG="${1:-config/config.yaml}"

echo "======================================================================"
echo " Mitochondrial Origin Phylogenomic Pipeline (CPU-only, <=10 CPU, <=24G)"
echo " Config: ${CONFIG}"
echo "======================================================================"

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=10

mkdir -p data results/{qc,diagnostics,figures,trees,perturbation,hypothesis_tests,simulations,frontier,trackB_nuclear_egt,trackC_rrna_dna,trackD_protein_import,pressure_tests,thermometer}

# Ensure GFmix C source (pinned commit aafc235) is cloned and compiled
if [[ ! -x tools/gfmix/alpha_est_mix_rt ]]; then
  if [[ ! -d tools/gfmix ]]; then
    echo "[SETUP] Cloning TheBrownLab/gfmix (pinned commit aafc235)..."
    mkdir -p tools
    git clone https://github.com/TheBrownLab/gfmix.git tools/gfmix
    (cd tools/gfmix && git checkout aafc235)
  fi
  echo "[SETUP] Compiling GFmix C binaries..."
  CC_BIN="${CC:-$(command -v gcc || command -v x86_64-conda-linux-gnu-gcc || command -v cc)}"
  (cd tools/gfmix && make CC="${CC_BIN}" CFLAGS="-O3")
fi

# Download GTDB v232 bacterial metadata if not cached locally
if [[ ! -f data/gtdb/bac120_metadata.tsv.gz ]]; then
  echo "[SETUP] Downloading GTDB v232 bacterial metadata..."
  mkdir -p data/gtdb
  curl -L -o data/gtdb/bac120_metadata.tsv.gz \
    https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_metadata_r232.tsv.gz
fi

echo "[STAGE 01/16] Selecting balanced GTDB v232 taxa & 23 slow-evolving mtDNAs..."
python3 scripts/01_select_taxa.py --config "${CONFIG}"

echo "[STAGE 02/16] Fetching core bacterial & mitochondrial proteomes..."
python3 scripts/02_fetch_proteomes.py --config "${CONFIG}"

echo "[STAGE 03/16] Two-round competitive HMMER3, MAFFT L-INS-i, ML QC & trimming..."
nice -n 10 python3 scripts/03_extract_align_qc.py --config "${CONFIG}"

echo "[STAGE 04/16] Compositional heterogeneity, recoding & biophysical diagnostics..."
python3 scripts/04_diagnostics_and_bias.py --config "${CONFIG}"

echo "[STAGE 05/16] Flagship multi-model phylogenomic inference (M1-M4)..."
nice -n 10 python3 scripts/05_phylogenomic_inference.py --config "${CONFIG}"

echo "[STAGE 06/16] 29-run 3-axis robustness suite (gene sets, clades, organisms)..."
nice -n 10 python3 scripts/05b_robustness_suite.py --config "${CONFIG}"

echo "[STAGE 07/16] Constrained H1-H10 AU tests, GHOST & non-stationary 1D-GFmix..."
nice -n 10 python3 scripts/06_hypothesis_tests_gfmix.py --config "${CONFIG}"

echo "[STAGE 08/16] Saturation curves, AliSim simulations, CSI scan & Jakobid synteny..."
nice -n 10 python3 scripts/07_simulation_and_rgc.py --config "${CONFIG}"
python3 scripts/08_plot_trees_and_summary.py

echo "[STAGE 09/16] Frontier Methods 1-3 (NONREV rootstrap, 2D-GFmix, Zero-Sum Potts DCA)..."
nice -n 10 python3 scripts/09_frontier_methods.py --config "${CONFIG}"

echo "[STAGE 10/16] Track B Pressure Test: Nuclear-Encoded EGT Mitochondrial Proteome..."
nice -n 10 python3 scripts/10_trackB_nuclear_egt.py --config "${CONFIG}"

echo "[STAGE 11/16] Track C Pressure Test: 16S + 23S rRNA Non-Coding DNA..."
nice -n 10 python3 scripts/11_trackC_rrna_dna.py --config "${CONFIG}"

echo "[STAGE 12/16] Graft Surgery (5 model families), ASTRAL-IV & PhyloBayes-MPI CAT-GTR+PPS..."
nice -n 10 python3 scripts/12_model_pressure_tests.py --config "${CONFIG}"

echo "[STAGE 13/16] Exploratory Ancestral Molecular Thermometer Audit (ASR)..."
nice -n 10 python3 scripts/13_ancestral_thermometer.py --config "${CONFIG}"

echo "[STAGE 14/16] All-56 GTDB v232 Magnetococcia Whole-Class CSI Validation..."
nice -n 10 python3 scripts/14_validate_magnetococcia_csis.py

echo "[STAGE 15/16] Track D: Orthogonal Protein Import & Processing Machinery H2 Validation..."
nice -n 10 python3 scripts/14b_trackD_protein_import_h2_validation.py --config "${CONFIG}"

echo "[STAGE 16/16] Verifying SHA-256 data manifest & rendering verified figures (fig1-fig12, gen_fig1-gen_fig5)..."
python3 scripts/00_verify_data_manifest.py --verify
python3 scripts/15_generate_hero_csi_figure.py

echo "======================================================================"
echo " Pipeline complete! See SUMMARY.md, RESULTS.md, and results/figures/."
echo "======================================================================"
