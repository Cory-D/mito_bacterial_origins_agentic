#!/usr/bin/env bash
# End-to-end reproducible CPU-only pipeline for investigating the bacterial
# origin of mitochondria (defaults to 10 threads and a 24 GiB RAM safety cap via
# config/config.yaml and scripts/resource_guard.py; configurable for any machine).
set -euo pipefail

CONFIG="${1:-config/config.yaml}"
CFG_CPUS="$(awk '/^  max_cpus:/{print $2; exit}' "${CONFIG}" 2>/dev/null || true)"
CFG_CPUS="${CFG_CPUS:-10}"

echo "======================================================================"
echo " Mitochondrial Origin Phylogenomic Pipeline (CPU-only, config=${CONFIG})"
echo " Configured max_cpus: ${CFG_CPUS} (adjust compute.* in ${CONFIG} as desired)"
echo "======================================================================"

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${CFG_CPUS}}"

mkdir -p data results/{qc,diagnostics,figures,trees,perturbation,hypothesis_tests,simulations,frontier,trackB_nuclear_egt,trackC_rrna_dna,trackD_protein_import,h2_oxphos_ecology,pressure_tests,thermometer}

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

echo "[STAGE 01/17] Selecting balanced GTDB v232 taxa and 23 slow-evolving mtDNAs..."
python3 scripts/01_select_taxa.py --config "${CONFIG}"

echo "[STAGE 02/17] Fetching core bacterial and mitochondrial proteomes..."
python3 scripts/02_fetch_proteomes.py --config "${CONFIG}"

echo "[STAGE 03/17] Two-round competitive HMMER3, MAFFT L-INS-i, ML QC and trimming..."
nice -n 10 python3 scripts/03_extract_align_qc.py --config "${CONFIG}"

echo "[STAGE 04/17] Compositional heterogeneity, recoding and biophysical diagnostics..."
python3 scripts/04_diagnostics_and_bias.py --config "${CONFIG}"

echo "[STAGE 05/17] Flagship multi-model phylogenomic inference (M1-M4)..."
nice -n 10 python3 scripts/05_phylogenomic_inference.py --config "${CONFIG}"

echo "[STAGE 06/17] 29-run 3-axis robustness suite (gene sets, clades, organisms)..."
nice -n 10 python3 scripts/05b_robustness_suite.py --config "${CONFIG}"

echo "[STAGE 07/17] Constrained H1-H10 AU tests, GHOST and non-stationary 1D-GFmix..."
nice -n 10 python3 scripts/06_hypothesis_tests_gfmix.py --config "${CONFIG}"

echo "[STAGE 08/17] Saturation curves, AliSim simulations, CSI scan and Jakobid synteny..."
nice -n 10 python3 scripts/07_simulation_and_rgc.py --config "${CONFIG}"
python3 scripts/08_plot_trees_and_summary.py

echo "[STAGE 09/17] Frontier Methods 1-3 (NONREV rootstrap, 2D-GFmix, Zero-Sum Potts DCA)..."
nice -n 10 python3 scripts/09_frontier_methods.py --config "${CONFIG}"

echo "[STAGE 10/17] Nuclear-Encoded EGT Mitochondrial Proteome Pressure Test..."
nice -n 10 python3 scripts/10_trackB_nuclear_egt.py --config "${CONFIG}"

echo "[STAGE 11/17] 16S + 23S rRNA Non-Coding DNA Pressure Test..."
nice -n 10 python3 scripts/11_trackC_rrna_dna.py --config "${CONFIG}"

echo "[STAGE 12/17] Graft Surgery (5 model families), ASTRAL-IV and PhyloBayes-MPI CAT-GTR+PPS..."
nice -n 10 python3 scripts/12_model_pressure_tests.py --config "${CONFIG}"

echo "[STAGE 13/17] Exploratory Ancestral Molecular Thermometer Audit (ASR)..."
nice -n 10 python3 scripts/13_ancestral_thermometer.py --config "${CONFIG}"

echo "[STAGE 14/17] All-56 GTDB v232 Magnetococcia Whole-Class CSI Validation..."
nice -n 10 python3 scripts/14_validate_magnetococcia_csis.py

echo "[STAGE 15/17] Orthogonal Protein Import and Processing Machinery H2 Validation..."
nice -n 10 python3 scripts/14b_trackD_protein_import_h2_validation.py --config "${CONFIG}"

echo "[STAGE 16/17] Multi-Complex OXPHOS Innovation, Aerobic B12 Switch and Secondary-Loss Control..."
nice -n 10 python3 scripts/14c_h2_oxphos_and_ecology_validation.py --config "${CONFIG}"

echo "[STAGE 17/17] Verifying SHA-256 data manifest and rendering verified figures (fig1-fig13, gen_fig1-gen_fig6)..."
python3 scripts/00_verify_data_manifest.py --verify
python3 scripts/15_generate_hero_csi_figure.py

echo "======================================================================"
echo " Pipeline complete! See SUMMARY.md, RESULTS.md, and results/figures/."
echo "======================================================================"
