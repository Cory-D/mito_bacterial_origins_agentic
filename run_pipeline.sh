#!/usr/bin/env bash
# End-to-end reproducible CPU-only pipeline for investigating the bacterial
# origin of mitochondria (strictly capped at <= 14 CPUs via config/config.yaml).
set -euo pipefail

CONFIG="${1:-config/config.yaml}"

echo "================================================================"
echo " Mitochondrial Origin Phylogenomic Pipeline (CPU-only, <=10 CPU)"
echo " Config: ${CONFIG}"
echo "================================================================"

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Ensure GFmix binaries are compiled
if [[ ! -x tools/gfmix/alpha_est_mix_rt ]]; then
  echo "[SETUP] Compiling GFmix C binaries..."
  (cd tools/gfmix && make CC="${CC:-gcc}" CFLAGS="-O3")
fi

# Download GTDB metadata if not cached locally
if [[ ! -f data/gtdb/bac120_metadata.tsv.gz ]]; then
  echo "[SETUP] Downloading GTDB latest bacterial metadata..."
  mkdir -p data/gtdb
  curl -L -o data/gtdb/bac120_metadata.tsv.gz \
    https://data.gtdb.ecogenomic.org/releases/latest/bac120_metadata.tsv.gz
fi

echo "[STEP 1/7] Selecting balanced GTDB taxa & slow-evolving eukaryotic mtDNAs..."
python3 scripts/01_select_taxa.py --config "${CONFIG}"

echo "[STEP 2/7] Fetching bacterial & mitochondrial proteomes..."
python3 scripts/02_fetch_proteomes.py --config "${CONFIG}"

echo "[STEP 3/7] Extracting, aligning, QC-filtering & concatenating core markers..."
python3 scripts/03_extract_align_qc.py --config "${CONFIG}"

echo "[STEP 4/7] Running compositional heterogeneity, recoding & bias diagnostics..."
python3 scripts/04_diagnostics_and_bias.py --config "${CONFIG}"

echo "[STEP 5/8] Running flagship multi-model phylogenomic inference..."
nice -n 10 python3 scripts/05_phylogenomic_inference.py --config "${CONFIG}"

echo "[STEP 6/8] Running 3-axis robustness suite (gene sets, clades, organisms)..."
nice -n 10 python3 scripts/05b_robustness_suite.py --config "${CONFIG}"

echo "[STEP 7/8] Running constrained AU tests & non-stationary GFmix evaluation..."
nice -n 10 python3 scripts/06_hypothesis_tests_gfmix.py --config "${CONFIG}"

echo "[STEP 8/9] Running saturation curves, AliSim simulations, RGC checks & plots..."
nice -n 10 python3 scripts/07_simulation_and_rgc.py --config "${CONFIG}"
python3 scripts/08_plot_trees_and_summary.py

echo "[STEP 9/9] Executing Frontier Methods 1–3 (NONREV rootstrap, 2D-GFmix, Potts DCA)..."
nice -n 10 python3 scripts/09_frontier_methods.py --config "${CONFIG}"

echo "================================================================"
echo " Pipeline complete! See RESULTS.md and results/ for all outputs."
echo "================================================================"
