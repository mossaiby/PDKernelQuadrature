#!/bin/bash
# Runs all examples of the paper. Run from this folder after building (see README.md):
#
#   ./run_examples.sh              # Example 1, then Examples 2-4 on the CPU
#   PD_GPU=1 ./run_examples.sh     # Examples 2-4 on the GPU (build with -DPD_CUDA=ON)
#   PD_EXAMPLES="3 4" ./run_examples.sh   # only some of the fracture examples
#
# Outputs: results/Ex<n>-<model>-<scheme>.{csv,json} and -slice.csv, the dispersion data in
# ../paper/Figures/data/dispersion and the mid-thickness damage in ../paper/Figures/data/damage
# (Ex<n>-<BB|OSB>-<standard|reduced>.csv, read by the gnuplot scripts of the figures).
set -euo pipefail
cd "$(dirname "$0")"
BUILD=${PD_BUILD:-build}
EXAMPLES=${PD_EXAMPLES:-"1 2 3 4"}
GPU=${PD_GPU:+--gpu}
mkdir -p results ../paper/Figures/data/damage

for ex in $EXAMPLES; do
  if [ "$ex" = 1 ]; then
    "$BUILD/pddispersion" | tee results/Ex1.log
    "$BUILD/pddispersion" --nu 1/4 | tee -a results/Ex1.log
    continue
  fi
  for model in BB LPS; do
    label=$model; [ "$model" = LPS ] && label=OSB   # file names of the damage figures
    for scheme in standard reduced; do
      pw=; [ "$scheme" != standard ] && pw=--pair-weights   # the paper's runs
      out=results/Ex$ex-$model-$scheme
      "$BUILD/pdfracture" --example "$ex" --model "$model" --scheme "$scheme" $pw --out "$out" \
        --slice "../paper/Figures/data/damage/Ex$ex-$label-$scheme.csv" $GPU | tee "$out.log"
    done
  done
done

echo "Run times [s] (stepping only):"
grep -H '"run_s"' results/*.json | sed 's/.*results\/\(.*\)\.json: *"setup_s": [0-9.]*, "run_s": /\1 /'
