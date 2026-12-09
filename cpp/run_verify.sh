#!/bin/sh
# Patch test and quadratic-field test of Q4-R (paper, Section on the fracture examples), with the
# rule and the standard scheme meeting inside the body (--verify-mixed), for both models, m = 3 to 6,
# and both forms of the bond weights (node i's weight for both ends, and --pair-weights).
# Geometry of Example 3 on a coarse grid (dx = 0.15 mm). Writes verify.txt.
#
# Usage:  sh run_verify.sh [path to pdfracture]   (default build/pdfracture)
exe=${1:-build/pdfracture}
out=verify.txt
: > "$out"
for model in BB LPS; do
  for m in 3 4 5 6; do
    for pw in "" --pair-weights; do
      echo "=== $model, m = $m, Q4-R, ${pw:-weights of node i}" >> "$out"
      "$exe" --example 3 --model "$model" --scheme reduced --m "$m" --dx 0.15e-3 --verify-mixed $pw \
        | grep -v '^Example\|^bond' >> "$out"
    done
  done
done
