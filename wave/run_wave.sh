#!/usr/bin/env bash
# Wave example: Gaussian pulse in a periodic box, compared with the exact solution of the
# continuous model (see ../cpp/src/pdwave.cpp and wave_error.py).
#
# Runs pdwave for BB-PD and LPS, both influence functions, m = 3 to 6, and the standard scheme,
# Q4 and Q4-R, then computes the errors into $OUT/errors.csv. Existing runs are skipped.
#
# Environment:
#   PDWAVE    the pdwave executable          (default ../cpp/build/pdwave)
#   THREADS   OpenMP threads                 (default 4)
#   SIGMAS    pulse widths, in horizons      (default "0.5 1 dx"; dx: one grid spacing, 1/m)
#   LPS_NU    Poisson's ratios of LPS        (default "1/3 1/4")
#   OUT       output folder                  (default results)
#   NICE      prefix for the runs, e.g. "nice -n 10"
#
# Run from this folder:  ./run_wave.sh
set -euo pipefail
cd "$(dirname "$0")"
PDWAVE=${PDWAVE:-../cpp/build/pdwave}
THREADS=${THREADS:-4}
SIGMAS=${SIGMAS:-"0.5 1 dx"}
LPS_NU=${LPS_NU:-"1/3 1/4"}
OUT=${OUT:-results}
NICE=${NICE:-}
PY=${PYTHON:-python}

for sigma in $SIGMAS; do
  dir=$OUT/sigma-$sigma
  mkdir -p "$dir"
  prefixes=()
  for omega in gauss const; do
    for spec in "BB:1/4" $(for nu in $LPS_NU; do echo "LPS:$nu"; done); do
      model=${spec%%:*}
      nu=${spec#*:}
      tag=$model
      [ "$model" = LPS ] && [ "$nu" != "1/3" ] && tag=$model-nu${nu/\//}
      for m in 3 4 5 6; do
        for scheme in standard full reduced; do
          p=$dir/$tag-$omega-$scheme-M$m
          prefixes+=("$p")
          [ -f "$p.json" ] && continue
          s=$sigma
          [ "$sigma" = dx ] && s=$(awk -v m="$m" 'BEGIN { printf "%.17g", 1 / m }')
          $NICE "$PDWAVE" --model "$model" --nu "$nu" --omega "$omega" --scheme "$scheme" --m "$m" \
            --sigma "$s" --threads "$THREADS" --quadrature ../quadrature --out "$p" | tail -1
        done
      done
    done
  done
  rm -f "$dir/errors.csv"
  $NICE "$PY" wave_error.py "${prefixes[@]}" --table "$dir/errors.csv"
done
