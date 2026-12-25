#!/usr/bin/env bash
# Timing of the wave runs on the box: 30 threads, sigma = delta, 3 repeats each.
cd "$(dirname "$0")"
PDWAVE=${PDWAVE:-../cpp/build/pdwave}
OUT=${OUT:-results/timing-box}
mkdir -p $OUT
log=$OUT/progress.log
for rep in 1 2 3; do
  for omega in gauss const; do
    for spec in "BB:1/4" "LPS:1/3" "LPS:1/4"; do
      model=${spec%%:*}; nu=${spec#*:}; tag=$model
      [ "$model" = LPS ] && [ "$nu" != "1/3" ] && tag=$model-nu${nu/\//}
      for m in 3 4 5 6; do
        for scheme in standard full reduced; do
          p=$OUT/$tag-$omega-$scheme-M$m-r$rep
          [ -f "$p.json" ] && continue
          $PDWAVE --model $model --nu $nu --omega $omega --scheme $scheme --m $m --sigma 1 \
            --threads 30 --quadrature ../quadrature --out $p > $p.log 2>&1
          echo "$(date '+%T') $p rc=$? $(grep -o '"run_s": [0-9.]*' $p.json)" >> $log
          rm -f $p.bin
        done
      done
    done
  done
done
echo ALLDONE >> $log
