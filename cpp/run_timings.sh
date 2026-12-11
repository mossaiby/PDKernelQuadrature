#!/bin/bash
# Run from this folder after building build (-DPD_CUDA=ON) and build-sp (-DPD_CUDA=ON -DPD_SINGLE=ON);
# see README.md, "Run times of the paper". Finished runs are skipped, so it can be restarted.
# Examples 2-4, one run at a time:
# GPU single, GPU double, then CPU (all cores). Models: BB-PD, LPS at nu = 1/4 and LPS at nu = 1/3
# (PD_LPS_NU overrides the LPS ratios). Schemes: standard; Q4-R with pair weights; Q4-R with pair
# weights and active-only breaking tests. Outputs go to PD_RUNS (default runs).
cd "$(dirname "$0")"
RUNS=${PD_RUNS:-runs}
LPS_NU=${PD_LPS_NU:-"1/4 1/3"}
mkdir -p $RUNS
for suite in gpu-sp gpu-dp cpu; do
  case $suite in
    gpu-dp) B=build/pdfracture;    X=--gpu ;;
    gpu-sp) B=build-sp/pdfracture; X=--gpu ;;
    cpu)    B=build/pdfracture;    X= ;;
  esac
  mkdir -p $RUNS/$suite
  for ex in 2 3 4; do
    for model in BB LPS; do
      nus="1/4"; [ "$model" = LPS ] && nus=$LPS_NU
      for nu in $nus; do
        suffix=; [ "$nu" != 1/4 ] && suffix=-nu$(echo "$nu" | tr -d /)   # e.g. -nu13 for 1/3
        for v in standard reduced reduced-ao; do
          case $v in
            standard)   A="--scheme standard" ;;
            reduced)    A="--scheme reduced --pair-weights" ;;
            reduced-ao) A="--scheme reduced --pair-weights --active-only" ;;
          esac
          out=$RUNS/$suite/Ex$ex-$model$suffix-$v
          [ -f "$out.json" ] && continue
          echo "$(date '+%F %T') start $suite Ex$ex $model$suffix $v" >> $RUNS/progress.log
          $B --example $ex --model $model --nu $nu $A --out $out --no-3d --slice $out-slice.csv $X > $out.log 2>&1
          rc=$?
          echo "$(date '+%F %T') done  $suite Ex$ex $model$suffix $v (rc $rc): $(grep -o '"run_s": [0-9.]*' $out.json 2>/dev/null)" >> $RUNS/progress.log
        done
      done
    done
  done
done
echo "ALL DONE" >> $RUNS/progress.log
