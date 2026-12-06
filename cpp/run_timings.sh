#!/bin/bash
# Run from this folder after building build (-DPD_CUDA=ON) and build-sp (-DPD_CUDA=ON -DPD_SINGLE=ON);
# see README.md, "Run times of the paper". Finished runs are skipped, so it can be restarted.
# Examples 2-4, one run at a time:
# GPU single, GPU double, then CPU (all cores). Schemes: standard; Q4-R with pair weights;
# Q4-R with pair weights and active-only breaking tests.
cd "$(dirname "$0")"
mkdir -p runs
for suite in gpu-sp gpu-dp cpu; do
  case $suite in
    gpu-dp) B=build/pdfracture;    X=--gpu ;;
    gpu-sp) B=build-sp/pdfracture; X=--gpu ;;
    cpu)    B=build/pdfracture;    X= ;;
  esac
  mkdir -p runs/$suite
  for ex in 2 3 4; do
    for model in BB LPS; do
      for v in standard reduced reduced-ao; do
        case $v in
          standard)   A="--scheme standard" ;;
          reduced)    A="--scheme reduced --pair-weights" ;;
          reduced-ao) A="--scheme reduced --pair-weights --active-only" ;;
        esac
        out=runs/$suite/Ex$ex-$model-$v
        [ -f "$out.json" ] && continue
        echo "$(date '+%F %T') start $suite Ex$ex $model $v" >> runs/progress.log
        $B --example $ex --model $model $A --out $out --no-3d --slice $out-slice.csv $X > $out.log 2>&1
        rc=$?
        echo "$(date '+%F %T') done  $suite Ex$ex $model $v (rc $rc): $(grep -o '"run_s": [0-9.]*' $out.json 2>/dev/null)" >> runs/progress.log
      done
    done
  done
done
echo "ALL DONE" >> runs/progress.log
