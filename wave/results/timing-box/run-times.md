# Run times of the wave runs on the CPU (30 threads), median of 3 runs [s]

Machine: 2 x Xeon E5-2678 v3, 30 cores, g++ 11.4 -O3 -march=native; pulse width delta, 80 steps.
Run time does not depend on the pulse width. Savings of Q4-R relative to the standard scheme.

| model | omega | m | standard | Q4 | Q4-R | saving |
|---|---|---|---|---|---|---|
| BB | gauss | 3 | 0.53 | 0.51 | 0.28 | 48% |
| BB | gauss | 4 | 2.57 | 2.65 | 1.38 | 47% |
| BB | gauss | 5 | 9.31 | 9.42 | 2.74 | 71% |
| BB | gauss | 6 | 22.95 | 23.05 | 7.62 | 67% |
| BB | const | 3 | 0.52 | 0.54 | 0.15 | 72% |
| BB | const | 4 | 2.68 | 2.55 | 0.58 | 78% |
| BB | const | 5 | 9.45 | 9.37 | 2.00 | 79% |
| BB | const | 6 | 22.91 | 22.92 | 4.46 | 81% |
| LPS nu=1/3 | gauss | 3 | 0.84 | 0.91 | 0.89 | -6% |
| LPS nu=1/3 | gauss | 4 | 4.50 | 4.43 | 1.67 | 63% |
| LPS nu=1/3 | gauss | 5 | 15.80 | 15.90 | 4.55 | 71% |
| LPS nu=1/3 | gauss | 6 | 39.72 | 39.64 | 11.69 | 71% |
| LPS nu=1/3 | const | 3 | 0.88 | 0.84 | 0.93 | -5% |
| LPS nu=1/3 | const | 4 | 4.39 | 4.46 | 1.78 | 60% |
| LPS nu=1/3 | const | 5 | 15.91 | 15.80 | 4.64 | 71% |
| LPS nu=1/3 | const | 6 | 39.75 | 39.60 | 6.04 | 85% |
| LPS nu=1/4 | gauss | 3 | 0.88 | 0.87 | 0.93 | -5% |
| LPS nu=1/4 | gauss | 4 | 4.59 | 4.36 | 1.60 | 65% |
| LPS nu=1/4 | gauss | 5 | 15.91 | 15.88 | 4.21 | 74% |
| LPS nu=1/4 | gauss | 6 | 39.74 | 39.70 | 12.25 | 69% |
| LPS nu=1/4 | const | 3 | 0.86 | 0.85 | 0.85 | 1% |
| LPS nu=1/4 | const | 4 | 4.48 | 4.41 | 1.65 | 63% |
| LPS nu=1/4 | const | 5 | 15.88 | 15.98 | 4.76 | 70% |
| LPS nu=1/4 | const | 6 | 39.74 | 39.70 | 6.07 | 85% |
