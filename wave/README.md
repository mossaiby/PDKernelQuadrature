# Wave test with an exact solution

Supplementary code for Section "A wave with an exact solution" of the paper.

A Gaussian displacement pulse, at rest at the start, travels through a periodic cube of edge
8 delta (delta = 1 mm), on grids with m = 3 to 6. Every node has a complete horizon and uses one
scheme: the standard scheme, Q4 or Q4-R. The C++ driver `pdwave` (`../cpp/src/pdwave.cpp`) uses
the force kernels of the fracture code, without bond breaking, and velocity Verlet.

`wave_error.py` computes the exact solution of the continuous model with the same horizon: every
Fourier mode of the periodic grid splits into a longitudinal and a transverse part, which oscillate
with the exact frequencies of the dispersion relations, multiplied by the exact amplification of
velocity Verlet for the same time step. The error u_h - u_ref is therefore the error of the
spatial discretization alone. With `--check` it also evolves the pulse with the Fourier symbol of
the discrete operator, which reproduces the C++ runs to about 1e-10 (a test of the code).

Files:

- `run_wave.sh`: all runs (BB-PD, LPS with nu = 1/3 and 1/4, both influence functions, m = 3 to
  6, three schemes, pulse widths delta, delta/2 and one grid spacing dx = delta/m, the last in `results/sigma-dx`), then the errors into `results/sigma-*/errors.csv`.
- `wave_error.py`: exact solution and errors.
- `plot_data.py`: plot data for `../paper/Figures/Wave-ErrorCost.plt` in `../paper/Figures/data/wave/`.
- `results/`: the error tables and the run summaries (`*.json`). The displacement files (`*.bin`)
  are not tracked. The run times in the summaries are from a laptop, not timing runs.
- `results/timing-box/`: the timing runs of the paper (CPU, 30 threads, pulse width delta, three
  repeats of each run), made with `time_wave.sh`. `timing_table.py` writes their medians to
  `run-times.csv` and `run-times.md`.

Usage, after building `pdwave` with the other examples (see `../cpp/README.md`):

```
cd wave
PDWAVE=../cpp/build/pdwave ./run_wave.sh
python plot_data.py
cd ../paper/Figures && gnuplot Wave-ErrorCost.plt
```

The whole set takes about 30 minutes on 4 CPU threads; the largest run (LPS, m = 6) evaluates
2.1e10 bonds.
