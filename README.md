# PDKernelQuadrature

Manuscript, figures and data for the paper

> **Kernel-adapted quadratures with reduced integration for three-dimensional peridynamics**
> M. Sotudeh, F. Mossaiby (corresponding author)
> Target journal: *Computational Mechanics* (Springer)

The paper builds quadrature rules for complete spherical horizons on the uniform grid, as a
replacement for the partial-volume nodal sums of the standard meshfree scheme. The weights are
positive and follow from exactness conditions on a basis adapted to the kernel of each model:
Cartesian monomials divided by r³ for the bond-based (BB) model and by r² for the ordinary
state-based linear peridynamic solid (LPS; OSB in some file names), of degree 2 (Q2) or 4 (Q4).
The influence function (constant or Gaussian) is built into the exactness conditions, so each
model and influence function has its own weights. The Q2 weights have minimum norm. For Q4 of both
models, the weights left free by the exactness conditions are chosen to minimize the dispersion
error relative to the standard scheme, for seven plane waves along [100], [110] and [111] and
wavenumbers up to pi/delta. Reduced rules (Q2-R, Q4-R) put nonzero weights on a symmetric subset of
the family only, selected by a systematic search and checked for soft modes. The rules are tested
on the dispersion of plane waves, on a wave pulse in a periodic cube with an exact solution, and on
three dynamic fracture problems in 3D.

## Quadrature weights

The points and weights of all rules are in [`quadrature/`](quadrature/): Q2 and Q4 for BB and
LPS, for the constant and the Gaussian influence function, full and reduced, for
horizon-to-spacing ratios m = δ/Δx = 3, 4, 5 and 6.

| to | use |
|---|---|
| read the weights | [`weights-tables.pdf`](quadrature/weights-tables.pdf) (LaTeX source [`weights-tables.tex`](quadrature/weights-tables.tex)) or [`weights-tables.md`](quadrature/weights-tables.md): one table per model and node set, one row per symmetry class |
| load them in a code | [`csv/<BB|LPS>-<const|gauss>-<Full|Reduced>-M<m>.csv`](quadrature/csv/): one row per node, columns `a,b,c,w_Q2,w_Q4`; or [`quadrature-rules.json`](quadrature/quadrature-rules.json): all rules in one file |
| derive them | [`select_reduced.py`](quadrature/select_reduced.py) (reduced subsets), then [`derive_rules.py`](quadrature/derive_rules.py) (Python 3 with numpy and scipy) |
| check them | [`check_rules.py`](quadrature/check_rules.py) (Python 3, standard library only) |

Conventions: the node offsets ⟨a, b, c⟩ are integers in units of the grid spacing Δx, relative to the
source node, which is not a quadrature point itself. The weights are normalized by the cell volume:
multiply them by Δx³. A rule approximates the integral of ω(r) f by the sum of w_j ω(r_j) f(x_j),
so the influence function is still evaluated at the nodes. In a code that uses the standard
meshfree scheme, replace the factor β_ij V_j of each node j in a complete horizon by its weight
w_j, taken from the rule of the model and influence function in use. Nodes of a family that are missing
from the subset of a reduced rule have zero weight (in the reduced files, a weight of 0). For example, in Python:

```python
import json
rules = {r["name"]: r for r in json.load(open("quadrature/quadrature-rules.json"))["rules"]}
rule = rules["LPS-gauss-Reduced-M4"]             # <BB|LPS>-<const|gauss>-<Full|Reduced>-M<3..6>
dx = 0.25e-3
for (a, b, c), w in zip(rule["nodes"], rule["weights"]["Q4"]):
    xi = (a * dx, b * dx, c * dx)                # bond vector to the family node
    w_j = w * dx ** 3                            # replaces beta_ij V_j
```

See [`quadrature/README.md`](quadrature/README.md) for how the weights are derived and checked.

## Contents

```
paper/
  main.tex, main.bib     manuscript (Springer Nature sn-jnl) and bibliography
  sn-jnl.cls, sn-mathphys-num.bst   Springer Nature class and reference style
  highlights.tex         highlights for submission
  notes.md               argument sheet, outline, open questions for the authors
  notation.md            terms and symbols used in the paper
  Figures/
    *.tex                TikZ sources of the schematics (standalone)
    *.plt                gnuplot scripts of the plots
    *.pdf, *.eps         built figures, used by main.tex
    data/dispersion/     dispersion errors, BB and LPS, both influence functions, m = 3..6, full and
                         reduced rules (written by dispersion/dispersion.py); LPS with nu = 1/3, and
                         nu = 1/4 in nu-0.25/ (drawn in lighter shades in the same panels)
    data/damage/         damage fields of Examples 2-4, standard scheme and Q4-R (GPU, double precision)
    data/wave/           error against cost of the pulse test (written by wave/plot_data.py)
quadrature/               supplementary data: points and weights of the Q2 and Q4 rules of BB and
                          LPS, both influence functions, full and reduced, m = 3..6 (PDF and Markdown tables, CSV, JSON), the Python
                          code that derives them and a check script; see its README
dispersion/               dispersion.py, the Python code of Example 1 (dispersion errors);
                          off_axis.py (waves along [110] and [111]) and calibrated.py (standard
                          scheme of BB-PD with the micromodulus calibrated on the discrete family)
wave/                     the pulse test with an exact solution: run_wave.sh (runs of pdwave),
                          wave_error.py (exact solution and errors), time_wave.sh and
                          timing_table.py (run times); results/ holds the errors and run
                          summaries; see its README
cpp/                      C++/OpenMP code of all four examples and of the pulse test (pdwave),
                          with an optional CUDA engine;
                          run_examples.sh reproduces the results, run_timings.sh the run-time
                          table; box-results/ holds the summaries and mid-thickness damage of the
                          paper's runs; see its README
```

The full 3D output of the fracture runs is not in the repository; `cpp/run_examples.sh` writes it.

## Building

The manuscript needs a TeX distribution with pdflatex, bibtex and the `stix2` and `zi4` fonts
(MiKTeX or TeX Live):

```
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
```

The figures are already built. To rebuild them, run from `paper/Figures`:

```
pdflatex Horizon-Grid                          # each TikZ schematic
gnuplot -e "m=3" Dispersion.plt                # dispersion plot, Gaussian influence function (PDF)
gnuplot -e "m=3; om='const'" Dispersion.plt    # the same with a constant influence function
gnuplot -e "m=3; rel=1" Dispersion.plt         # relative-error version; add fmt='eps' for EPS
```

The plots use the STIX Two Text font through gnuplot's cairo terminals.

## Data format

Dispersion files (`data/dispersion/<BB|LPS>-<const|gauss>-<Full|Reduced>-M<m>.csv`) hold the
wavenumber k [1/m], the errors omega - omega_h of the standard scheme and of the Q2 and Q4 rules
for longitudinal and then transverse waves, and the exact omega of both waves, all divided by the
bar wave speed c0 = sqrt(E/rho), so they are in 1/m. The horizon is delta = 1 mm for every m, and
the grid spacing is delta/m. `summary.csv` holds the mean |error| over 0 < k <= pi/delta (paper,
summary table of Example 1). To regenerate them: `python dispersion/dispersion.py` (needs numpy),
and `python dispersion/dispersion.py --nu 1/4` for the LPS files in `nu-0.25/`, which the
dispersion plots also read.

`data/dispersion/off-axis.csv` (from `python off_axis.py > off-axis.txt` in `dispersion/`) holds,
for waves along [100], [110] and [111] (L, and T polarized along [010]; [001] and [1-10]; [1-10]),
the mean |error| of every rule, its ratio to the standard scheme and the share of wavenumbers at
which it exceeds the standard error. `data/dispersion/calibrated.csv` (from `python calibrated.py`)
holds the mean |error| along [100] of the standard scheme of BB-PD with the continuum micromodulus
and with the micromodulus calibrated on the discrete family (c_cal / c is given).

Damage files (`data/damage/Ex<n>-<BB|OSB>-<standard|reduced>.csv`; OSB is LPS) hold x [mm],
y [mm] and the damage on the mid-thickness plane; the first line names the source run. They are
the `-slice.csv` files of `cpp/box-results/gpu-dp/`. The files `Ex2-*-reduced-single.csv` are the
single-precision runs of Example 2 with Q4-R, from `cpp/box-results/gpu-sp/`, for the precision
figure (`Example2-Precision.plt`, which needs `paste` on the path, e.g. from Git Bash). To redraw the
figures: `gnuplot Example2-Damage.plt` (EPS) or `gnuplot -e "fmt='pdf'" Example2-Damage.plt`, from
`paper/Figures`.

## Still to do

- Make the repository public once the paper is accepted.
