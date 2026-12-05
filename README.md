# PDKernelQuadrature

Manuscript, figures and data for the paper

> **Kernel-adapted quadratures with reduced integration for three-dimensional peridynamics**
> M. Sotudeh, F. Mossaiby (corresponding author)
> Target journal: *Computers & Mathematics with Applications* (Elsevier)

The paper builds quadrature rules for complete spherical horizons on the uniform grid, as a
replacement for the partial-volume nodal sums of the standard meshfree scheme. The weights are
positive and follow from exactness conditions on a basis of Cartesian monomials divided by the
squared bond length, of degree 0 (Q0) or 2 (Q2). Reduced rules (Q0-R, Q2-R) put nonzero weights
on a symmetric subset of the family only. The same weights serve the bond-based (BB) model and
the ordinary state-based linear peridynamic solid (OSB in the file names). The rules are tested on
the dispersion of plane waves and on three dynamic fracture problems in 3D.

## Quadrature weights

The points and weights of all rules are in [`quadrature/`](quadrature/): Q0 and Q2, full and
reduced, for horizon-to-spacing ratios m = δ/Δx = 3, 4, 5 and 6.

| to | use |
|---|---|
| read the weights | [`weights-tables.pdf`](quadrature/weights-tables.pdf) (LaTeX source [`weights-tables.tex`](quadrature/weights-tables.tex)) or [`weights-tables.md`](quadrature/weights-tables.md): one table per node set, one row per symmetry class |
| load them in a code | [`csv/Full-M<m>.csv`, `csv/Reduced-M<m>.csv`](quadrature/csv/): one row per node, columns `a,b,c,w_Q0,w_Q2`; or [`quadrature-rules.json`](quadrature/quadrature-rules.json): all rules in one file |
| derive them | [`derive_rules.py`](quadrature/derive_rules.py) (Python 3 with numpy) |
| check them | [`check_rules.py`](quadrature/check_rules.py) (Python 3, standard library only) |

Conventions: the node offsets ⟨a, b, c⟩ are integers in units of the grid spacing Δx, relative to the
source node, which is not a quadrature point itself. The weights are normalized by the cell volume:
multiply them by Δx³. In a code that uses the standard meshfree scheme, replace the factor
β_ij V_j of each node j in a complete horizon by its weight w_j. Nodes of a family that are missing
from a reduced set have zero weight. For example, in Python:

```python
import json
rules = {r["name"]: r for r in json.load(open("quadrature/quadrature-rules.json"))["rules"]}
rule = rules["Reduced-M4"]                       # Full-M3 ... Full-M6, Reduced-M3 ... Reduced-M6
dx = 0.25e-3
for (a, b, c), w in zip(rule["nodes"], rule["weights"]["Q2"]):
    xi = (a * dx, b * dx, c * dx)                # bond vector to the family node
    w_j = w * dx ** 3                            # replaces beta_ij V_j
```

See [`quadrature/README.md`](quadrature/README.md) for how the weights are derived and checked.

## Contents

```
paper/
  main.tex, main.bib     manuscript (elsarticle) and bibliography
  highlights.tex         highlights for submission
  notes.md               argument sheet, outline, open questions for the authors
  notation.md            terms and symbols used in the paper
  Figures/
    *.tex                TikZ sources of the schematics (standalone)
    *.plt                gnuplot scripts of the plots
    *.pdf, *.eps         built figures, used by main.tex
    data/dispersion/     dispersion errors, BB and LPS, both influence functions, m = 3..6, full and
                         reduced rules (written by dispersion/dispersion.py)
    data/damage/         damage fields of Examples 2-4, standard and reduced rules
quadrature/               supplementary data: points and weights of the Q0 and Q2 rules, full and
                          reduced, m = 3..6 (PDF and Markdown tables, CSV, JSON), the Python
                          code that derives them and a check script; see its README
dispersion/               dispersion.py, the Python code of Example 1 (dispersion errors)
```

The raw simulation output (four zip archives, about 67 MB) is not in the repository.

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
wavenumber k [1/m], the errors omega - omega_h of the standard scheme and of the Q0 and Q2 rules
for longitudinal and then transverse waves, and the exact omega of both waves, all divided by the
bar wave speed c0 = sqrt(E/rho), so they are in 1/m. The horizon is delta = 1 mm for every m, and
the grid spacing is delta/m. `summary.csv` holds the mean |error| over 0 < k <= pi/delta (paper,
summary table of Example 1). To regenerate them: `python dispersion/dispersion.py` (needs numpy).

Damage files (`data/damage/Ex<n>-<model>-<standard|reduced>.csv`) hold x [mm], y [mm] and the
damage on the mid-thickness plane; the first line names the source run.

## Still to do

- Make the repository public once the paper is accepted.
