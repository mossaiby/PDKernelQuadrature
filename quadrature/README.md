# Quadrature rules for complete spherical horizons

Supplementary data for

> M. Sotudeh, F. Mossaiby, *Kernel-adapted quadratures with reduced integration for
> three-dimensional peridynamics*.

These are the points and weights of the Q0 and Q2 rules for horizon-to-spacing ratios
m = δ/Δx = 3, 4, 5 and 6, for the full node sets (Q0, Q2) and the reduced node sets (Q0-R, Q2-R).

## What the rules are

The source node sits at the origin. A rule replaces the integral over its spherical horizon of
radius δ = mΔx by a sum over grid nodes:

    ∫ f(x) dV  ≈  Σ_i w_i f(x_i),     x_i = Δx ⟨a_i, b_i, c_i⟩,  w_i = w̄_i Δx³

The source node is not a quadrature point. The weights w̄_i in these files are normalized by the
cell volume Δx³ and do not depend on Δx. The weights are positive and are the solution of smallest
norm of the exactness conditions for the basis

- Q0: 1/r²
- Q2: x^α y^β z^γ / r², with α + β + γ ≤ 2 (ten functions)

with r = ‖x‖. In a code that uses the standard meshfree scheme, the factor β_ij V_j of a node in a
complete horizon is replaced by w_j.

| m | full: nodes | reduced: nodes |
|---|---:|---:|
| 3 | 122 | 68 |
| 4 | 256 | 116 |
| 5 | 514 | 92 |
| 6 | 924 | 458 |

The full node set is every grid node with 0 < r ≤ δ. In a reduced rule, the family nodes that are
not listed get zero weight: they do not enter the force sum, but their bonds still count for
breaking and damage. Q0-R and Q2-R use the same reduced node set for a given m.

## Files

| file | contents |
|---|---|
| `weights-tables.pdf` | human-readable: one table per node set, one row per symmetry class, weights to 10 decimals |
| `weights-tables.tex` | LaTeX source of the PDF (build with `pdflatex weights-tables`, twice) |
| `weights-tables.md` | the same tables in Markdown, readable on GitHub |
| `csv/Full-M<m>.csv`, `csv/Reduced-M<m>.csv` | machine-readable: one row per node, columns `a,b,c,w_Q0,w_Q2` (full double precision) |
| `quadrature-rules.json` | machine-readable: all 8 node sets, each with `nodes` (list of `[a, b, c]`) and `weights.Q0`, `weights.Q2` |
| `derive_rules.py` | derives all rules from scratch and writes the CSV, JSON, Markdown and LaTeX files above (Python 3 with numpy) |
| `check_rules.py` | checks every rule (Python 3, standard library only): node sets, cube symmetry, positivity, exactness |
| `source/Coeffs_3D_github.nb` | Mathematica notebook with the rules as computed by the authors (weights to about 5 decimals) |
| `source/notebook-weights.json` | the nodes and weights of the notebook, extracted as they are, for comparison |

Nodes are sorted by distance from the source node. Every node set and its weights are invariant
under the 48 symmetries of the cube (permutations of the coordinates and changes of their signs).

## Derivation

`derive_rules.py` builds every node set, assembles the exactness conditions A w = g with the exact
integrals of the basis functions over the ball, and takes the solution of smallest norm
(`numpy.linalg.lstsq`). None of the positivity constraints of the optimization in the paper is
active, so this is its solution; the script stops with an error if a weight comes out non-positive.
It then averages the weights over each symmetry class, which only removes round-off (at most
10⁻¹³). The full node sets follow from m alone; the reduced ones are given in the script as lists
of class representatives, since the authors chose them by trial and error.

```
python derive_rules.py     # derive, write csv/, quadrature-rules.json, weights-tables.md and .tex
pdflatex weights-tables    # build the PDF (run twice for the table references)
python check_rules.py      # check the written rules (no numpy needed)
```

## Precision and checks

The derived weights are positive and satisfy the exactness conditions to round-off (relative
residual below 10⁻¹³). The authors' notebook lists the weights to about five decimals, which satisfy
the conditions to about 10⁻⁶; the derived weights agree with them to within 4 × 10⁻⁵ on identical
node sets (the script prints this comparison). `check_rules.py` repeats the checks of node sets,
symmetry, positivity and exactness on the written JSON file.
