# Quadrature rules for complete spherical horizons

Supplementary data for

> M. Sotudeh, F. Mossaiby, *Kernel-adapted quadratures with reduced integration for
> three-dimensional peridynamics*.

These are the points and weights of the Q2 and Q4 rules of bond-based peridynamics (BB) and the
linear peridynamic solid (LPS), for the constant and the Gaussian influence function and
horizon-to-spacing ratios m = δ/Δx = 3, 4, 5 and 6, on the full node sets (Q2, Q4) and the
reduced node sets (Q2-R, Q4-R).

## What the rules are

The source node sits at the origin. A rule replaces the integral over its spherical horizon of
radius δ = mΔx, weighted by the influence function ω, by a sum over grid nodes:

    ∫ ω(r) f(x) dV  ≈  Σ_i w_i ω(r_i) f(x_i),     x_i = Δx ⟨a_i, b_i, c_i⟩,  w_i = w̄_i Δx³

The source node is not a quadrature point. The weights w̄_i in these files are normalized by the
cell volume Δx³ and do not depend on Δx. The weights are positive and are the solution of smallest
norm of the exactness conditions for the functions ω(r) φ(x), with r = ‖x‖ and the basis

- BB: φ = x^α y^β z^γ / r³, with 1 ≤ α + β + γ ≤ n
- LPS: φ = x^α y^β z^γ / r², with α + β + γ ≤ n

and n = 2 (Q2) or n = 4 (Q4). The influence function is ω = 1 (`const`) or ω = exp(−r²/δ²)
(`gauss`); each model and influence function has its own weights. Q4 integrates the linearized
force of its model exactly for every quadratic displacement field. In a code that uses the standard
meshfree scheme, the factor β_ij V_j of a node in a complete horizon is replaced by w_j.

| m | full: nodes | reduced: nodes |
|---|---:|---:|
| 3 | 122 | 68 |
| 4 | 256 | 116 |
| 5 | 514 | 92 |
| 6 | 924 | 458 |

The full node set is every grid node with 0 < r ≤ δ. In a reduced rule, the family nodes that are
not listed get zero weight: they do not enter the force sum, but their bonds still count for
breaking and damage. All reduced rules of a given m use the same node set.

## Files

| file | contents |
|---|---|
| `weights-tables.pdf` | human-readable: one table per model and node set, one row per symmetry class, weights to 8 decimals |
| `weights-tables.tex` | LaTeX source of the PDF (build with `pdflatex weights-tables`, twice) |
| `weights-tables.md` | the same tables in Markdown, readable on GitHub |
| `csv/<BB\|LPS>-<const\|gauss>-<Full\|Reduced>-M<m>.csv` | machine-readable: one row per node, columns `a,b,c,w_Q2,w_Q4` (full double precision) |
| `quadrature-rules.json` | machine-readable: all 32 rule sets, each with `model`, `omega`, `set`, `m`, `power`, `nodes` (list of `[a, b, c]`) and `weights.Q2`, `weights.Q4` |
| `derive_rules.py` | derives all rules from scratch and writes the CSV, JSON, Markdown and LaTeX files above (Python 3 with numpy) |
| `check_rules.py` | checks every rule (Python 3, standard library only): node sets, cube symmetry, positivity, exactness |
| `source/Coeffs_3D_github.nb` | Mathematica notebook of the authors with an earlier version of the rules (basis divided by r², degree 0 and 2, no influence function) |
| `source/notebook-weights.json` | the nodes and weights of that notebook, extracted as they are (historical; the node sets are the ones used here) |

Nodes are sorted by distance from the source node. Every node set and its weights are invariant
under the 48 symmetries of the cube (permutations of the coordinates and changes of their signs).

## Derivation

`derive_rules.py` builds every node set, assembles the exactness conditions A w = g with the exact
integrals of ω times the basis functions over the ball, and takes the solution of smallest norm
(`numpy.linalg.lstsq`). The exact integrals separate into a moment of the unit sphere and a radial
moment R_j = ∫₀^δ ω(r) r^j dr. For ω = 1, R_j = δ^(j+1)/(j+1); for the Gaussian, R_j = δ^(j+1) G_j
with G_0 = (√π/2) erf(1), G_1 = (1 − 1/e)/2 and G_j = ((j − 1) G_(j−2) − 1/e)/2. None of the
positivity constraints of the optimization in the paper is active, so this is its solution; the
script stops with an error if a weight comes out non-positive. It then averages the weights over
each symmetry class, which only removes round-off (at most 10⁻¹²). The full node sets follow from m
alone; the reduced ones are given in the script as lists of class representatives, since the
authors chose them by trial and error.

```
python derive_rules.py     # derive, write csv/, quadrature-rules.json, weights-tables.md and .tex
pdflatex weights-tables    # build the PDF (run twice for the table references)
python check_rules.py      # check the written rules (no numpy needed)
```

## Precision and checks

The derived weights are positive and satisfy the exactness conditions to round-off (relative
residual below 10⁻¹³). `check_rules.py` repeats the checks of node sets, symmetry, positivity and
exactness on the written JSON file; it computes the Gaussian moments independently, by Simpson's
rule.
