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
cell volume Δx³ and do not depend on Δx. The weights are positive and satisfy the exactness
conditions for the functions ω(r) φ(x), with r = ‖x‖ and the basis

- BB: φ = x^α y^β z^γ / r³, with 1 ≤ α + β + γ ≤ n
- LPS: φ = x^α y^β z^γ / r², with α + β + γ ≤ n

and n = 2 (Q2) or n = 4 (Q4). The influence function is ω = 1 (`const`) or ω = exp(−r²/δ²)
(`gauss`); each model and influence function has its own weights. The conditions leave weights
free. For Q2 they are fixed by the smallest norm. For Q4 they are
*dispersion-optimal*: every weight is at least 0.1, and the largest ratio of the dispersion error
to that of the standard scheme over 0 < k ≤ π/δ (longitudinal and transverse waves) is
minimized, with the error required to vanish where that of the standard scheme does. Q4 integrates the linearized
force of its model exactly for every quadratic displacement field. In a code that uses the standard
meshfree scheme, the factor β_ij V_j of a node in a complete horizon is replaced by w_j.

The full node set is every grid node with 0 < r < δ + Δx/2 (178, 388, 738 and 1188 nodes for
m = 3 to 6), the same nodes as the family of the standard scheme: the cell of each of them is at
least partly inside the horizon. Nodes just outside the horizon take part, although the rule
integrates over the ball of radius δ.
Each reduced rule has its own subset of symmetry classes, one per model, influence function,
degree and m, listed in `reduced-sets.json`; the reduced files list the union of the Q2 and Q4
subsets, and a node outside the subset of a rule has zero weight in that rule. Zero-weight nodes
do not enter the force sum, but their bonds still count for breaking and damage.

## Poisson's ratio

The LPS dispersion relation depends on Poisson's ratio ν, so the dispersion-optimal LPS Q4 weights,
and the selection of the LPS reduced subsets, depend on it as well. The files in this folder are
for ν = 1/3. The folder `nu-0.25/` holds the LPS rules for ν = 1/4 (used in the fracture examples
of the paper), with the same files. BB-PD fixes ν = 1/4 and its rules do not depend on ν; the LPS
Q2 weights on the full node set do not either. For another ν, run

```
python select_reduced.py --nu 0.3    # writes nu-0.3/reduced-sets.json
python derive_rules.py --nu 0.3      # writes the LPS rules to nu-0.3/
python check_rules.py nu-0.3
python ../dispersion/dispersion.py --nu 0.3    # optional: dispersion errors of these rules
```

`--nu` takes a decimal or a fraction (`--nu 1/4`), with −1 < ν < 1/2.

## Files

| file | contents |
|---|---|
| `weights-tables.pdf` | human-readable: one table per model and node set, one row per symmetry class, weights to 8 decimals |
| `weights-tables.tex` | LaTeX source of the PDF (build with `pdflatex weights-tables`, twice) |
| `weights-tables.md` | the same tables in Markdown, readable on GitHub |
| `csv/<BB\|LPS>-<const\|gauss>-<Full\|Reduced>-M<m>.csv` | machine-readable: one row per node, columns `a,b,c,w_Q2,w_Q4` (full double precision) |
| `quadrature-rules.json` | machine-readable: all 32 rule sets, each with `model`, `omega`, `set`, `m`, `power`, `nodes` (list of `[a, b, c]`), `active` and `method` per degree, and `weights.Q2`, `weights.Q4` |
| `reduced-sets.json` | the symmetry classes of every reduced subset, with its number of nodes and selection score |
| `select_reduced.py` | selects the reduced subsets and writes `reduced-sets.json` (Python 3 with numpy and scipy) |
| `derive_rules.py` | derives all rules and writes the CSV, JSON, Markdown and LaTeX files above (Python 3 with numpy and scipy) |
| `family.py` | shared code of the two scripts: exactness conditions, minimum-norm and dispersion-optimal weights, dispersion measures |
| `soft_modes.py`, `soft-modes.txt`, `soft-modes.csv` | grid-scale stiffness of every rule relative to the standard scheme (soft-mode check), as a table and as CSV |
| `sensitivity.py`, `sensitivity.txt`, `sensitivity.csv` | sensitivity of the full Q4, Q4-R and Q2-R rules to the weight bound w_min and the selection bound on s, as a table and as CSV |
| `cartesian.py`, `cartesian.txt`, `cartesian.csv` | Q4 with the Cartesian basis x^a y^b z^c (no division by r^p) and the same dispersion optimization, compared with the kernel-adapted Q4 |
| `check_rules.py` | checks every rule (Python 3, standard library only): node sets, cube symmetry, positivity, connectivity of the active nodes, exactness |
| `source/Coeffs_3D_github.nb` | Mathematica notebook of the authors with an earlier version of the rules (basis divided by r², degree 0 and 2, no influence function) |
| `source/notebook-weights.json` | the nodes and weights of that notebook, extracted as they are (historical; the node sets are the ones used here) |

Nodes are sorted by distance from the source node. Every node set and its weights are invariant
under the 48 symmetries of the cube (permutations of the coordinates and changes of their signs).

## Derivation

`derive_rules.py` builds every node set and assembles the exactness conditions A w = g with the
exact integrals of ω times the basis functions over the ball. The exact integrals separate into a
moment of the unit sphere and a radial moment R_j = ∫₀^δ ω(r) r^j dr. For ω = 1,
R_j = δ^(j+1)/(j+1); for the Gaussian, R_j = δ^(j+1) G_j with G_0 = (√π/2) erf(1),
G_1 = (1 − 1/e)/2 and G_j = ((j − 1) G_(j−2) − 1/e)/2. All rules are invariant under the cube
group, so `family.py` works with one weight per symmetry class:

- minimum norm (Q2 of both models): the solution of smallest norm over the nodes. None of the
  positivity constraints of the optimization in the paper is active, so this is its solution; the
  script stops with an error if a weight comes out non-positive.
- dispersion-optimal (Q4 of both models): the exactness conditions are kept exactly by parametrizing their
  solutions with a null-space basis; the largest error ratio to the standard scheme is approached
  by p-norms, p = 2, 4, ..., 64, over 315 wavenumbers plus the roots of the standard error, and
  minimized by SLSQP (scipy) with w ≥ 0.1. The ratio covers seven plane waves: longitudinal and
  transverse along [100], [110] and [111], with the two transverse polarizations [001] and [1-10]
  along [110] (`family.waves()`, `../dispersion/off_axis.py`). The rule error is required to vanish
  where the standard error does; if this cannot be met with w ≥ 0.1, the condition is dropped. The
  dispersion relations, exact frequencies and the standard scheme are those of
  `../dispersion/dispersion.py`. Setting `family.DIRECTIONS = ("100",)` fits the grid axis only,
  as earlier versions did; those rules were much less accurate along the diagonals.

`select_reduced.py` chooses the reduced subsets. A backward elimination with a beam of 30 removes
one symmetry class at a time, keeping subsets that still have nodes in the outermost shell
m − 1/2 < r < m + 1/2 (so that the rule spans the horizon), whose nodes generate the whole grid (otherwise the
rule has zero-energy modes) and whose minimum-norm weights are positive, ranked by the dispersion
score s = max over the seven waves of max(mean |e| / mean |e_std|, max |e| / max |e_std|). The
candidates are then tried in order of increasing number of nodes with the weights the rule uses,
and the first one with s ≤ 0.5 is selected; for Q4 its dispersion errors must also be below those
of the standard scheme at every wavenumber of `dispersion.py`, for all seven waves. Every rule must also be free of soft
modes at the scale of the grid: the smallest eigenvalue of its stiffness symbol, over the whole
Brillouin zone |k_x|, |k_y|, |k_z| ≤ π/Δx, must be at least 0.25 times that of the standard scheme
(`soft_modes.py`). In the first version of the rules, fitted along [100] only, this condition
changed one subset, BB-PD with ω = 1 and m = 5, Q4-R: 104 nodes instead of 80, whose ratio was
0.08. If no subset passes, the reduced rule is the full one.

`soft_modes.py` evaluates this ratio for every rule and writes `soft-modes.txt` (a table) and
`soft-modes.csv` (columns `model, nu, influence, rule, m, active_nodes, min_ratio`, the wave
vector of the minimum in units of π/Δx, and the minimum over |k| ≤ π/δ).

The dispersion-optimal Q4 weights of the full rules with m ≥ 4 are not unique: the optimum is
flat, and a rerun of `derive_rules.py` can return different weights with practically the same
(very small) dispersion errors. The files here are the ones the paper uses.

`sensitivity.py` repeats the construction for every model, influence function and m (LPS with
ν = 1/3) with w_min ∈ {0, 0.05, 0.1, 0.2} and the bound on s ∈ {0.4, 0.5, 0.6}, and writes
`sensitivity.txt` (a table) and `sensitivity.csv` (columns `model, influence, m, rule, w_min, tau,
active_nodes`, the mean L and T errors along [100] and the worst mean error of the seven waves,
all relative to the standard scheme, whether the rule is below
the standard scheme at every wavenumber, and the soft-mode ratio). Q2-R does not use w_min (empty
column). At w_min = 0.1 and 0.5 it reproduces the node counts of `reduced-sets.json`. With the
bound 0.5, the Q4-R subset changes with w_min in 3 of the 16 cases; raising the bound to 0.6
changes it in 3 cases, and lowering it to 0.4 changes none. Q2-R changes in 5 cases, all LPS.

```
python select_reduced.py   # select the reduced subsets, write reduced-sets.json (slow: tens of minutes)
python derive_rules.py     # derive, write csv/, quadrature-rules.json, weights-tables.md and .tex
pdflatex weights-tables    # build the PDF (run twice for the table references)
python check_rules.py      # check the written rules (no numpy needed)
python soft_modes.py > soft-modes.txt   # grid-scale stiffness of every rule, also soft-modes.csv
python cartesian.py 4 > cartesian.txt      # Cartesian-basis Q4 against the kernel-adapted Q4, also cartesian.csv
python sensitivity.py 4 > sensitivity.txt  # sensitivity to w_min and the bound on s, 4 workers, also sensitivity.csv (slow)
```

## Precision and checks

The derived weights are positive and satisfy the exactness conditions to round-off (relative
residual below 10⁻¹³). `check_rules.py` repeats the checks of node sets, symmetry, positivity and
exactness on the written JSON file; it computes the Gaussian moments independently, by Simpson's
rule.
