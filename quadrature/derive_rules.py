"""Derive the Q2 and Q4 quadrature rules for complete spherical peridynamic horizons.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

The source node is at the origin, the horizon is the ball of radius delta = m dx, and the
quadrature points are grid nodes x_i = dx <a_i, b_i, c_i> with integers a_i, b_i, c_i. Lengths
are in units of dx, so the weights are normalized by the cell volume: w_i = w_bar_i dx^3.

A rule integrates omega(r) f(x) over the ball, where omega is the influence function:

    int omega(r) f(x) dV  ~  sum_i w_i omega(r_i) f(x_i).

For a basis phi_1, ..., phi_Nb the weights satisfy the exactness conditions (paper, eq.
ExactnessConditions)

    A w = g,   w_i > 0,

with A_ai = omega(r_i) phi_a(x_i) and g_a the exact integral of omega phi_a over the ball. The
conditions leave weights free, which are fixed as follows (family.py):
    Q2, both models:             the minimum-norm solution, min sum_i w_i^2 (paper, eq.
                                 Optimization); the script stops if a weight is not positive.
    Q4, both models:             the dispersion-optimal weights: w_i >= 0.1, and the largest ratio
                                 of the dispersion error to that of the standard scheme over
                                 0 < k <= pi / delta is minimized (paper, eq. DispersionOptimal).
All nodes of a symmetry class of the cube carry the same weight.

Bases (paper, eq. ModifiedBasis), with r = |x| and k = a + b + c:
    BB-PD:  x^a y^b z^c / r^3,  1 <= k <= n
    LPS:    x^a y^b z^c / r^2,  0 <= k <= n
    Q2: n = 2,  Q4: n = 4.
Influence functions:  const  omega = 1,   gauss  omega = exp(-r^2 / delta^2).

Node sets:
    full     every grid node with 0 < r < m + 1/2, the family of the standard scheme (the cell of
             each of these nodes is at least partly inside the horizon)
    reduced  one subset of classes per model, influence function, degree and m, read from
             reduced-sets.json (written by select_reduced.py); the files list the union of the
             Q2 and Q4 subsets, and a node outside the subset of a rule has zero weight there

Usage (needs numpy and scipy):  python derive_rules.py [--nu NU]
Writes csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex next to this script
(build the PDF with: pdflatex weights-tables, twice for the references).
nu is the Poisson's ratio of the LPS material (default 1/3; a fraction such as 1/4 or a decimal),
on which the dispersion-optimal LPS Q4 weights depend. For another value, only the LPS rules are
derived, from nu-<NU>/reduced-sets.json (run select_reduced.py --nu NU first), and all output goes
to the folder nu-<NU>/.
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M_VALUES = (3, 4, 5, 6)
MODELS = {"BB": 3, "LPS": 2}          # power p of r in the denominator of the basis
INFLUENCE = ("const", "gauss")
DEGREES = (2, 4)
SETS = ("full", "reduced")

OUTDIR = HERE                         # set by main() for a Poisson's ratio other than 1/3


def reduced_classes(model, omega, n, m):
    """Representatives <a, b, c>, a >= b >= c >= 0, of the classes of a reduced rule."""
    with open(os.path.join(OUTDIR, "reduced-sets.json")) as f:
        sets = json.load(f)["sets"]
    return [tuple(c) for c in sets[f"{model}-{omega}-Q{n}-M{m}"]["classes"]]


def basis(n, p):
    """Exponents (a, b, c) of the basis x^a y^b z^c / r^p of degree n; k > p - 3 for integrability."""
    return [(a, b, c) for a in range(n + 1) for b in range(n + 1) for c in range(n + 1)
            if p - 3 < a + b + c <= n]


# ---------------------------------------------------------------- geometry and symmetry

def class_of(p):
    """Representative of the symmetry class of node p: sorted absolute values, largest first."""
    return tuple(sorted((abs(c) for c in p), reverse=True))


def node_key(p):
    """Sort nodes by distance from the source node, then by coordinates (largest first)."""
    return (sum(c * c for c in p), tuple(-c for c in p))


def full_nodes(m):
    """All grid nodes with 0 < r < m + 1/2 (r^2 <= m^2 + m, as r^2 is an integer)."""
    return sorted((p for p in itertools.product(range(-m, m + 1), repeat=3)
                   if 0 < sum(c * c for c in p) <= m * m + m), key=node_key)


def reduced_nodes(model, omega, m):
    """The nodes of the full set in the union of the reduced subsets of Q2 and Q4."""
    wanted = {c for n in DEGREES for c in reduced_classes(model, omega, n, m)}
    nodes = [p for p in full_nodes(m) if class_of(p) in wanted]
    missing = wanted - {class_of(p) for p in nodes}
    if missing:
        raise ValueError(f"m = {m}: reduced classes outside the family: {sorted(missing)}")
    return nodes


# ---------------------------------------------------------------- exactness conditions

def sphere_moment(a, b, c):
    """Integral of n1^a n2^b n3^c over the unit sphere."""
    if a % 2 or b % 2 or c % 2:
        return 0.0
    g = math.gamma
    return 2.0 * g((a + 1) / 2) * g((b + 1) / 2) * g((c + 1) / 2) / g((a + b + c + 3) / 2)


def gauss_moment(j):
    """G_j = int_0^1 exp(-s^2) s^j ds, by the recurrence G_j = ((j - 1) G_{j-2} - 1/e) / 2."""
    if j == 0:
        return 0.5 * math.sqrt(math.pi) * math.erf(1.0)
    if j == 1:
        return 0.5 * (1.0 - math.exp(-1.0))
    return 0.5 * ((j - 1) * gauss_moment(j - 2) - math.exp(-1.0))


def radial_integral(j, delta, omega):
    """int_0^delta omega(r) r^j dr."""
    if omega == "const":
        return delta ** (j + 1) / (j + 1)
    return delta ** (j + 1) * gauss_moment(j)


def exact_integral(a, b, c, p, delta, omega):
    """Integral of omega(r) x^a y^b z^c / r^p over the ball of radius delta (paper, eq. ExactIntegrals)."""
    return sphere_moment(a, b, c) * radial_integral(a + b + c + 2 - p, delta, omega)


def influence(r, m, omega):
    return np.ones_like(r) if omega == "const" else np.exp(-(r / m) ** 2)


def derive(nodes, model, omega, n, m, active, nu):
    """Node weights of one rule on the given nodes: class weights from family.py on the classes in
    active (all classes if None), zero on the other nodes. Returns weights and relative residual."""
    from family import Family
    F = Family(model, omega, n, m, nu)
    mask = np.array([active is None or c in active for c in F.classes])
    wc = F.weights(mask)
    if wc is None:
        raise ValueError(f"{model} {omega} Q{n} m = {m}: no admissible positive weights")
    index = {c: i for i, c in enumerate(F.classes)}
    w = np.array([wc[index[class_of(q)]] for q in nodes])
    if w[w != 0].min() <= 0.0:
        raise ValueError("non-positive weight")
    # residual of all exactness conditions, odd terms included, at the nodes
    p = MODELS[model]
    X = np.array(nodes, dtype=float)
    r = np.sqrt(np.einsum("ij,ij->i", X, X))
    om = influence(r, m, omega)
    B = basis(n, p)
    A = np.array([om * X[:, 0] ** a * X[:, 1] ** b * X[:, 2] ** c / r ** p for a, b, c in B])
    g = np.array([exact_integral(a, b, c, p, float(m), omega) for a, b, c in B])
    residual = np.abs(A @ w - g).max() / np.abs(g).max()
    if residual > 1e-10:
        raise ValueError(f"exactness residual {residual:.1e}")
    return w, residual


# ---------------------------------------------------------------- output

def rule_name(model, omega, kind, m):
    return f"{model}-{omega}-{'Full' if kind == 'full' else 'Reduced'}-M{m}"


def write_csv(path, nodes, weights):
    with open(path, "w", newline="\n") as f:
        f.write("a,b,c,w_Q2,w_Q4\n")
        for p, q2, q4 in zip(nodes, weights["Q2"], weights["Q4"]):
            f.write(f"{p[0]},{p[1]},{p[2]},{q2:.16e},{q4:.16e}\n")


def class_table(rules, model, kind, m):
    """Rows (representative, number of nodes, [const Q2, const Q4, gauss Q2, gauss Q4]).

    The reduced node sets differ between the influence functions; the rows cover the union of
    their classes, and a class outside the node set of a rule gets weight 0 there.
    """
    count, weight = {}, {}
    for j, omega in enumerate(INFLUENCE):
        R = rules[(model, omega, kind, m)]
        seen = {}
        for i, p in enumerate(R["nodes"]):
            k = class_of(p)
            seen[k] = seen.get(k, 0) + 1
            weight.setdefault(k, [0.0] * (2 * len(INFLUENCE)))
            weight[k][2 * j] = R["weights"]["Q2"][i]
            weight[k][2 * j + 1] = R["weights"]["Q4"][i]
        for k, c in seen.items():
            count[k] = c
    return [(k, count[k], weight[k]) for k in sorted(count, key=node_key)]


def fmt_w(w, latex=False):
    if w == 0:
        return "--" if latex else "–"
    return f"${w:.8f}$" if latex else f"{w:.8f}"


def r_text(r2):
    s = math.isqrt(r2)
    return str(s) if s * s == r2 else f"√{r2}"


def r_latex(r2):
    s = math.isqrt(r2)
    return f"${s}$" if s * s == r2 else rf"$\sqrt{{{r2}}}$"


def table_title(model, kind, m):
    return f"{'BB-PD' if model == 'BB' else 'LPS'}, {'full' if kind == 'full' else 'reduced'} rules, m = {m}"


def nu_text(nu):
    f = __import__("fractions").Fraction(nu).limit_denominator(100)
    return f"{f.numerator}/{f.denominator}" if abs(float(f) - nu) < 1e-12 else f"{nu:g}"


def tables_markdown(rules, nu):
    lines = [
        "# Quadrature rules: weights by symmetry class", "",
        "Normalized weights w̄ = w / Δx³ of the Q2 and Q4 rules of BB-PD (basis x^a y^b z^c / r³) and LPS",
        "(basis x^a y^b z^c / r²), for the constant and the Gaussian influence function, on the full node sets",
        "(all grid nodes with 0 < r ≤ δ = mΔx) and the reduced node sets. Each row is one class of nodes: the",
        "representative ⟨a, b, c⟩ with a ≥ b ≥ c ≥ 0 and all nodes obtained from it by permuting the",
        "coordinates and changing their signs (\"nodes\" gives their number). Coordinates are in units of Δx.",
        "All nodes of a class carry the same weight; a dash marks a class outside the subset of a reduced rule",
        "(zero weight). The weights of Q4 are dispersion-optimal (for LPS, for the Poisson's ratio ν = " + nu_text(nu) + "),",
        "those of Q2 have minimum norm (see the paper).",
        "Weights are rounded to 8 decimals here; the CSV and JSON",
        "files hold them to full double precision. Generated by `derive_rules.py`.", ""]
    keys = [(model, kind, m) for model in models_in(rules) for kind in SETS for m in M_VALUES]
    for key in keys:
        t = table_title(*key)
        lines.append(f"- [{t}](#{t.lower().replace(',', '').replace(' = ', '--').replace(' ', '-')})")
    lines.append("")
    for key in keys:
        rows = class_table(rules, *key)
        n = sum(r[1] for r in rows)
        lines += [f"## {table_title(*key)}", "", f"{n} nodes in {len(rows)} classes.", "",
                  "| node ⟨a, b, c⟩ | r / Δx | nodes | Q2, ω = 1 | Q4, ω = 1 | Q2, Gaussian | Q4, Gaussian |",
                  "|---|---|---:|---:|---:|---:|---:|"]
        for k, cnt, ws in rows:
            lines.append(f"| ⟨{k[0]}, {k[1]}, {k[2]}⟩ | {r_text(sum(c * c for c in k))} | {cnt} | "
                         + " | ".join(fmt_w(w) for w in ws) + " |")
        lines.append("")
    return "\n".join(lines)


LATEX_HEAD = r"""% Generated by derive_rules.py; do not edit. Build with: pdflatex weights-tables
\documentclass[10pt,a4paper]{article}
\usepackage[lcgreekalpha]{stix2}
\usepackage[scaled=0.95,varqu]{zi4}
\usepackage{amsmath}
\usepackage[margin=2.2cm]{geometry}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage[hidelinks,colorlinks=true,citecolor=blue,linkcolor=red,urlcolor=green,pdfstartview=]{hyperref}

\title{Supplementary material: weights of the Q2 and Q4 quadrature rules for complete spherical horizons}
\author{Mahsa Sotudeh \and Farshid Mossaiby}
\date{}

\begin{document}

\maketitle

This document lists the quadrature rules of the paper \emph{Kernel-adapted quadratures with reduced integration for three-dimensional peridynamics}, for horizon-to-spacing ratios $m = \delta / \Delta x = 3$, $4$, $5$ and $6$. The same data are available in machine-readable form (CSV and JSON), together with the code that derives them, at \url{https://github.com/mossaiby/PDKernelQuadrature/tree/main/quadrature}.

The source node is at the origin and its horizon is the ball of radius $\delta = m \Delta x$. A rule replaces the integral over the horizon, weighted by the influence function $\omega$, by a sum over grid nodes:
%
\begin{equation*}
  \int_{\|\mathbf{x}\| \leq \delta} \omega(r) \, f(\mathbf{x}) \, \mathrm{d}V \approx \sum_{i} w_{i} \, \omega(r_{i}) \, f(\mathbf{x}_{i}), \qquad \mathbf{x}_{i} = \Delta x \langle a_{i}, b_{i}, c_{i} \rangle, \qquad w_{i} = \bar{w}_{i} \, \Delta x^{3},
\end{equation*}
%
where $r = \|\mathbf{x}\|$ and the source node is not a quadrature point. The weights are positive and satisfy the exactness conditions for the functions $\omega(r) \, x^{\alpha} y^{\beta} z^{\gamma} / r^{p}$, with $p = 3$ and $1 \leq \alpha + \beta + \gamma \leq n$ for bond-based peridynamics (BB-PD), and $p = 2$ and $\alpha + \beta + \gamma \leq n$ for the linear peridynamic solid (LPS). The rules Q2 and Q4 have $n = 2$ and $n = 4$. The weights that these conditions leave free are fixed by the smallest norm for Q2. For Q4 they are at least $0.1 \Delta x^{3}$ and minimize the largest ratio of the dispersion error to that of the standard scheme (see the paper); for LPS this ratio depends on the Poisson's ratio $\nu$ of the material, and the weights listed here are for $\nu = NUVALUE$. There is one set of weights for each model and each influence function, $\omega = 1$ or $\omega = \exp(-r^{2}/\delta^{2})$. In a code that uses the standard meshfree scheme, the factor $\beta_{ij} V_{j}$ of a node in a complete horizon is replaced by $w_{j}$.

The full node sets contain every grid node with $0 < r \leq \delta$. Each reduced rule has its own subset of classes, one for each model, influence function, degree and $m$. The tables of reduced rules list the union of the Q2 and Q4 subsets; a dash marks a class outside the subset of a rule, whose nodes have zero weight in that rule, and the other family nodes get zero weight in both. Each row of a table is one class of nodes: the representative $\langle a, b, c \rangle$ with $a \geq b \geq c \geq 0$ and all nodes obtained from it by permuting the coordinates and changing their signs. All nodes of a class carry the same weight. Coordinates are in units of $\Delta x$, and the weights $\bar{w}$ are rounded to eight decimals.
"""


def tables_latex(rules, nu):
    lines = [LATEX_HEAD.replace("NUVALUE", nu_text(nu))]
    head = (r"  node $\langle a, b, c \rangle$ & $r / \Delta x$ & no.\ of nodes & "
            r"Q2, $\omega = 1$ & Q4, $\omega = 1$ & Q2, Gaussian & Q4, Gaussian \\")
    for model in models_in(rules):
        for kind in SETS:
            for m in M_VALUES:
                rows = class_table(rules, model, kind, m)
                n = sum(r[1] for r in rows)
                label = f"table:{model}{'Full' if kind == 'full' else 'Reduced'}M{m}"
                lines += [
                    "",
                    r"\begin{longtable}{ccrrrrr}",
                    rf"  \caption{{{'BB-PD' if model == 'BB' else 'LPS'}, {'full' if kind == 'full' else 'reduced'} rules, "
                    rf"$m = {m}$: ${n}$ nodes in ${len(rows)}$ classes.}}\label{{{label}}} \\",
                    r"  \toprule", head, r"  \midrule", r"  \endfirsthead",
                    r"  \toprule", head, r"  \midrule", r"  \endhead",
                    r"  \bottomrule", r"  \endlastfoot",
                ]
                for k, cnt, ws in rows:
                    lines.append(rf"  $\langle {k[0]}, {k[1]}, {k[2]} \rangle$ & {r_latex(sum(c * c for c in k))} & ${cnt}$ & "
                                 + " & ".join(fmt_w(w, True) for w in ws) + r" \\")
                lines.append(r"\end{longtable}")
    lines += ["", r"\end{document}", ""]
    return "\n".join(lines)


def models_in(rules):
    return [model for model in MODELS if any(key[0] == model for key in rules)]


def main(nu):
    global OUTDIR
    from family import dp
    sub = dp.nu_folder(nu)
    OUTDIR = os.path.join(HERE, sub)
    models = MODELS if not sub else {"LPS": MODELS["LPS"]}
    rules = {}
    print("rule                   basis  nodes  active  min weight   max weight   rel. residual", flush=True)
    for model, p in models.items():
        for omega in INFLUENCE:
            for kind in SETS:
                for m in M_VALUES:
                    nodes = full_nodes(m) if kind == "full" else reduced_nodes(model, omega, m)
                    name = rule_name(model, omega, kind, m)
                    weights, active, method = {}, {}, {}
                    for n in DEGREES:
                        classes = None if kind == "full" else set(reduced_classes(model, omega, n, m))
                        w, res = derive(nodes, model, omega, n, m, classes, nu)
                        weights[f"Q{n}"] = w.tolist()
                        active[f"Q{n}"] = int(np.count_nonzero(w))
                        method[f"Q{n}"] = ("dispersion-optimal" if n == 4
                                           else "minimum norm")
                        wa = w[w != 0]
                        print(f"{name:22s} Q{n}  {len(nodes):6d}  {active[f'Q{n}']:6d}  {wa.min():10.6f}"
                              f"  {wa.max():11.6f}  {res:13.1e}", flush=True)
                    rules[(model, omega, kind, m)] = dict(name=name, model=model, omega=omega, set=kind, m=m,
                                                          power=p, nodes=nodes, active=active, method=method,
                                                          weights=weights)

    csv_dir = os.path.join(OUTDIR, "csv")
    os.makedirs(csv_dir, exist_ok=True)
    for f in os.listdir(csv_dir):
        if f.endswith(".csv"):
            os.remove(os.path.join(csv_dir, f))
    for R in rules.values():
        write_csv(os.path.join(csv_dir, R["name"] + ".csv"), R["nodes"], R["weights"])
    out = {
        "description": "Quadrature rules for complete spherical peridynamic horizons on a uniform cubic "
                       "grid (Sotudeh and Mossaiby, Kernel-adapted quadratures with reduced integration "
                       "for three-dimensional peridynamics). Node offsets are in units of the grid "
                       "spacing dx; weights are normalized by the cell volume, w_i = w_bar_i * dx^3. "
                       "The horizon is delta = m * dx, and the source node (0,0,0) is not a quadrature "
                       "point. A rule approximates int omega(r) f dV by sum_i w_i omega(r_i) f(x_i). "
                       "In a reduced rule, a node with zero weight is not used by that rule. "
                       "Generated by derive_rules.py.",
        "basis": {"BB": "omega(r) x^a y^b z^c / r^3, 1 <= a+b+c <= n",
                  "LPS": "omega(r) x^a y^b z^c / r^2, a+b+c <= n",
                  "Q2": "n = 2", "Q4": "n = 4"},
        "influence": {"const": "omega = 1", "gauss": "omega = exp(-r^2 / delta^2)"},
        "nu": nu,
        "rules": [dict(R, nodes=[list(p) for p in R["nodes"]]) for R in rules.values()],
    }
    with open(os.path.join(OUTDIR, "quadrature-rules.json"), "w", newline="\n") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(OUTDIR, "weights-tables.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_markdown(rules, nu))
    with open(os.path.join(OUTDIR, "weights-tables.tex"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_latex(rules, nu))
    print("\nWrote csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex "
          "(build the PDF with: pdflatex weights-tables).")


if __name__ == "__main__":
    from family import dp
    main(dp.nu_argument("Derive the Q2 and Q4 quadrature rules."))
