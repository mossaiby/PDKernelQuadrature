"""Derive the Q2 and Q4 quadrature rules for complete spherical peridynamic horizons.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

The source node is at the origin, the horizon is the ball of radius delta = m dx, and the
quadrature points are grid nodes x_i = dx <a_i, b_i, c_i> with integers a_i, b_i, c_i. Lengths
are in units of dx, so the weights are normalized by the cell volume: w_i = w_bar_i dx^3.

A rule integrates omega(r) f(x) over the ball, where omega is the influence function:

    int omega(r) f(x) dV  ~  sum_i w_i omega(r_i) f(x_i).

For a basis phi_1, ..., phi_Nb the weights solve (paper, eqs. ExactnessConditions, Optimization)

    min sum_i w_i^2   subject to   A w = g,   w_i > 0,

with A_ai = omega(r_i) phi_a(x_i) and g_a the exact integral of omega phi_a over the ball. When no
positivity constraint is active, the solution is the minimum-norm solution of A w = g. The script
computes it and stops with an error if any weight is not positive, since the constrained problem
would then need a different solver.

Bases (paper, eq. ModifiedBasis), with r = |x| and k = a + b + c:
    BB-PD:  x^a y^b z^c / r^3,  1 <= k <= n
    LPS:    x^a y^b z^c / r^2,  0 <= k <= n
    Q2: n = 2,  Q4: n = 4.
Influence functions:  const  omega = 1,   gauss  omega = exp(-r^2 / delta^2).

Node sets:
    full     every grid node with 0 < r <= m
    reduced  the classes listed in REDUCED_CLASSES below (chosen by the authors by trial and
             error, see the paper), each expanded by the 48 symmetries of the cube

Usage (needs numpy):  python derive_rules.py
Writes csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex next to this script
(build the PDF with: pdflatex weights-tables, twice for the references).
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

# Representatives <a, b, c>, a >= b >= c >= 0, of the symmetry classes in each reduced node set.
REDUCED_CLASSES = {
    3: [(1, 0, 0), (1, 1, 1), (2, 1, 0), (3, 0, 0), (2, 2, 1)],
    4: [(1, 0, 0), (1, 1, 1), (2, 1, 0), (3, 0, 0), (2, 2, 1), (3, 1, 1), (3, 2, 0)],
    5: [(1, 1, 1), (2, 0, 0), (3, 1, 1), (3, 3, 1), (5, 0, 0), (4, 3, 0)],
    6: [(1, 1, 0), (2, 0, 0), (2, 1, 1), (2, 2, 0), (3, 1, 0), (2, 2, 2), (3, 2, 1), (4, 0, 0),
        (4, 1, 1), (3, 3, 0), (4, 2, 0), (3, 3, 2), (4, 2, 2), (5, 1, 0), (4, 3, 1), (5, 2, 1),
        (4, 4, 0), (5, 3, 0), (4, 3, 3), (6, 0, 0), (4, 4, 2)],
}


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
    """All grid nodes with 0 < r <= m."""
    return sorted((p for p in itertools.product(range(-m, m + 1), repeat=3)
                   if 0 < sum(c * c for c in p) <= m * m), key=node_key)


def reduced_nodes(m):
    """The nodes of the full set whose class is listed in REDUCED_CLASSES[m]."""
    wanted = set(REDUCED_CLASSES[m])
    nodes = [p for p in full_nodes(m) if class_of(p) in wanted]
    missing = wanted - {class_of(p) for p in nodes}
    if missing:
        raise ValueError(f"m = {m}: reduced classes outside the horizon: {sorted(missing)}")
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


def derive(nodes, n, p, m, omega):
    """Positive minimum-norm weights for the given nodes, degree, power and influence function."""
    X = np.array(nodes, dtype=float)
    r = np.sqrt(np.einsum("ij,ij->i", X, X))
    om = influence(r, m, omega)
    B = basis(n, p)
    A = np.array([om * X[:, 0] ** a * X[:, 1] ** b * X[:, 2] ** c / r ** p for a, b, c in B])
    g = np.array([exact_integral(a, b, c, p, float(m), omega) for a, b, c in B])
    w, *_ = np.linalg.lstsq(A, g, rcond=None)   # minimum-norm solution of A w = g
    # The problem is invariant under the cube group, so the exact solution is too: average over
    # each class to remove the round-off differences between equivalent nodes.
    classes = {}
    for i, q in enumerate(nodes):
        classes.setdefault(class_of(q), []).append(i)
    spread = max(np.ptp(w[idx]) for idx in classes.values())
    for idx in classes.values():
        w[idx] = math.fsum(w[idx]) / len(idx)
    if w.min() <= 0.0:
        raise ValueError(f"m = {m}: minimum-norm weights are not all positive (min {w.min():.3e}); "
                         "a positivity constraint is active and needs a constrained solver")
    residual = np.abs(A @ w - g).max() / np.abs(g).max()
    return w, residual, spread


# ---------------------------------------------------------------- output

def rule_name(model, omega, kind, m):
    return f"{model}-{omega}-{'Full' if kind == 'full' else 'Reduced'}-M{m}"


def write_csv(path, nodes, weights):
    with open(path, "w", newline="\n") as f:
        f.write("a,b,c,w_Q2,w_Q4\n")
        for p, q2, q4 in zip(nodes, weights["Q2"], weights["Q4"]):
            f.write(f"{p[0]},{p[1]},{p[2]},{q2:.16e},{q4:.16e}\n")


def class_table(rules, model, kind, m):
    """Rows (representative, number of nodes, [const Q2, const Q4, gauss Q2, gauss Q4])."""
    cols = []
    nodes = None
    for omega in INFLUENCE:
        R = rules[(model, omega, kind, m)]
        nodes = R["nodes"]
        cols += [R["weights"]["Q2"], R["weights"]["Q4"]]
    classes = {}
    for i, p in enumerate(nodes):
        k = class_of(p)
        if k not in classes:
            classes[k] = [0, [c[i] for c in cols]]
        classes[k][0] += 1
    return [(k, *classes[k]) for k in sorted(classes, key=node_key)]


def r_text(r2):
    s = math.isqrt(r2)
    return str(s) if s * s == r2 else f"√{r2}"


def r_latex(r2):
    s = math.isqrt(r2)
    return f"${s}$" if s * s == r2 else rf"$\sqrt{{{r2}}}$"


def table_title(model, kind, m):
    return f"{'BB-PD' if model == 'BB' else 'LPS'}, {'full' if kind == 'full' else 'reduced'} rules, m = {m}"


def tables_markdown(rules):
    lines = [
        "# Quadrature rules: weights by symmetry class", "",
        "Normalized weights w̄ = w / Δx³ of the Q2 and Q4 rules of BB-PD (basis x^a y^b z^c / r³) and LPS",
        "(basis x^a y^b z^c / r²), for the constant and the Gaussian influence function, on the full node sets",
        "(all grid nodes with 0 < r ≤ δ = mΔx) and the reduced node sets. Each row is one class of nodes: the",
        "representative ⟨a, b, c⟩ with a ≥ b ≥ c ≥ 0 and all nodes obtained from it by permuting the",
        "coordinates and changing their signs (\"nodes\" gives their number). Coordinates are in units of Δx.",
        "All nodes of a class carry the same weight. Weights are rounded to 8 decimals here; the CSV and JSON",
        "files hold them to full double precision. Generated by `derive_rules.py`.", ""]
    keys = [(model, kind, m) for model in MODELS for kind in SETS for m in M_VALUES]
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
                         + " | ".join(f"{w:.8f}" for w in ws) + " |")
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
where $r = \|\mathbf{x}\|$ and the source node is not a quadrature point. The weights are positive and are the solution of smallest norm of the exactness conditions for the functions $\omega(r) \, x^{\alpha} y^{\beta} z^{\gamma} / r^{p}$, with $p = 3$ and $1 \leq \alpha + \beta + \gamma \leq n$ for bond-based peridynamics (BB-PD), and $p = 2$ and $\alpha + \beta + \gamma \leq n$ for the linear peridynamic solid (LPS). The rules Q2 and Q4 have $n = 2$ and $n = 4$. There is one set of weights for each model and each influence function, $\omega = 1$ or $\omega = \exp(-r^{2}/\delta^{2})$. In a code that uses the standard meshfree scheme, the factor $\beta_{ij} V_{j}$ of a node in a complete horizon is replaced by $w_{j}$.

The full node sets contain every grid node with $0 < r \leq \delta$. The reduced node sets contain only the classes listed in the tables of reduced rules; the other family nodes get zero weight. All rules of a given $m$ and type share the node set. Each row of a table is one class of nodes: the representative $\langle a, b, c \rangle$ with $a \geq b \geq c \geq 0$ and all nodes obtained from it by permuting the coordinates and changing their signs. All nodes of a class carry the same weight. Coordinates are in units of $\Delta x$, and the weights $\bar{w}$ are rounded to eight decimals.
"""


def tables_latex(rules):
    lines = [LATEX_HEAD]
    head = (r"  node $\langle a, b, c \rangle$ & $r / \Delta x$ & no.\ of nodes & "
            r"Q2, $\omega = 1$ & Q4, $\omega = 1$ & Q2, Gaussian & Q4, Gaussian \\")
    for model in MODELS:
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
                                 + " & ".join(f"${w:.8f}$" for w in ws) + r" \\")
                lines.append(r"\end{longtable}")
    lines += ["", r"\end{document}", ""]
    return "\n".join(lines)


def main():
    rules = {}
    print("rule                   basis  nodes  min weight   max weight   rel. residual  class spread")
    for model, p in MODELS.items():
        for omega in INFLUENCE:
            for kind in SETS:
                for m in M_VALUES:
                    nodes = full_nodes(m) if kind == "full" else reduced_nodes(m)
                    name = rule_name(model, omega, kind, m)
                    weights = {}
                    for n in DEGREES:
                        w, res, spread = derive(nodes, n, p, m, omega)
                        weights[f"Q{n}"] = w.tolist()
                        print(f"{name:22s} Q{n}  {len(nodes):6d}  {w.min():10.6f}  {w.max():11.6f}"
                              f"  {res:13.1e}  {spread:12.1e}")
                    rules[(model, omega, kind, m)] = dict(name=name, model=model, omega=omega, set=kind, m=m,
                                                          power=p, nodes=nodes, weights=weights)

    csv_dir = os.path.join(HERE, "csv")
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
                       "Generated by derive_rules.py.",
        "basis": {"BB": "omega(r) x^a y^b z^c / r^3, 1 <= a+b+c <= n",
                  "LPS": "omega(r) x^a y^b z^c / r^2, a+b+c <= n",
                  "Q2": "n = 2", "Q4": "n = 4"},
        "influence": {"const": "omega = 1", "gauss": "omega = exp(-r^2 / delta^2)"},
        "rules": [dict(R, nodes=[list(p) for p in R["nodes"]]) for R in rules.values()],
    }
    with open(os.path.join(HERE, "quadrature-rules.json"), "w", newline="\n") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(HERE, "weights-tables.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_markdown(rules))
    with open(os.path.join(HERE, "weights-tables.tex"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_latex(rules))
    print("\nWrote csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex "
          "(build the PDF with: pdflatex weights-tables).")


if __name__ == "__main__":
    main()
