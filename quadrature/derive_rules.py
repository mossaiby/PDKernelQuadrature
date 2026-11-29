"""Derive the Q0 and Q2 quadrature rules for complete spherical peridynamic horizons.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

The source node is at the origin, the horizon is the ball of radius delta = m dx, and the
quadrature points are grid nodes x_i = dx <a_i, b_i, c_i> with integers a_i, b_i, c_i. Lengths
are in units of dx, so the weights are normalized by the cell volume: w_i = w_bar_i dx^3.

For a basis phi_1, ..., phi_Nb the weights solve (paper, eqs. ExactnessConditions, Optimization)

    min sum_i w_i^2   subject to   A w = g,   w_i > 0,

with A_ai = phi_a(x_i) and g_a the exact integral of phi_a over the ball. When no positivity
constraint is active, the solution is the minimum-norm solution of A w = g. The script computes
it and stops with an error if any weight is not positive, since the constrained problem would
then need a different solver.

Bases (paper, eq. ModifiedBasis), with r = |x|:
    Q0:  1 / r^2
    Q2:  x^a y^b z^c / r^2,  a + b + c <= 2   (ten functions)

Node sets:
    full     every grid node with 0 < r <= m
    reduced  the classes listed in REDUCED_CLASSES below (chosen by the authors by trial and
             error, see the paper), each expanded by the 48 symmetries of the cube

Usage (needs numpy):  python derive_rules.py
Writes csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex next to this script
(build the PDF with: pdflatex weights-tables, twice for the references), and compares the
weights with the authors' notebook values in source/notebook-weights.json if that file exists.
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M_VALUES = (3, 4, 5, 6)

# Representatives <a, b, c>, a >= b >= c >= 0, of the symmetry classes in each reduced node set.
REDUCED_CLASSES = {
    3: [(1, 0, 0), (1, 1, 1), (2, 1, 0), (3, 0, 0), (2, 2, 1)],
    4: [(1, 0, 0), (1, 1, 1), (2, 1, 0), (3, 0, 0), (2, 2, 1), (3, 1, 1), (3, 2, 0)],
    5: [(1, 1, 1), (2, 0, 0), (3, 1, 1), (3, 3, 1), (5, 0, 0), (4, 3, 0)],
    6: [(1, 1, 0), (2, 0, 0), (2, 1, 1), (2, 2, 0), (3, 1, 0), (2, 2, 2), (3, 2, 1), (4, 0, 0),
        (4, 1, 1), (3, 3, 0), (4, 2, 0), (3, 3, 2), (4, 2, 2), (5, 1, 0), (4, 3, 1), (5, 2, 1),
        (4, 4, 0), (5, 3, 0), (4, 3, 3), (6, 0, 0), (4, 4, 2)],
}

BASES = {
    "Q0": [(0, 0, 0)],
    "Q2": [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c <= 2],
}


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


def exact_integral(a, b, c, delta):
    """Integral of x^a y^b z^c / r^2 over the ball of radius delta (paper, eq. ExactIntegrals)."""
    k = a + b + c
    return delta ** (k + 1) / (k + 1) * sphere_moment(a, b, c)


def system(nodes, basis, m):
    """Matrix A (basis functions at the nodes) and right-hand side g (exact integrals)."""
    X = np.array(nodes, dtype=float)
    r2 = np.einsum("ij,ij->i", X, X)
    A = np.array([X[:, 0] ** a * X[:, 1] ** b * X[:, 2] ** c / r2 for a, b, c in basis])
    g = np.array([exact_integral(a, b, c, float(m)) for a, b, c in basis])
    return A, g


def derive(nodes, basis, m):
    """Positive minimum-norm weights for the given nodes and basis."""
    A, g = system(nodes, basis, m)
    w, *_ = np.linalg.lstsq(A, g, rcond=None)   # minimum-norm solution of A w = g
    # The problem is invariant under the cube group, so the exact solution is too: average over
    # each class to remove the round-off differences between equivalent nodes.
    classes = {}
    for i, p in enumerate(nodes):
        classes.setdefault(class_of(p), []).append(i)
    spread = max(np.ptp(w[idx]) for idx in classes.values())
    for idx in classes.values():
        w[idx] = math.fsum(w[idx]) / len(idx)
    if w.min() <= 0.0:
        raise ValueError(f"m = {m}: minimum-norm weights are not all positive (min {w.min():.3e}); "
                         "a positivity constraint is active and needs a constrained solver")
    residual = np.abs(A @ w - g).max() / g[0]
    return w, residual, spread


# ---------------------------------------------------------------- output

def write_csv(path, nodes, weights):
    with open(path, "w", newline="\n") as f:
        f.write("a,b,c,w_Q0,w_Q2\n")
        for p, q0, q2 in zip(nodes, weights["Q0"], weights["Q2"]):
            f.write(f"{p[0]},{p[1]},{p[2]},{q0:.16e},{q2:.16e}\n")


def r_text(r2):
    s = math.isqrt(r2)
    return str(s) if s * s == r2 else f"√{r2}"


def tables_markdown(rules):
    lines = [
        "# Quadrature rules: weights by symmetry class", "",
        "Normalized weights w̄ = w / Δx³ of the Q0 and Q2 rules, for the full node sets (all grid nodes with",
        "0 < r ≤ δ = mΔx) and the reduced node sets. Each row is one class of nodes: the representative",
        "⟨a, b, c⟩ with a ≥ b ≥ c ≥ 0 and all nodes obtained from it by permuting the coordinates and changing",
        "their signs (\"nodes\" gives their number). Coordinates are in units of Δx. All nodes of a class",
        "carry the same weight. Weights are rounded to 10 decimals here; the CSV and JSON files hold them",
        "to full double precision. Generated by `derive_rules.py`.", ""]
    titles = [f"{'Full' if R['set'] == 'full' else 'Reduced'} rules, m = {R['m']}" for R in rules]
    lines += [f"- [{t}](#{t.lower().replace(',', '').replace(' = ', '--').replace(' ', '-')})" for t in titles]
    lines.append("")
    for t, R in zip(titles, rules):
        classes = {}
        for p, q0, q2 in zip(R["nodes"], R["weights"]["Q0"], R["weights"]["Q2"]):
            classes.setdefault(class_of(p), [0, q0, q2])[0] += 1
        keys = sorted(classes, key=node_key)
        lines += [f"## {t}", "", f"{len(R['nodes'])} nodes in {len(keys)} classes.", "",
                  "| node ⟨a, b, c⟩ | r / Δx | nodes | Q0 | Q2 |", "|---|---|---:|---:|---:|"]
        for k in keys:
            n, q0, q2 = classes[k]
            lines.append(f"| ⟨{k[0]}, {k[1]}, {k[2]}⟩ | {r_text(sum(c * c for c in k))} | {n} "
                         f"| {q0:.10f} | {q2:.10f} |")
        lines.append("")
    return "\n".join(lines)


def class_rows(R):
    """(representative, number of nodes, Q0 weight, Q2 weight) for each class, sorted by distance."""
    classes = {}
    for p, q0, q2 in zip(R["nodes"], R["weights"]["Q0"], R["weights"]["Q2"]):
        classes.setdefault(class_of(p), [0, q0, q2])[0] += 1
    return [(k, *classes[k]) for k in sorted(classes, key=node_key)]


def r_latex(r2):
    s = math.isqrt(r2)
    return f"${s}$" if s * s == r2 else rf"$\sqrt{{{r2}}}$"


LATEX_HEAD = r"""% Generated by derive_rules.py; do not edit. Build with: pdflatex weights-tables
\documentclass[10pt,a4paper]{article}
\usepackage[lcgreekalpha]{stix2}
\usepackage[scaled=0.95,varqu]{zi4}
\usepackage{amsmath}
\usepackage[margin=2.5cm]{geometry}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage[hidelinks,colorlinks=true,citecolor=blue,linkcolor=red,urlcolor=green,pdfstartview=]{hyperref}

\title{Supplementary material: weights of the Q0 and Q2 quadrature rules for complete spherical horizons}
\author{Mahsa Sotudeh \and Farshid Mossaiby}
\date{}

\begin{document}

\maketitle

This document lists the quadrature rules of the paper \emph{Kernel-adapted quadratures with reduced integration for three-dimensional peridynamics}, for horizon-to-spacing ratios $m = \delta / \Delta x = 3$, $4$, $5$ and $6$. The same data are available in machine-readable form (CSV and JSON), together with the code that derives them, at \url{https://github.com/mossaiby/PDKernelQuadrature/tree/main/quadrature}.

The source node is at the origin and its horizon is the ball of radius $\delta = m \Delta x$. A rule replaces the integral over the horizon by a sum over grid nodes:
%
\begin{equation*}
  \int_{\|\mathbf{x}\| \leq \delta} f(\mathbf{x}) \, \mathrm{d}V \approx \sum_{i} w_{i} \, f(\mathbf{x}_{i}), \qquad \mathbf{x}_{i} = \Delta x \langle a_{i}, b_{i}, c_{i} \rangle, \qquad w_{i} = \bar{w}_{i} \, \Delta x^{3},
\end{equation*}
%
where the source node is not a quadrature point. The weights are positive and are the solution of smallest norm of the exactness conditions for the basis $1/r^{2}$ (Q0) or $x^{\alpha} y^{\beta} z^{\gamma} / r^{2}$ with $\alpha + \beta + \gamma \leq 2$ (Q2), with $r = \|\mathbf{x}\|$. In a code that uses the standard meshfree scheme, the factor $\beta_{ij} V_{j}$ of a node in a complete horizon is replaced by $w_{j}$.

The full node sets contain every grid node with $0 < r \leq \delta$. The reduced node sets contain only the classes listed in Tables~\ref{table:ReducedM3}--\ref{table:ReducedM6}; the other family nodes get zero weight. Q0 and Q2 share the node set for a given $m$ and type. Each row of a table is one class of nodes: the representative $\langle a, b, c \rangle$ with $a \geq b \geq c \geq 0$ and all nodes obtained from it by permuting the coordinates and changing their signs. All nodes of a class carry the same weight. Coordinates are in units of $\Delta x$, and the weights $\bar{w}$ are rounded to ten decimals.
"""


def tables_latex(rules):
    lines = [LATEX_HEAD]
    for R in rules:
        kind = "Full" if R["set"] == "full" else "Reduced"
        rows = class_rows(R)
        lines += [
            "",
            r"\begin{longtable}{ccrrr}",
            rf"  \caption{{{kind} rules, $m = {R['m']}$: ${len(R['nodes'])}$ nodes in ${len(rows)}$ classes.}}"
            rf"\label{{table:{kind}M{R['m']}}} \\",
            r"  \toprule",
            r"  node $\langle a, b, c \rangle$ & $r / \Delta x$ & no.\ of nodes & Q0 & Q2 \\",
            r"  \midrule",
            r"  \endfirsthead",
            r"  \toprule",
            r"  node $\langle a, b, c \rangle$ & $r / \Delta x$ & no.\ of nodes & Q0 & Q2 \\",
            r"  \midrule",
            r"  \endhead",
            r"  \bottomrule",
            r"  \endlastfoot",
        ]
        for k, n, q0, q2 in rows:
            lines.append(rf"  $\langle {k[0]}, {k[1]}, {k[2]} \rangle$ & {r_latex(sum(c * c for c in k))} & ${n}$ "
                         rf"& ${q0:.10f}$ & ${q2:.10f}$ \\")
        lines.append(r"\end{longtable}")
    lines += ["", r"\end{document}", ""]
    return "\n".join(lines)


def compare_with_notebook(rules):
    path = os.path.join(HERE, "source", "notebook-weights.json")
    if not os.path.exists(path):
        return
    nb = {(R["set"], R["m"]): R for R in json.load(open(path))["rules"]}
    print("\nComparison with the authors' notebook (source/notebook-weights.json):")
    for R in rules:
        N = nb[(R["set"], R["m"])]
        if {tuple(p) for p in N["nodes"]} != set(R["nodes"]):
            print(f"  {R['name']}: node sets differ")
            continue
        W = {tuple(p): (q0, q2) for p, q0, q2 in zip(N["nodes"], N["weights"]["Q0"], N["weights"]["Q2"])}
        d = [max(abs(w - W[p][j]) for p, w in zip(R["nodes"], R["weights"][q]))
             for j, q in enumerate(("Q0", "Q2"))]
        print(f"  {R['name']:11s} same nodes, max |difference| Q0 {d[0]:.1e}, Q2 {d[1]:.1e}")


def main():
    rules = []
    print("rule         basis  nodes  min weight   max weight   rel. residual  class spread")
    for kind in ("full", "reduced"):
        for m in M_VALUES:
            nodes = full_nodes(m) if kind == "full" else reduced_nodes(m)
            name = f"{'Full' if kind == 'full' else 'Reduced'}-M{m}"
            weights = {}
            for q, basis in BASES.items():
                w, res, spread = derive(nodes, basis, m)
                weights[q] = w.tolist()
                print(f"{name:12s} {q:5s} {len(nodes):6d}  {w.min():10.6f}  {w.max():11.6f}"
                      f"  {res:13.1e}  {spread:12.1e}")
            rules.append(dict(name=name, set=kind, m=m, nodes=nodes, weights=weights))

    os.makedirs(os.path.join(HERE, "csv"), exist_ok=True)
    for R in rules:
        write_csv(os.path.join(HERE, "csv", R["name"] + ".csv"), R["nodes"], R["weights"])
    out = {
        "description": "Quadrature rules for complete spherical peridynamic horizons on a uniform cubic "
                       "grid (Sotudeh and Mossaiby, Kernel-adapted quadratures with reduced integration "
                       "for three-dimensional peridynamics). Node offsets are in units of the grid "
                       "spacing dx; weights are normalized by the cell volume, w_i = w_bar_i * dx^3. "
                       "The horizon is delta = m * dx, and the source node (0,0,0) is not a quadrature "
                       "point. Generated by derive_rules.py.",
        "basis": {"Q0": "1/r^2", "Q2": "x^a y^b z^c / r^2, a+b+c <= 2 (10 functions)"},
        "rules": [dict(R, nodes=[list(p) for p in R["nodes"]]) for R in rules],
    }
    with open(os.path.join(HERE, "quadrature-rules.json"), "w", newline="\n") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(HERE, "weights-tables.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_markdown(rules))
    with open(os.path.join(HERE, "weights-tables.tex"), "w", encoding="utf-8", newline="\n") as f:
        f.write(tables_latex(rules))
    print("\nWrote csv/, quadrature-rules.json, weights-tables.md and weights-tables.tex "
          "(build the PDF with: pdflatex weights-tables).")
    compare_with_notebook(rules)


if __name__ == "__main__":
    main()
