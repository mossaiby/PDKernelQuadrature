"""Integration test of the paper (Section Integration test, table IntegrationTest).

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

Integrates p_i / r^p over the ball of radius delta = m dx, with omega = 1, dx = 1 and m = 3, for

    p1 = 7 x^2 + 6 y^2 + z^2 - 3 x y z - 3 z
    p2 = x^3 - 8 y^3 - 4 z^3 + 4 x y z + 7 x^2 z^2 - 3 y^2 z
    p3 = 3 x^2 y^2 z^2 - x^4 y^2 + 2 z^6
    p4 = y^2 (1 - cos(pi x / delta))

and p = 3 (BB-PD) or p = 2 (LPS), by
    standard  the standard scheme: family 0 < r < m + 1/2, partial-volume factor beta (paper, eq. Beta)
    C2        exactness for the ten monomials of degree <= 2, omega = 1, on the family and the source
              node, minimum-norm weights; the source node is left out for the singular integrands
    Q2, Q4    the full rules of the model with the constant influence function (quadrature-rules.json)
and prints the exact integrals and the relative errors. Also prints the C2 weights by class.

Usage:  python integration_test.py [M]     (needs numpy and scipy)
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "dispersion"))
import derive_rules as dr            # noqa: E402
import dispersion as dp              # noqa: E402

m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
delta = float(m)

# numerators as {(a, b, c): coefficient}
P1 = {(2, 0, 0): 7, (0, 2, 0): 6, (0, 0, 2): 1, (1, 1, 1): -3, (0, 0, 1): -3}
P2 = {(3, 0, 0): 1, (0, 3, 0): -8, (0, 0, 3): -4, (1, 1, 1): 4, (2, 0, 2): 7, (0, 2, 1): -3}
P3 = {(2, 2, 2): 3, (4, 2, 0): -1, (0, 0, 6): 2}


def poly(P, X):
    return sum(c * X[:, 0] ** a * X[:, 1] ** b * X[:, 2] ** cc for (a, b, cc), c in P.items())


def exact_poly(P, p):
    return sum(c * dr.exact_integral(a, b, cc, p, delta, "const") for (a, b, cc), c in P.items())


def exact_p4(p):
    """int over the ball of y^2 (1 - cos(pi x / delta)) / r^p, by Gauss-Legendre in r and the polar
    angle about the x axis (the azimuthal integral of y^2 gives pi r^2 sin^2)."""
    r, wr = np.polynomial.legendre.leggauss(200)
    r, wr = 0.5 * delta * (r + 1), 0.5 * delta * wr
    t, wt = np.polynomial.legendre.leggauss(200)        # t = cos(angle to the x axis)
    R, T = np.meshgrid(r, t, indexing="ij")
    f = math.pi * R ** 2 * (1 - T ** 2) * (1 - np.cos(math.pi * R * T / delta)) / R ** p * R ** 2
    return float(np.einsum("i,j,ij->", wr, wt, f))


def p4(X):
    return X[:, 1] ** 2 * (1 - np.cos(math.pi * X[:, 0] / delta))


# point sets
Xs, beta = dp.standard_rule(m)
nodes = np.array(dr.full_nodes(m), dtype=float)
# C2: monomials of degree <= 2, on the family and the source node, minimum norm
XC = np.vstack([np.zeros((1, 3)), nodes])
B2 = [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c <= 2]
A = np.array([XC[:, 0] ** a * XC[:, 1] ** b * XC[:, 2] ** c for a, b, c in B2])
g = np.array([dr.exact_integral(a, b, c, 0, delta, "const") for a, b, c in B2])
wC = A.T @ np.linalg.solve(A @ A.T, g)
assert wC.min() > 0, "C2 weight not positive"

with open(os.path.join(HERE, "quadrature-rules.json")) as f:
    rules = json.load(f)["rules"]


def rule(model):
    for q in rules:
        if q["model"] == model and q["omega"] == "const" and q["set"] == "full" and q["m"] == m:
            return np.array(q["nodes"], dtype=float), q["weights"]
    raise KeyError(model)


print(f"m = {m}, dx = 1, omega = 1")
print("C2 weights by class:")
seen = {}
for x, w in zip(XC, wC):
    seen.setdefault(dr.class_of(tuple(int(v) for v in x)), w)
for c, w in sorted(seen.items(), key=lambda kv: dr.node_key(kv[0])):
    print(f"  <{c[0]}, {c[1]}, {c[2]}>  r = {math.sqrt(sum(v * v for v in c)):.4f}  {w:.5f}")

print(f"\n{'integrand':10s} {'exact':>11s} {'standard':>9s} {'C2':>9s} {'Q2':>9s} {'Q4':>9s}")
for model, p in (("BB", 3), ("LPS", 2)):
    XR, W = rule(model)
    for name, fun, ex in (("p1", lambda X: poly(P1, X), exact_poly(P1, p)),
                          ("p2", lambda X: poly(P2, X), exact_poly(P2, p)),
                          ("p3", lambda X: poly(P3, X), exact_poly(P3, p)),
                          ("p4", p4, exact_p4(p))):
        def quad(X, w):
            r = np.sqrt((X ** 2).sum(1))
            keep = r > 0
            return float(np.sum(w[keep] * fun(X[keep]) / r[keep] ** p))
        vals = [quad(Xs, beta), quad(XC, wC), quad(XR, np.array(W["Q2"])), quad(XR, np.array(W["Q4"]))]
        errs = " ".join(f"{abs(v - ex) / abs(ex):9.2e}" for v in vals)
        print(f"{name}/r^{p:<6d} {ex:11.4f} {errs}")
