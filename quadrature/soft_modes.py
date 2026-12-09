"""Soft-mode check of the quadrature rules over the whole Brillouin zone.

For a plane wave u = U exp(i k.x) on the uniform grid (spacing 1), the linearized
force at a node is -K(k) U, with the 3x3 stiffness symbol

  BB-PD: K(k) = sum_j w_j om_j  xi xi^T / xi^3  (1 - cos k.xi)
  LPS:   K(k) = (30 mu / q) sum_j w_j om_j xi xi^T / xi^2 (1 - cos k.xi) + (kappa - 5 mu / 3) b b^T,
         b = (3 / q) sum_j w_j om_j xi sin(k.xi),  q = sum_j w_j om_j xi^2

(constant factors of BB-PD cancel in the ratios below). A rule has a soft mode where the
smallest eigenvalue of K is small. For each rule we report

  ratio = min over k of  lambda_min(K_rule(k)) / lambda_min(K_std(k)),

with k over the irreducible wedge 0 <= kz <= ky <= kx <= pi of the Brillouin zone
(the weights have the symmetry of the cube), k = 0 excluded. The standard scheme uses
the partial-volume factors of eq. (Beta) on the same family.

Usage: python soft_modes.py [n] > soft-modes.txt     (n wavenumbers per axis, default 33)
Prints a table and writes soft-modes.csv next to this script. select_reduced.py requires
ratio >= SOFT_MIN for every reduced rule.
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def read_rule(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    x = np.array([[float(r["a"]), float(r["b"]), float(r["c"])] for r in rows])
    w = {key: np.array([float(r[key]) for r in rows]) for key in ("w_Q2", "w_Q4")}
    return x, w


def standard(m):
    r = np.arange(-m - 1, m + 2)
    X, Y, Z = np.meshgrid(r, r, r, indexing="ij")
    x = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1).astype(float)
    xi = np.linalg.norm(x, axis=1)
    keep = (xi > 0) & (xi < m + 0.5)
    x, xi = x[keep], xi[keep]
    beta = np.where(xi <= m - 0.5, 1.0, m + 0.5 - xi)
    return x, beta


def wedge(n):
    t = np.linspace(0.0, math.pi, n)
    k = [(a, b, c) for i, a in enumerate(t) for j, b in enumerate(t[: i + 1]) for c in t[: j + 1]]
    k = np.array(k[1:])  # drop k = 0
    return k


def lam_min(model, x, w, om, k, nu):
    keep = w != 0
    x, w, om = x[keep], w[keep], om[keep]
    xi = np.linalg.norm(x, axis=1)
    n = x / xi[:, None]
    phase = k @ x.T  # (K, N)
    c1 = 1.0 - np.cos(phase)
    if model == "BB":
        a = w * om / xi
        K = np.einsum("kj,j,ja,jb->kab", c1, a, n, n)
    else:
        mu = 1.0 / (2.0 * (1.0 + nu))
        kappa = 1.0 / (3.0 * (1.0 - 2.0 * nu))
        q = np.sum(w * om * xi**2)
        K = (30.0 * mu / q) * np.einsum("kj,j,ja,jb->kab", c1, w * om, n, n)
        b = (3.0 / q) * np.einsum("kj,j,ja->ka", np.sin(phase), w * om * xi, n)
        K += (kappa - 5.0 * mu / 3.0) * np.einsum("ka,kb->kab", b, b)
    return np.linalg.eigvalsh(K)[:, 0]


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 33
    k = wedge(n)
    knorm = np.linalg.norm(k, axis=1)
    print(f"{len(k)} wavenumbers in the wedge; ratio = min_k lam_min(rule) / lam_min(std)")
    print(f"{'rule':34s} {'nodes':>6s} {'ratio':>7s}  {'at k / pi':18s} {'ratio |k|<=pi/m':>15s}")
    rows = []
    sets = [("csv", "1/3"), (os.path.join("nu-0.25", "csv"), "1/4")]
    for folder, nu_s in sets:
        nu = 1.0 / 3.0 if nu_s == "1/3" else 0.25
        for model in ("BB", "LPS"):
            if model == "BB" and nu_s == "1/4":
                continue
            for inf in ("const", "gauss"):
                for m in (3, 4, 5, 6):
                    xs, beta = standard(m)
                    om_f = (lambda r: np.ones_like(r)) if inf == "const" else (lambda r, m=m: np.exp(-(r / m) ** 2))
                    ls = lam_min(model, xs, beta, om_f(np.linalg.norm(xs, axis=1)), k, nu)
                    for kind in ("Full", "Reduced"):
                        path = os.path.join(HERE, folder, f"{model}-{inf}-{kind}-M{m}.csv")
                        if not os.path.exists(path):
                            continue
                        x, ws = read_rule(path)
                        om = om_f(np.linalg.norm(x, axis=1))
                        for deg in ("w_Q2", "w_Q4"):
                            w = ws[deg]
                            lr = lam_min(model, x, w, om, k, nu)
                            ratio = lr / ls
                            i = int(np.argmin(ratio))
                            near = knorm <= math.pi / m + 1e-12
                            rn = ratio[near].min() if near.any() else float("nan")
                            name = f"{model}{'' if model == 'BB' else ' nu=' + nu_s} {inf} {deg[2:]}{'-R' if kind == 'Reduced' else ''} m={m}"
                            kk = ", ".join(f"{v / math.pi:.2f}" for v in k[i])
                            print(f"{name:34s} {int(np.count_nonzero(w)):6d} {ratio[i]:7.3f}  ({kk:14s}) {rn:15.3f}")
                            rows.append([model, "" if model == "BB" else nu_s, inf, deg[2:]
                                         + ("-R" if kind == "Reduced" else ""), m, int(np.count_nonzero(w)),
                                         f"{ratio[i]:.4f}", *(f"{v / math.pi:.4f}" for v in k[i]), f"{rn:.4f}"])
    with open(os.path.join(HERE, "soft-modes.csv"), "w", newline="\n") as f:
        f.write("model,nu,influence,rule,m,active_nodes,min_ratio,kx_over_pi,ky_over_pi,kz_over_pi,"
                "min_ratio_k_le_pi_over_delta\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")


if __name__ == "__main__":
    main()
