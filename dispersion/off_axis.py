"""Dispersion errors along the face and body diagonals of the grid, [110] and [111].

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

dispersion.py evaluates plane waves along the grid axis [100], the direction the dispersion-optimal
weights are fitted to. This script repeats the evaluation for waves along a unit vector n with
polarization p (L: p = n; T: p perpendicular to n):

  BB-PD:  rho omega^2 = c  sum_i w_i omega(r_i) (xi_i . p)^2 / r_i^3 (1 - cos k xi_i . n)
  LPS:    rho omega^2 = 30 mu / q  sum_i w_i omega(r_i) (xi_i . p)^2 / r_i^2 (1 - cos k xi_i . n)
                        + (kappa - 5 mu / 3) Theta_k^2              (L wave only)
          Theta_k = 3 / q  sum_i w_i omega(r_i) (xi_i . n) sin k xi_i . n

For a rule with the symmetry of the cube, n and the chosen p are eigenvectors of the stiffness
symbol along [100], [110] and [111], so these are the frequencies of the discrete model. The exact
continuum is isotropic, so its frequencies are those of dispersion.py. Directions and polarizations:

  [100]  L, T = [010]
  [110]  L, T1 = [001], T2 = [1-10]
  [111]  L, T = [1-10]   (the two T waves have the same frequency)

Output: off-axis.csv in ../paper/Figures/data/dispersion/, one row per model, influence function,
m, direction, wave and rule (std, Q2, Q4, Q2-R, Q4-R), with the mean |e| / c0 [1/m] over
0 < k <= pi / delta, its ratio to the standard scheme, and the fraction of wavenumbers at which
|e| exceeds |e_std|. Also prints a table. LPS with nu = 1/3.

Usage (needs numpy):  python off_axis.py > off-axis.txt
"""
import math
import os

import numpy as np

import dispersion as dp

S2, S3 = math.sqrt(2.0), math.sqrt(3.0)
DIRECTIONS = {
    "100": (np.array([1.0, 0.0, 0.0]), {"L": np.array([1.0, 0.0, 0.0]), "T": np.array([0.0, 1.0, 0.0])}),
    "110": (np.array([1.0, 1.0, 0.0]) / S2, {"L": np.array([1.0, 1.0, 0.0]) / S2,
                                            "T1": np.array([0.0, 0.0, 1.0]),
                                            "T2": np.array([1.0, -1.0, 0.0]) / S2}),
    "111": (np.array([1.0, 1.0, 1.0]) / S3, {"L": np.array([1.0, 1.0, 1.0]) / S3,
                                            "T": np.array([1.0, -1.0, 0.0]) / S2}),
}


def frequency(X, w, om, n, p, model, j3, k, nu):
    """omega / c0 of the wave along n with polarization p, for the rule (X [m], w [m^3], om)."""
    r = np.sqrt((X ** 2).sum(1))
    Xr = np.stack([X @ n, X @ p, np.zeros(len(X))], axis=1)
    I = dp.Integrals(Xr, w, om, r=r).at(k)
    wl, wt = dp.frequencies(I, model, j3, nu)
    return wl if np.allclose(p, n) else wt


def main():
    rules = dp.load_rules()
    k = np.linspace(0.0, math.pi / dp.DELTA, dp.NK)
    rows = []
    print(f"{'model':5} {'omega':5} m dir  wave {'std':>8} {'Q2/std':>8} {'Q4/std':>8} "
          f"{'Q2-R/std':>8} {'Q4-R/std':>8}   share of k with |e| > |e_std|: Q4, Q4-R")
    for oname, omega in dp.INFLUENCE.items():
        rr, ww = np.polynomial.legendre.leggauss(400)
        rr = 0.5 * dp.DELTA * (rr + 1.0)
        j3 = float(np.sum(0.5 * dp.DELTA * ww * omega(rr) * rr ** 3))
        Iex = dp.ExactIntegrals(omega).at(k)
        exact = {}
        for model in ("BB", "LPS"):
            exact[model] = dp.frequencies(Iex, model, j3, dp.NU_LPS)
            for m in dp.M_VALUES:
                dx = dp.DELTA / m
                Xs, beta = dp.standard_rule(m)
                Xs = Xs * dx
                sets = {"std": (Xs, beta * dx ** 3)}
                for sname, suffix in (("full", ""), ("reduced", "-R")):
                    X, W = rules[(model, oname, sname, m)]
                    for b in dp.RULE_NAMES:
                        sets[b + suffix] = (X * dx, W[b] * dx ** 3)
                for dname, (n, pols) in DIRECTIONS.items():
                    for wave, p in pols.items():
                        ex = exact[model][0] if wave == "L" else exact[model][1]
                        err = {}
                        for name, (X, w) in sets.items():
                            om = omega(np.sqrt((X ** 2).sum(1)))
                            err[name] = np.abs(ex - frequency(X, w, om, n, p, model, j3, k, dp.NU_LPS))[1:]
                        es = err["std"]
                        for name, e in err.items():
                            rows.append((model, oname, m, dname, wave, name, e.mean(), e.mean() / es.mean(),
                                         float(np.mean(e > es))))
                        print(f"{model:5} {oname:5} {m} {dname}  {wave:4} {es.mean():8.3g} "
                              + " ".join(f"{err[nm].mean() / es.mean():8.2g}"
                                         for nm in ("Q2", "Q4", "Q2-R", "Q4-R"))
                              + f"   {np.mean(err['Q4'] > es):.2f}, {np.mean(err['Q4-R'] > es):.2f}")
    out = os.path.join(dp.OUT, "off-axis.csv")
    with open(out, "w", newline="\n") as f:
        f.write("model,omega,m,direction,wave,rule,mean_abs_err,ratio_to_std,share_above_std\n")
        for r in rows:
            f.write(",".join(map(str, r[:6])) + f",{r[6]:.6g},{r[7]:.6g},{r[8]:.4f}\n")


if __name__ == "__main__":
    main()
