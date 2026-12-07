"""Dispersion errors of the standard scheme and the Q2/Q4 rules for BB-PD and LPS.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

A plane wave travels along x through an unbounded body. For a rule with points x_i and weights
w_i (paper, eqs. DispersionBB, DilatationAmplitude, DispersionLPS; the LPS model of Silling et al.
2007):

  BB-PD:  rho omega_J^2 = c  sum_i w_i omega(r_i) x_J,i^2 / r_i^3 (1 - cos k x_i)
  LPS:    rho omega_J^2 = 30 mu / q  sum_i w_i omega(r_i) x_J,i^2 / r_i^2 (1 - cos k x_i)
                          + (kappa - 5 mu / 3) Theta_k^2            (L wave only)
          Theta_k = 3 / q  sum_i w_i omega(r_i) x_i sin k x_i,   q = sum_i w_i omega(r_i) r_i^2

with J = L (x_J = x) or T (x_J = y). Every integral, q included, uses the rule. Each model and
influence function uses its own Q2 and Q4 rules from ../quadrature/quadrature-rules.json (BB-PD:
basis x^a y^b z^c / r^3, LPS: x^a y^b z^c / r^2, both with the influence function built in; the
weights of Q4 are dispersion-optimal, for LPS for the Poisson's ratio nu of the material, see
../quadrature/family.py). The exact
frequency uses the same formulas with the integrals evaluated by Gauss-Legendre quadrature in
spherical coordinates. The micromodulus is calibrated so that BB-PD reproduces the dilatational
wave speed of CCM for nu = 1/4:  c = 3 E / (pi int_0^delta omega(r) r^3 dr).

Influence functions:  const   omega = 1
                      gauss   omega = exp(-r^2 / delta^2)

Output, one file per model, influence function, node set (full or reduced) and m, in
../paper/Figures/data/dispersion/<model>-<omega>-<set>-M<m>.csv, with columns

  k, eL_std, eL_Q2, eL_Q4, eT_std, eT_Q2, eT_Q4, wL_exact, wT_exact

where e = (omega_exact - omega_h) / c0 and w_exact = omega_exact / c0, c0 = sqrt(E / rho), all in
1/m. Also writes summary.csv with the mean |e| over 0 < k <= pi / delta.

Usage (needs numpy):  python dispersion.py [--nu NU]

nu is the Poisson's ratio of the LPS material, default 1/3 (a fraction such as 1/4 or a decimal).
For another value, only the LPS rules are evaluated: they are read from
../quadrature/nu-<NU>/quadrature-rules.json (derive them first with select_reduced.py --nu NU and
derive_rules.py --nu NU), and the results go to ../paper/Figures/data/dispersion/nu-<NU>/.
"""
import argparse
import fractions
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "paper", "Figures", "data", "dispersion")
RULES = os.path.join(HERE, "..", "quadrature", "quadrature-rules.json")

DELTA = 1.0e-3            # horizon [m]
NU_LPS = 1.0 / 3.0        # default Poisson's ratio of the LPS material
NK = 3142                 # wavenumbers 0 ... pi / delta
M_VALUES = (3, 4, 5, 6)
RULE_NAMES = ("Q2", "Q4")

INFLUENCE = {
    "const": lambda r: np.ones_like(r),
    "gauss": lambda r: np.exp(-(r / DELTA) ** 2),
}


# ---------------------------------------------------------------- Poisson's ratio

def parse_nu(text):
    """Poisson's ratio from the command line: a fraction (1/4) or a decimal (0.25)."""
    nu = float(fractions.Fraction(text))
    if not -1.0 < nu < 0.5:
        raise ValueError(f"Poisson's ratio {nu} outside (-1, 1/2)")
    return nu


def nu_folder(nu):
    """Subfolder of the rules and results for Poisson's ratio nu; '' for the default 1/3."""
    return "" if abs(nu - NU_LPS) < 1e-12 else f"nu-{nu:.6g}"


def nu_argument(description):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--nu", type=parse_nu, default=NU_LPS,
                    help="Poisson's ratio of the LPS material, e.g. 1/4 or 0.3 (default 1/3)")
    return ap.parse_args().nu


# ---------------------------------------------------------------- rules

def load_rules(path=RULES):
    with open(path) as f:
        data = json.load(f)
    rules = {}
    for rule in data["rules"]:
        X = np.array(rule["nodes"], dtype=float)
        key = (rule["model"], rule["omega"], rule["set"], rule["m"])
        rules[key] = (X, {b: np.array(rule["weights"][b]) for b in RULE_NAMES})
    return rules


def standard_rule(m):
    """Grid nodes with 0 < r < m + 1/2 (units of dx) and the partial-volume factors (paper, eq. Beta).

    The cell of a node with m - 1/2 < r < m + 1/2 is partly inside the horizon, so these nodes,
    including those just outside it, get beta = m + 1/2 - r."""
    rng = np.arange(-m, m + 1)
    X = np.array(np.meshgrid(rng, rng, rng, indexing="ij")).reshape(3, -1).T.astype(float)
    r = np.sqrt((X ** 2).sum(1))
    keep = (r > 0) & (r < m + 0.5 - 1e-12)
    X, r = X[keep], r[keep]
    beta = np.where(r <= m - 0.5, 1.0, m + 0.5 - r)
    return X, beta


# ---------------------------------------------------------------- integrals

class Integrals:
    """The four integrals of the dispersion relations for one point set, as functions of k.

    X are the points [m], w their weights [m^3], om the influence function at the points.
    """

    def __init__(self, X, w, om, r=None):
        self.x, self.y = X[:, 0], X[:, 1]
        if r is None:
            r = np.sqrt((X ** 2).sum(1))
        self.wbb = w * om / r ** 3
        self.wlps = w * om / r ** 2
        self.wth = w * om
        self.q = np.sum(w * om * r ** 2)

    def at(self, k):
        V = np.stack([self.wbb * self.x ** 2, self.wbb * self.y ** 2,
                      self.wlps * self.x ** 2, self.wlps * self.y ** 2], axis=1)
        C, S = [], []
        for kc in np.array_split(np.atleast_1d(k), max(1, len(k) * len(self.x) // 2_000_000)):
            arg = np.outer(kc, self.x)
            C.append((1.0 - np.cos(arg)) @ V)
            S.append(np.sin(arg) @ (self.wth * self.x))
        C, S = np.concatenate(C), np.concatenate(S)
        return dict(bbL=C[:, 0], bbT=C[:, 1], lpsL=C[:, 2], lpsT=C[:, 3],
                    th=3.0 / self.q * S, q=self.q)


class ExactIntegrals(Integrals):
    """Gauss-Legendre in r and t = cos(theta), analytic in the azimuth."""

    def __init__(self, omega, n=400):
        tr, wr = np.polynomial.legendre.leggauss(n)
        tt, wt = np.polynomial.legendre.leggauss(n)
        r = 0.5 * DELTA * (tr + 1.0)
        wr = 0.5 * DELTA * wr
        R, T = np.meshgrid(r, tt, indexing="ij")
        W = np.outer(wr, wt) * R ** 2 * 2.0 * math.pi           # dV = r^2 dr dt dphi
        R, T, W = R.ravel(), T.ravel(), W.ravel()
        # Points on the meridian phi = 0; y^2 is replaced by its azimuthal mean r^2 (1 - t^2) / 2.
        X = np.stack([R * T, R * np.sqrt((1.0 - T ** 2) / 2.0), 0.0 * R], axis=1)
        super().__init__(X, W, omega(R), r=R)


# ---------------------------------------------------------------- dispersion relations

def frequencies(I, model, j3, nu=NU_LPS):
    """omega / c0 [1/m] of L and T waves from the integrals I (dict of arrays over k)."""
    if model == "BB":
        c_over_e = 3.0 / (math.pi * j3)
        wl, wt = c_over_e * I["bbL"], c_over_e * I["bbT"]
    else:
        mu = 1.0 / (2.0 * (1.0 + nu))               # moduli divided by E
        kappa = 1.0 / (3.0 * (1.0 - 2.0 * nu))
        wl = 30.0 * mu / I["q"] * I["lpsL"] + (kappa - 5.0 * mu / 3.0) * I["th"] ** 2
        wt = 30.0 * mu / I["q"] * I["lpsT"]
    return np.sqrt(np.maximum(wl, 0.0)), np.sqrt(np.maximum(wt, 0.0))


def main(nu=NU_LPS):
    sub = nu_folder(nu)
    out = os.path.join(OUT, sub)
    os.makedirs(out, exist_ok=True)
    rules = load_rules(os.path.join(os.path.dirname(RULES), sub, "quadrature-rules.json"))
    models = ("BB", "LPS") if not sub else ("LPS",)
    k = np.linspace(0.0, math.pi / DELTA, NK)
    summary = []
    for oname, omega in INFLUENCE.items():
        rr, ww = np.polynomial.legendre.leggauss(400)
        rr = 0.5 * DELTA * (rr + 1.0)
        j3 = float(np.sum(0.5 * DELTA * ww * omega(rr) * rr ** 3))
        exact = ExactIntegrals(omega)
        Iex = exact.at(k)
        for model in models:
            exL, exT = frequencies(Iex, model, j3, nu)
            for m in M_VALUES:
                dx = DELTA / m
                Xs, beta = standard_rule(m)
                Xs = Xs * dx
                std = frequencies(Integrals(Xs, beta * dx ** 3, omega(np.sqrt((Xs ** 2).sum(1)))).at(k),
                                  model, j3, nu)
                for sname in ("full", "reduced"):
                    X, W = rules[(model, oname, sname, m)]
                    X = X * dx
                    om = omega(np.sqrt((X ** 2).sum(1)))
                    res = {"std": std}
                    for b in RULE_NAMES:
                        res[b] = frequencies(Integrals(X, W[b] * dx ** 3, om).at(k), model, j3, nu)
                    cols = [k]
                    for wave, ex in ((0, exL), (1, exT)):
                        cols += [ex - res[n][wave] for n in ("std",) + RULE_NAMES]
                    cols += [exL, exT]
                    tag = f"{model}-{oname}-{'Full' if sname == 'full' else 'Reduced'}-M{m}"
                    np.savetxt(os.path.join(out, tag + ".csv"), np.column_stack(cols), delimiter=",",
                               fmt="%.10g", header="k,eL_std,eL_Q2,eL_Q4,eT_std,eT_Q2,eT_Q4,wL_exact,wT_exact",
                               comments="")
                    for wave, ex in ((0, exL), (1, exT)):
                        row = [model, oname, sname, m, "LT"[wave]]
                        row += [float(np.mean(np.abs(ex - res[n][wave])[1:])) for n in ("std",) + RULE_NAMES]
                        summary.append(row)
                        print(*row[:5], *(f"{v:8.2f}" for v in row[5:]))
    with open(os.path.join(out, "summary.csv"), "w", newline="\n") as f:
        f.write("model,omega,set,m,wave,std,Q2,Q4\n")
        for row in summary:
            f.write(",".join(map(str, row[:5])) + "," + ",".join(f"{v:.6g}" for v in row[5:]) + "\n")


if __name__ == "__main__":
    main(nu_argument("Dispersion errors of the standard scheme and the Q2/Q4 rules."))
