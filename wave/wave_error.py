"""Error of a pdwave run against the exact solution of the continuous model.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

pdwave (../cpp/src/pdwave.cpp) moves a Gaussian pulse u0 through a periodic box of N^3 nodes
with velocity Verlet, from zero velocity, and writes the final displacement u_h. On the periodic
grid, u0 is the trigonometric interpolant of its samples,

  u0(x) = sum_k  u0^(k) exp(i k . x),     k in 2 pi / L * {-N/2 ... N/2 - 1}^3,

and every Fourier mode of the linearized model evolves on its own. The continuous model with the
same horizon is isotropic: a mode with wave vector k splits into a longitudinal part, along
k^ = k / |k|, and a transverse part, each with the exact frequency of its wave,

  BB-PD:  rho omega_J^2 = 4 pi c  int_0^delta omega(r) r A_J(k r) dr
  LPS:    rho omega_J^2 = 120 pi mu / q  int_0^delta omega(r) r^2 A_J(k r) dr
                          + (kappa - 5 mu / 3) Theta^2                       (L only)
          Theta = 12 pi / q  int_0^delta omega(r) r^3 j1(k r) dr,  q = 4 pi int_0^delta omega(r) r^4 dr
  A_L(a) = 1/3 - j0(a) + 2 j1(a) / a,   A_T(a) = 1/3 - j1(a) / a

(j0, j1: spherical Bessel functions; the angular integrals of the dispersion relations, paper,
eqs. DispersionBB and DispersionLPS, over the unit sphere). Velocity Verlet from zero velocity
gives a mode of frequency omega the amplitude cos(n theta) after n steps, cos theta =
1 - (omega dt)^2 / 2, exactly. The reference u_ref therefore applies the same factor with the
exact omega: the difference u_h - u_ref is the error of the spatial discretization alone, for
the same time step.

With --check, the script also evolves u0 with the symbol of the discrete operator of the run
(the rule or the standard scheme on the periodic grid, a 3 x 3 matrix for every k),

  BB-PD:  D(k) = c  sum_s W_s omega_s xi_s xi_s^T / xi_s^3 (1 - cos k . xi_s)
  LPS:    D(k) = 30 mu / q_h  sum_s W_s omega_s xi^_s xi^_s^T (1 - cos k . xi_s)
                 + 3 (3 kappa - 5 mu) / q_h^2  g g^T,   g = sum_s W_s omega_s xi_s sin k . xi_s

and reports its difference from u_h, which tests the code (it should be of the order of the
amplitude of the pulse, about 1e-9, from the geometric nonlinearity, and of round-off).

Output: one line per run (also appended to --table, a CSV): model, influence function, scheme,
m, bonds per node, bond evaluations, run time, and the relative error
||u_h - u_ref||_2 / ||u_ref||_2 over the nodes.

Usage (needs numpy):  python wave_error.py PREFIX [PREFIX ...] [--check] [--table FILE]
"""
import argparse
import csv
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QUAD = os.path.join(HERE, "..", "quadrature")


def influence(name, r, delta):
    return np.ones_like(r) if name == "const" else np.exp(-(r / delta) ** 2)


def bessel_terms(a):
    """A_L(a), A_T(a) and j1(a), with series for small a (no cancellation)."""
    a = np.asarray(a, dtype=float)
    small = a < 0.1
    s = np.where(small, 1.0, a)
    j0 = np.sin(s) / s
    j1a = (np.sin(s) / s - np.cos(s)) / s ** 2           # j1(a) / a
    AL = 1.0 / 3.0 - j0 + 2.0 * j1a
    AT = 1.0 / 3.0 - j1a
    a2 = a * a
    AL_s = a2 * (1 / 10 - a2 * (1 / 168 - a2 * (1 / 6480 - a2 / 443520)))
    AT_s = a2 * (1 / 30 - a2 * (1 / 840 - a2 * (1 / 45360 - a2 / 3991680)))
    j1a_s = 1 / 3 - a2 * (1 / 30 - a2 * (1 / 840 - a2 * (1 / 45360 - a2 / 3991680)))
    AL = np.where(small, AL_s, AL)
    AT = np.where(small, AT_s, AT)
    j1 = a * np.where(small, j1a_s, j1a)
    return AL, AT, j1


def exact_omega2(kmag, run, n=400):
    """rho omega^2 / rho of the L and T waves of the continuous model, for |k| in kmag."""
    delta, om = run["delta"], run["omega"]
    t, w = np.polynomial.legendre.leggauss(n)
    r = 0.5 * delta * (t + 1.0)
    w = 0.5 * delta * w
    wr = w * influence(om, r, delta)
    AL, AT, j1 = bessel_terms(np.outer(kmag, r))
    rho = run["rho"]
    if run["model"] == "BB":
        c = run["c"]
        wl = 4 * math.pi * c * (AL @ (wr * r)) / rho
        wt = 4 * math.pi * c * (AT @ (wr * r)) / rho
    else:
        mu, kappa = run["mu"], run["kappa"]
        q = 4 * math.pi * np.sum(wr * r ** 4)
        th = 12 * math.pi / q * (j1 @ (wr * r ** 3))
        wl = (120 * math.pi * mu / q * (AL @ (wr * r ** 2)) + (kappa - 5 * mu / 3) * th ** 2) / rho
        wt = 120 * math.pi * mu / q * (AT @ (wr * r ** 2)) / rho
    return wl, wt


def verlet_factor(omega2, dt, steps):
    """Amplitude after `steps` velocity-Verlet steps from zero velocity: cos(steps theta)."""
    c = 1.0 - 0.5 * omega2 * dt * dt
    if np.any(np.abs(c) > 1.0 + 1e-12):
        raise ValueError("time step beyond the stability limit of velocity Verlet")
    return np.cos(steps * np.arccos(np.clip(c, -1.0, 1.0)))


def initial_field(run):
    N, dx, A, sigma = run["N"], run["dx"], run["amplitude"], run["sigma"]
    x = (np.arange(N) + 0.5) * dx - 0.5 * N * dx
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij")          # arrays [iz, iy, ix]
    g = A * np.exp(-(X ** 2 + Y ** 2 + Z ** 2) / (2 * sigma ** 2))
    return np.stack([p * g for p in run["polarization"]])  # [3, iz, iy, ix]


def wave_vectors(run):
    N, dx = run["N"], run["dx"]
    k1 = 2 * math.pi * np.fft.fftfreq(N, d=dx)
    KZ, KY, KX = np.meshgrid(k1, k1, k1, indexing="ij")
    return np.stack([KX, KY, KZ])                          # [3, iz, iy, ix]


def exact_solution(run, u0):
    """u_ref: each Fourier mode split into L and T parts, evolved with the exact frequencies."""
    N = run["N"]
    U = np.fft.fftn(u0, axes=(1, 2, 3))
    K = wave_vectors(run)
    i1 = np.fft.fftfreq(N, d=1.0 / N).astype(int)          # integer wave numbers
    IZ, IY, IX = np.meshgrid(i1, i1, i1, indexing="ij")
    n2 = IX ** 2 + IY ** 2 + IZ ** 2
    uniq, inv = np.unique(n2, return_inverse=True)
    kmag = 2 * math.pi / (N * run["dx"]) * np.sqrt(uniq)
    wl, wt = exact_omega2(kmag, run)
    fl = verlet_factor(wl, run["dt"], run["steps"])[inv].reshape(n2.shape)
    ft = verlet_factor(wt, run["dt"], run["steps"])[inv].reshape(n2.shape)
    k2 = np.where(n2 == 0, 1.0, (K ** 2).sum(0))
    UL = K * ((K * U).sum(0) / k2)                          # longitudinal part (zero at k = 0)
    UT = U - UL
    return np.fft.ifftn(fl * UL + ft * UT, axes=(1, 2, 3)).real


def read_rule(run):
    """Offsets [m], their weights W_s [m^3] and influence values of the run's scheme."""
    m, dx, delta = run["m"], run["dx"], run["delta"]
    offs = [(a, b, c) for c in range(-m, m + 1) for b in range(-m, m + 1) for a in range(-m, m + 1)
            if 0 < a * a + b * b + c * c <= m * m + m]
    offs = np.array(offs, dtype=float)
    r = np.sqrt((offs ** 2).sum(1))
    if run["scheme"] == "standard":
        beta = np.where(r <= m - 0.5, 1.0, np.where(r < m + 0.5, m + 0.5 - r, 0.0))
        w = beta
    else:
        path = run["rule"]
        if not os.path.isabs(path) and not os.path.exists(path):
            path = os.path.join(HERE, "..", "cpp", path)
        table = {}
        with open(path) as f:
            for row in csv.DictReader(f):
                table[(int(row["a"]), int(row["b"]), int(row["c"]))] = float(row["w_Q4" if run["degree"] == 4 else "w_Q2"])
        w = np.array([table.get(tuple(int(v) for v in o), 0.0) for o in offs])
    keep = w != 0
    xi = offs[keep] * dx
    return xi, w[keep] * dx ** 3, influence(run["omega"], r[keep] * dx, delta)


def discrete_solution(run, u0):
    """u0 evolved with the symbol of the discrete operator of the run (periodic grid)."""
    xi, W, om = read_rule(run)
    rl = np.sqrt((xi ** 2).sum(1))
    K = wave_vectors(run).reshape(3, -1).T                  # [nk, 3]
    U = np.fft.fftn(u0, axes=(1, 2, 3)).reshape(3, -1).T    # [nk, 3]
    out = np.empty_like(U)
    rho = run["rho"]
    if run["model"] == "BB":
        coef = run["c"] * W * om / rl ** 3
        T = np.einsum("s,si,sj->sij", coef, xi, xi).reshape(len(W), 9)
    else:
        qh = np.sum(W * om * rl ** 2)
        coef = 30 * run["mu"] / qh * W * om / rl ** 2
        T = np.einsum("s,si,sj->sij", coef, xi, xi).reshape(len(W), 9)
        gcoef = W * om
    for sl in np.array_split(np.arange(len(K)), max(1, len(K) * len(W) // 4_000_000)):
        arg = K[sl] @ xi.T                                  # [nb, ns]
        D = ((1.0 - np.cos(arg)) @ T).reshape(-1, 3, 3)
        if run["model"] == "LPS":
            g = (np.sin(arg) * gcoef) @ xi                  # [nb, 3]
            D += 3 * (3 * run["kappa"] - 5 * run["mu"]) / qh ** 2 * np.einsum("bi,bj->bij", g, g)
        lam, V = np.linalg.eigh(D / rho)
        f = verlet_factor(np.maximum(lam, 0.0), run["dt"], run["steps"])
        Ub = U[sl]
        out[sl] = np.einsum("bij,bj,bkj,bk->bi", V, f, V, Ub)
    N = run["N"]
    return np.fft.ifftn(out.T.reshape(3, N, N, N), axes=(1, 2, 3)).real


def load(prefix):
    with open(prefix + ".json") as f:
        run = json.load(f)
    N = run["N"]
    uh = np.fromfile(prefix + ".bin", dtype=np.float64).reshape(3, N, N, N)
    return run, uh


def norm(v):
    return float(np.sqrt((v ** 2).sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("prefix", nargs="+")
    ap.add_argument("--check", action="store_true", help="also compare with the discrete Fourier solution")
    ap.add_argument("--table", help="append the results to this CSV")
    args = ap.parse_args()
    rows = []
    for prefix in args.prefix:
        run, uh = load(prefix)
        u0 = initial_field(run)
        uref = exact_solution(run, u0)
        err = norm(uh - uref) / norm(uref)
        row = dict(model=run["model"], omega=run["omega"], nu=run["nu"], scheme=run["scheme"], m=run["m"],
                   N=run["N"], bonds_per_node=run["bonds_per_node"], bond_evaluations=run["bond_evaluations"],
                   threads=run["threads"], run_s=run["run_s"], error=err)
        msg = (f"{run['model']:3s} {run['omega']:5s} nu={run['nu']:.4g} {run['scheme']:8s} m={run['m']} "
               f"bonds={run['bonds_per_node']:4d} evals={run['bond_evaluations']:.3e} error={err:.3e}")
        if args.check:
            ud = discrete_solution(run, u0)
            row["code_vs_discrete"] = norm(uh - ud) / norm(ud)
            row["discrete_error"] = norm(ud - uref) / norm(uref)
            msg += f"  code vs discrete={row['code_vs_discrete']:.2e}  discrete error={row['discrete_error']:.3e}"
        print(msg, flush=True)
        rows.append(row)
    if args.table:
        new = not os.path.exists(args.table)
        keys = list(rows[0].keys())
        with open(args.table, "a", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            if new:
                wr.writeheader()
            wr.writerows(rows)


if __name__ == "__main__":
    main()
