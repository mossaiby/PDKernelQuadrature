"""Standard scheme of BB-PD with the micromodulus calibrated on the discrete family.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

dispersion.py uses for every rule the micromodulus of the continuum, c = 3 E / (pi J3) with
J3 = int_0^delta omega(r) r^3 dr. A common alternative calibrates c on the discrete family, so that
the standard scheme reproduces the strain energy density of CCM under isotropic expansion:

  c_cal sum_i beta_i omega(r_i) r_i dx^3 = c int_ball omega(r) r dV = 4 pi c J3,

that is, c_cal / E = 12 / sum_i beta_i omega(r_i) r_i dx^3. This script evaluates the dispersion
error of the standard scheme of BB-PD with c_cal along [100] and writes, for each influence function
and m, the mean |e| / c0 [1/m] of the standard scheme with c and with c_cal over 0 < k <= pi / delta
(range 'fit') and 0 < k <= pi / dx (range 'zone'), and the ratio c_cal / c, to calibrated.csv in
../paper/Figures/data/dispersion/.

Usage (needs numpy):  python calibrated.py
"""
import math
import os

import numpy as np

import dispersion as dp


def main():
    rows = []
    print("range omega m  c_cal/c  wave  std  std_cal")
    for rng, oname in ((r, o) for r in dp.RANGES for o in dp.INFLUENCE):
        omega = dp.INFLUENCE[oname]
        rr, ww = np.polynomial.legendre.leggauss(400)
        rr = 0.5 * dp.DELTA * (rr + 1.0)
        j3 = float(np.sum(0.5 * dp.DELTA * ww * omega(rr) * rr ** 3))
        exact_integrals = dp.RadialExactIntegrals(omega)
        for m in dp.M_VALUES:
            k = dp.range_wavenumbers(rng, m)
            exL, exT = dp.frequencies(exact_integrals.at(k), "BB", j3)
            dx = dp.DELTA / m
            Xs, beta = dp.standard_rule(m)
            Xs = Xs * dx
            r = np.sqrt((Xs ** 2).sum(1))
            w = beta * dx ** 3
            I = dp.Integrals(Xs, w, omega(r)).at(k)
            c = 3.0 / (math.pi * j3)
            c_cal = 12.0 / np.sum(w * omega(r) * r)
            std = (np.sqrt(c * I["bbL"]), np.sqrt(c * I["bbT"]))
            cal = (np.sqrt(c_cal * I["bbL"]), np.sqrt(c_cal * I["bbT"]))
            for wave, ex, s, sc in (("L", exL, std[0], cal[0]), ("T", exT, std[1], cal[1])):
                a, b = np.abs(ex - s)[1:].mean(), np.abs(ex - sc)[1:].mean()
                rows.append((rng, oname, m, c_cal / c, wave, a, b))
                print(f"{rng:5} {oname:5} {m} {c_cal / c:8.4f}  {wave}  {a:7.3g} {b:7.3g}")
    with open(os.path.join(dp.OUT, "calibrated.csv"), "w", newline="\n") as f:
        f.write("range,omega,m,c_cal_over_c,wave,std,std_cal\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.6g},{r[4]},{r[5]:.6g},{r[6]:.6g}\n")


if __name__ == "__main__":
    main()
