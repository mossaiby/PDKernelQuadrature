"""Q4 with the Cartesian basis instead of the kernel-adapted one, with the same optimization.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

The rules of the paper are exact for omega(r) x^a y^b z^c / r^p, with p = 3 (BB-PD) or 2 (LPS). This
script builds, on the same full family, the rule C4 that is exact for omega(r) x^a y^b z^c with
a + b + c <= 4 (the Cartesian basis, p = 0) and fixes its free weights by the same dispersion
optimization (family.Family.dispersion_optimal, w >= W_MIN). For each model, influence function and
m (LPS with nu = 1/3) it compares C4 with the Q4 of quadrature-rules.json:

  mean |e_J| / c0 [1/m] over 0 < k <= pi / delta, J = L, T along [100] (as in dispersion.py)
  the worst ratio, over the seven waves of family.waves(), of mean |e_J| to that of the standard scheme
  the relative error of the frequency at k = 10 1/m (the long-wave limit)
  whether the error is below that of the standard scheme at every wavenumber
  the soft-mode ratio of soft_modes.py

and writes cartesian.csv. Also prints a table.

Usage:  python cartesian.py [workers] > cartesian.txt     (needs numpy and scipy)
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import derive_rules as dr
import family

HERE = os.path.dirname(os.path.abspath(__file__))
JOBS = [(model, omega, m) for model in ("BB", "LPS") for omega in ("const", "gauss") for m in (3, 4, 5, 6)]


def committed_q4(F):
    """Class weights of the full Q4 of quadrature-rules.json for the family F."""
    with open(os.path.join(HERE, "quadrature-rules.json")) as f:
        data = json.load(f)
    for rule in data["rules"]:
        if (rule["model"], rule["omega"], rule["set"], rule["m"]) == (F.model, F.omega, "full", F.m):
            by_class = {dr.class_of(tuple(int(c) for c in q)): w
                        for q, w in zip(rule["nodes"], rule["weights"]["Q4"])}
            return np.array([by_class[c] for c in F.classes])
    raise KeyError((F.model, F.omega, F.m))


def measures(F, w):
    e = F.errors(w, F.check)
    eL, eT = e[0], e[1]                      # [100] L and T
    sL, sT = F.check["e_std"][0], F.check["e_std"][1]
    ratios = [np.abs(ej).mean() / np.abs(sj).mean() for ej, sj in zip(e, F.check["e_std"])]
    worst = int(np.argmax(ratios))
    lw = F.sample(np.array([10.0]))
    long_wave = max(abs(e[0]) / ex[0] for e, ex in zip(F.errors(w, lw), lw["exact"]))
    return dict(err_L=float(np.abs(eL).mean()), err_T=float(np.abs(eT).mean()),
                std_L=float(np.abs(sL).mean()), std_T=float(np.abs(sT).mean()),
                worst=float(ratios[worst]), worst_wave=F.waves[worst][0],
                long_wave=float(long_wave), below_std=bool(F.below_standard(w)),
                soft=F.grid_stiffness_ratio(w))


def run(job):
    model, omega, m = job
    out = []
    Fk = family.Family(model, omega, 4, m)
    out.append(("Q4", measures(Fk, committed_q4(Fk))))
    Fc = family.Family(model, omega, 4, m, basis_p=0)
    w = Fc.dispersion_optimal(np.ones(len(Fc.classes), dtype=bool))
    out.append(("C4", measures(Fc, w) if w is not None else None))
    return job, out


def main(workers):
    rows = []
    with ProcessPoolExecutor(workers) as ex:
        for (model, omega, m), out in ex.map(run, JOBS):
            for rule, r in out:
                rows.append((model, omega, m, rule, r))
    print(f"{'model':5} {'omega':5} m rule {'std L':>7} {'err L':>9} {'std T':>7} {'err T':>9} "
          f"{'worst/std':>9} {'wave':6} {'long wave':>9} below  soft")
    with open(os.path.join(HERE, "cartesian.csv"), "w", newline="\n") as f:
        f.write("model,influence,m,rule,mean_err_L,mean_err_T,std_mean_err_L,std_mean_err_T,"
                "worst_ratio_to_std,worst_wave,rel_err_k10,below_std_everywhere,grid_stiffness_ratio\n")
        for model, omega, m, rule, r in rows:
            if r is None:
                print(f"{model:5} {omega:5} {m} {rule:4} infeasible")
                f.write(f"{model},{omega},{m},{rule},,,,,,,,,\n")
                continue
            print(f"{model:5} {omega:5} {m} {rule:4} {r['std_L']:7.3g} {r['err_L']:9.3g} {r['std_T']:7.3g} "
                  f"{r['err_T']:9.3g} {r['worst']:9.3g} {r['worst_wave']:6} {r['long_wave']:9.2g} {str(r['below_std']):5} {r['soft']:.3f}")
            f.write(f"{model},{omega},{m},{rule},{r['err_L']:.6g},{r['err_T']:.6g},{r['std_L']:.6g},"
                    f"{r['std_T']:.6g},{r['worst']:.6g},{r['worst_wave']},{r['long_wave']:.3g},{r['below_std']},{r['soft']:.4f}\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
