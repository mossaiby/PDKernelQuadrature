"""Sensitivity of the rules to the lower weight bound w_min and the selection threshold tau.

For every model, influence function and m (LPS with nu = 1/3), this script
  - computes the full Q4 rule for each w_min in W_MINS, and
  - selects the reduced rules Q4-R (for each w_min and tau) and Q2-R (for each tau; the
    minimum-norm Q2 weights do not depend on w_min), exactly as select_reduced.py does: the
    beam search is run once, and the candidates are tried in order of increasing size.

The paper uses w_min = 0.1 and tau = 0.5. Reported for each rule: number of active nodes, mean
dispersion error relative to the standard scheme (mean |e| / mean |e_std| over the wavenumbers of
dispersion.py) for the L and T waves along [100] and the worst of the seven waves of family.waves(),
whether the error is below that of the standard scheme at
every wavenumber, and the grid-scale stiffness ratio of soft_modes.py.

Usage: python sensitivity.py [workers]       writes sensitivity.csv and prints a table.
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np                     # noqa: E402

import family                          # noqa: E402
import select_reduced as sr            # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
W_MINS = (0.0, 0.05, 0.1, 0.2)
TAUS = (0.4, 0.5, 0.6)


def measures(F, w):
    e = F.errors(w, F.check)
    rel = [np.abs(ej).mean() / np.abs(sj).mean() for ej, sj in zip(e, F.check["e_std"])]
    return (int(np.count_nonzero(w[F.node_class])), rel[0], rel[1], max(rel), bool(F.below_standard(w)),
            F.grid_stiffness_ratio(w))


def run(job):
    model, omega, m = job
    out = []
    F4 = family.Family(model, omega, 4, m)
    F2 = family.Family(model, omega, 2, m)
    full = np.ones(len(F4.classes), bool)
    cache = {}

    def weights4(mask, wmin):
        key = (mask.tobytes(), wmin)
        if key not in cache:
            family.W_MIN = wmin
            cache[key] = F4.dispersion_optimal(mask)
        return cache[key]

    for wmin in W_MINS:
        w = weights4(full, wmin)
        out.append((model, omega, m, "Q4", wmin, "", *(measures(F4, w) if w is not None else (0, np.nan, np.nan, np.nan, False, np.nan))))
    cands4 = sr.search(F4)
    cands2 = sr.search(F2)
    for tau in TAUS:
        sr.TAU = tau
        for wmin in W_MINS:
            chosen = None
            for nn in sorted(cands4):
                for mask in cands4[nn]:
                    w = weights4(mask, wmin)
                    if w is not None and sr.passes(F4, w)[0]:
                        chosen = w
                        break
                if chosen is not None:
                    break
            if chosen is None:
                chosen = weights4(full, wmin)
            out.append((model, omega, m, "Q4-R", wmin, tau, *measures(F4, chosen)))
        chosen = None
        for nn in sorted(cands2):
            for mask in cands2[nn]:
                w = F2.minimum_norm(mask)
                if w is not None and sr.passes(F2, w)[0]:
                    chosen = w
                    break
            if chosen is not None:
                break
        if chosen is None:
            chosen = F2.minimum_norm(full)
        out.append((model, omega, m, "Q2-R", "", tau, *measures(F2, chosen)))
    family.W_MIN = 0.1
    sr.TAU = 0.5
    return out


def main():
    from concurrent.futures import ProcessPoolExecutor
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    jobs = [(model, omega, m) for m in (6, 5, 4, 3) for model in ("BB", "LPS") for omega in ("const", "gauss")]
    rows = []
    print("model omega m rule  w_min tau  nodes  L/std   T/std   worst  below  soft", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for res in pool.map(run, jobs):
            for r in res:
                print(f"{r[0]:5s} {r[1]:5s} {r[2]} {r[3]:5s} {str(r[4]):5s} {str(r[5]):4s} {r[6]:5d}  "
                      f"{r[7]:6.4f}  {r[8]:6.4f}  {r[9]:6.4f}  {str(r[10]):5s}  {r[11]:.3f}", flush=True)
            rows.extend(res)
    rows.sort(key=lambda r: (r[0], r[1], r[2], r[3], str(r[4]), str(r[5])))
    with open(os.path.join(HERE, "sensitivity.csv"), "w", newline="\n") as f:
        f.write("model,influence,m,rule,w_min,tau,active_nodes,mean_err_L_rel_std,mean_err_T_rel_std,"
                "worst_mean_err_rel_std,below_std_everywhere,grid_stiffness_ratio\n")
        for r in rows:
            f.write(",".join(str(v) for v in r[:7]) + f",{r[7]:.6g},{r[8]:.6g},{r[9]:.6g},{r[10]},{r[11]:.4f}\n")


if __name__ == "__main__":
    main()
