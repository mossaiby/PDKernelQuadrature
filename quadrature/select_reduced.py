"""Select the node subsets of the reduced rules Q2-R and Q4-R.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

A reduced rule keeps the exactness conditions of derive_rules.py but puts nonzero weights on a
subset of the family only. The subset is a union of symmetry classes of the cube group, so the
rule keeps the symmetry of the grid, and its weights are computed on that subset as for the
full rule (family.py: minimum norm for Q2, dispersion-optimal weights for Q4). There is one subset for each model,
influence function, degree and horizon ratio m.

Search (backward elimination with a beam): start from the full family; at each step remove one
class from each of the BEAM best subsets of the previous step, in every possible way, keep the
subsets that keep nodes in the outermost shell m - 1/2 < r < m + 1/2 (so that the rule still spans the
horizon), whose nodes generate the whole grid (otherwise the rule has zero-energy modes, see
family.lattice_index), and whose minimum-norm weights are positive, and rank them by the score s below of those
weights. For every number of active nodes, the KEEP best subsets found are recorded as candidates.

Score: for the seven waves J along [100], [110] and [111] (family.waves(): L and T along each, two T
along [110]) of the model's dispersion relations (paper, Section 4; the same
formulas as ../dispersion/dispersion.py; the search samples family.NK_FIT wavenumbers in
0 < k <= pi / delta, the final check those of dispersion.py),

    s = max over J of  max( mean_k |e_R| / mean_k |e_std| ,  max_k |e_R| / max_k |e_std| ),

where e_R and e_std are the dispersion errors of the reduced rule and of the standard scheme.
The candidates are then tried in order of increasing number of nodes, with the weights the rule
actually uses, and the first one that passes is selected. A subset passes if s <= TAU and, for Q4,
if its dispersion errors are below those of the standard scheme at every wavenumber of
../dispersion/dispersion.py, for all seven waves, and if the rule has no soft modes at the scale of the
grid: the smallest eigenvalue of its stiffness symbol, over the whole Brillouin zone, must be at
least SOFT_MIN times that of the standard scheme (soft_modes.py). If no candidate passes, the full
family is kept.

Usage (needs numpy and scipy):  python select_reduced.py [--nu NU]
(PDKQ_WORKERS sets the number of worker processes, default min(8, number of CPUs))
writes reduced-sets.json next to this script. Then run derive_rules.py, which reads that file.
nu is the Poisson's ratio of the LPS material (default 1/3; a fraction such as 1/4 or a decimal),
which enters the LPS dispersion relation and so the selection of the LPS subsets. For another
value, only the LPS subsets are selected (BB-PD does not depend on nu), and the file goes to
nu-<NU>/reduced-sets.json; run derive_rules.py --nu NU next.
"""
import json
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")    # one thread per worker process
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np                                     # noqa: E402

import derive_rules as dr          # noqa: E402
from family import Family, dp      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TAU = 0.5
SOFT_MIN = 0.25    # smallest allowed grid stiffness relative to the standard scheme (soft_modes.py)
BEAM = 30
KEEP = 3


def search(F):
    """Candidate subsets (masks) per number of active nodes, best first, from the beam search."""
    full = np.ones(len(F.classes), bool)
    cand = {int(F.count.sum()): [(F.score(F.minimum_norm(full)) if F.minimum_norm(full) is not None
                                  else np.inf, full)]}
    level = [cand[int(F.count.sum())][0]]
    seen = set()
    while level:
        found = {}
        for _, mask in level:
            for j in np.flatnonzero(mask):
                sub = mask.copy()
                sub[j] = False
                key = sub.tobytes()
                if key in seen or not sub.any():
                    continue
                seen.add(key)
                # removing more classes cannot restore either property
                if not F.reaches_boundary(sub) or not F.connected(sub):
                    continue
                w = F.minimum_norm(sub)
                if w is not None:
                    found[key] = (F.score(w), sub)
        level = sorted(found.values(), key=lambda t: t[0])[:BEAM]
        for s, sub in found.values():
            nn = int(F.count[sub].sum())
            cand.setdefault(nn, []).append((s, sub))
    return {nn: [mk for _, mk in sorted(c, key=lambda t: t[0])[:KEEP]] for nn, c in cand.items()}


def passes(F, w):
    if w is None:
        return False, np.inf
    s = F.score(w, F.check)
    ok = s <= TAU and (F.n != 4 or F.below_standard(w))
    return ok and F.grid_stiffness_ratio(w) >= SOFT_MIN, s


def select(job):
    model, omega, n, m, nu = job
    F = Family(model, omega, n, m, nu)
    cands = search(F)
    N = int(F.count.sum())
    for nn in sorted(cands):
        for mask in cands[nn]:
            ok, s = passes(F, F.weights(mask))
            if ok:
                return job, N, nn, mask, F.classes, s, ""
    full = np.ones(len(F.classes), bool)
    return job, N, N, full, F.classes, F.score(F.weights(full), F.check), "  no subset passes; full family kept"


def main(nu=dp.NU_LPS):
    from concurrent.futures import ProcessPoolExecutor
    sub = dp.nu_folder(nu)
    models = dr.MODELS if not sub else ("LPS",)
    jobs = [(model, omega, n, m, nu) for model in models for omega in dr.INFLUENCE
            for n in dr.DEGREES for m in dr.M_VALUES]
    sets = {}
    print("weight set         family  active  classes  score", flush=True)
    workers = int(os.environ.get("PDKQ_WORKERS", min(8, os.cpu_count() or 1)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for (model, omega, n, m, _), N, nn, mask, classes, s, note in pool.map(select, jobs):
            name = f"{model}-{omega}-Q{n}-M{m}"
            sets[name] = dict(model=model, omega=omega, degree=n, m=m, nodes=nn, score=round(float(s), 4),
                              classes=[list(c) for c, b in zip(classes, mask) if b])
            print(f"{name:18s} {N:6d}  {nn:6d}  {int(mask.sum()):7d}  {s:6.3f}{note}", flush=True)
    out = {"description": "Symmetry classes <a, b, c> (a >= b >= c >= 0) of the reduced node sets, one set per "
                          "model, influence function, degree and m. Generated by select_reduced.py.",
           "nu": nu, "tau": TAU, "soft_min": SOFT_MIN, "beam": BEAM, "keep": KEEP, "sets": sets}
    os.makedirs(os.path.join(HERE, sub), exist_ok=True)
    path = os.path.join(HERE, sub, "reduced-sets.json")
    with open(path, "w", newline="\n") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {os.path.relpath(path, HERE)}.")


if __name__ == "__main__":
    main(dp.nu_argument("Select the node subsets of the reduced rules."))
