"""Summarize the box timings of the wave runs (results/timing-box): median of 3 repeats.

Writes results/timing-box/run-times.csv (machine readable) and prints a table.
"""
import csv, glob, json, os, statistics, sys

here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, "results", "timing-box")
runs = {}
for f in glob.glob(os.path.join(src, "*-r[0-9].json")):
    key = os.path.basename(f).rsplit("-r", 1)[0]
    with open(f) as fh:
        runs.setdefault(key, []).append(json.load(fh))

rows = []
for key, js in sorted(runs.items()):
    t = [j["run_s"] for j in js]
    j = js[0]
    ev = j["bond_evaluations"]
    med = statistics.median(t)
    rows.append(dict(case=key, model=j["model"], nu=round(j["nu"], 4), omega=j["omega"], scheme=j["scheme"],
                     m=j["m"], nodes=j["N"] ** 3, bond_evaluations=ev, threads=j["threads"], repeats=len(t),
                     run_s_median=round(med, 3), run_s_min=min(t), run_s_max=max(t),
                     ns_per_bond=round(med / ev * 1e9, 4)))
with open(os.path.join(src, "run-times.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)

by = {r["case"]: r for r in rows}
spread = max((r["run_s_max"] - r["run_s_min"]) / r["run_s_median"] for r in rows)
print(f"max spread of repeats: {spread:.1%}")
for tag in ["BB", "LPS", "LPS-nu14"]:
    for om in ["gauss", "const"]:
        line = f"{tag:9s} {om:5s}"
        for m in [3, 4, 5, 6]:
            s, f_, r = (by[f"{tag}-{om}-{x}-M{m}"] for x in ("standard", "full", "reduced"))
            line += f" | m{m}: {s['run_s_median']:6.2f} {f_['run_s_median']:6.2f} {r['run_s_median']:6.2f}"
            line += f" ({1 - r['run_s_median'] / s['run_s_median']:+.0%})"
        print(line)
with open(os.path.join(src, "run-times.md"), "w") as fh:
    fh.write("# Run times of the wave runs on the CPU (30 threads), median of 3 runs [s]\n\n")
    fh.write("Machine: 2 x Xeon E5-2678 v3, 30 cores, g++ 11.4 -O3 -march=native; pulse width delta, 80 steps.\n")
    fh.write("Run time does not depend on the pulse width. Savings of Q4-R relative to the standard scheme.\n\n")
    fh.write("| model | omega | m | standard | Q4 | Q4-R | saving |\n|---|---|---|---|---|---|---|\n")
    for tag in ["BB", "LPS", "LPS-nu14"]:
        for om in ["gauss", "const"]:
            for m in [3, 4, 5, 6]:
                s, f_, r = (by[f"{tag}-{om}-{x}-M{m}"]["run_s_median"] for x in ("standard", "full", "reduced"))
                name = {"BB": "BB", "LPS": "LPS nu=1/3", "LPS-nu14": "LPS nu=1/4"}[tag]
                fh.write(f"| {name} | {om} | {m} | {s:.2f} | {f_:.2f} | {r:.2f} | {1 - r / s:.0%} |\n")
nsb = [r["ns_per_bond"] for r in rows]
for model in ["BB", "LPS"]:
    v = [r["ns_per_bond"] for r in rows if r["model"] == model]
    print(model, "ns per bond evaluation:", min(v), "-", max(v), "median", statistics.median(v))
for sch in ["standard", "full", "reduced"]:
    v = [r["ns_per_bond"] for r in rows if r["scheme"] == sch and r["m"] >= 5]
    print(sch, "m>=5 ns/bond:", min(v), max(v))
