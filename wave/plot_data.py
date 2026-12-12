"""Plot data of the wave example from the errors.csv files of run_wave.sh.

M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
three-dimensional peridynamics (supplementary code).

Writes ../paper/Figures/data/wave/<model>-<omega>-<scheme>-sigma<S>.csv with the columns
m, bond_evaluations, error (one row per m), for every model (BB, LPS with nu = 1/3, LPS-nu14
with nu = 1/4), influence function and scheme, and copies the errors.csv files there.

Usage:  python plot_data.py [RESULTS]      (default: results)
"""
import csv
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "paper", "Figures", "data", "wave")


def main():
    res = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results")
    os.makedirs(OUT, exist_ok=True)
    for d in sorted(os.listdir(res)):
        if not d.startswith("sigma-"):
            continue
        sigma = d[len("sigma-"):]
        src = os.path.join(res, d, "errors.csv")
        shutil.copy(src, os.path.join(OUT, f"errors-sigma{sigma}.csv"))
        groups = {}
        with open(src) as f:
            for r in csv.DictReader(f):
                model = r["model"]
                if model == "LPS" and abs(float(r["nu"]) - 0.25) < 1e-9:
                    model = "LPS-nu14"
                key = (model, r["omega"], r["scheme"])
                groups.setdefault(key, []).append((int(r["m"]), float(r["bond_evaluations"]), float(r["error"])))
        for (model, omega, scheme), rows in groups.items():
            with open(os.path.join(OUT, f"{model}-{omega}-{scheme}-sigma{sigma}.csv"), "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["m", "bond_evaluations", "error"])
                for row in sorted(rows):
                    w.writerow([row[0], f"{row[1]:.6g}", f"{row[2]:.6g}"])


if __name__ == "__main__":
    main()
