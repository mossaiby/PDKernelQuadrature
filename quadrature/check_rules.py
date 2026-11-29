"""Check the quadrature rules in quadrature-rules.json (Python 3 standard library only).

For every rule it checks that
  - the full node sets contain exactly the grid nodes with 0 < r <= m (in units of dx),
  - the reduced node sets lie inside them,
  - every node set is invariant under the 48 symmetries of the cube, and nodes related by a
    symmetry carry the same weight,
  - all weights are positive,
  - the exactness conditions hold: sum_i w_i phi(x_i) = integral of phi over the ball of radius m,
    for phi = x^a y^b z^c / r^2 with a + b + c <= 0 (Q0) or <= 2 (Q2).

Run from this folder:  python check_rules.py
"""
import itertools, json, math, os

here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, "quadrature-rules.json")))

OPS = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]

def sphere_moment(a, b, c):
    """Integral of n1^a n2^b n3^c over the unit sphere."""
    if a % 2 or b % 2 or c % 2:
        return 0.0
    g = math.gamma
    return 2 * g((a + 1) / 2) * g((b + 1) / 2) * g((c + 1) / 2) / g((a + b + c + 3) / 2)

def exact(a, b, c, delta):
    """Integral of x^a y^b z^c / r^2 over the ball of radius delta."""
    k = a + b + c
    return delta ** (k + 1) / (k + 1) * sphere_moment(a, b, c)

failures = 0
for rule in data["rules"]:
    m = rule["m"]
    nodes = [tuple(p) for p in rule["nodes"]]
    S = set(nodes)
    ball = {p for p in itertools.product(range(-m, m + 1), repeat=3) if 0 < sum(c * c for c in p) <= m * m}
    problems = []
    if len(S) != len(nodes):
        problems.append("duplicate nodes")
    if rule["set"] == "full" and S != ball:
        problems.append("full node set is not the ball")
    if not S <= ball:
        problems.append("nodes outside the ball")
    for name, w in rule["weights"].items():
        n = {"Q0": 0, "Q2": 2}[name]
        W = dict(zip(nodes, w))
        if min(w) <= 0:
            problems.append(f"{name}: non-positive weight")
        for (perm, sign) in OPS:
            for p in nodes:
                q = tuple(sign[k] * p[perm[k]] for k in range(3))
                if q not in W or W[q] != W[p]:
                    problems.append(f"{name}: not symmetric at {p}")
                    break
            else:
                continue
            break
        worst = 0.0
        for a, b, c in itertools.product(range(n + 1), repeat=3):
            if a + b + c > n:
                continue
            s = math.fsum(wi * x ** a * y ** b * z ** c / (x * x + y * y + z * z) for (x, y, z), wi in W.items())
            worst = max(worst, abs(s - exact(a, b, c, m)) / (exact(0, 0, 0, m) * m ** (a + b + c)))
        if worst > 1e-12:
            problems.append(f"{name}: exactness residual {worst:.1e}")
        print(f"{rule['name']:11s} {name}: {len(nodes):4d} nodes, weights in "
              f"[{min(w):.5f}, {max(w):.5f}], max relative residual {worst:.1e}")
    for p in problems:
        print("   FAIL:", p)
    failures += len(problems)

print("\nAll checks passed." if failures == 0 else f"\n{failures} check(s) failed.")
