"""Check the quadrature rules in quadrature-rules.json (Python 3 standard library only).

For every rule it checks that
  - the full node sets contain exactly the grid nodes with 0 < r <= m (in units of dx),
  - the reduced node sets lie inside them,
  - every node set is invariant under the 48 symmetries of the cube, and nodes related by a
    symmetry carry the same weight,
  - all weights are positive,
  - the exactness conditions hold: sum_i w_i omega(r_i) phi(x_i) = integral of omega phi over the
    ball of radius m, for phi = x^a y^b z^c / r^p with p = 3, 1 <= a + b + c <= n (BB) or p = 2,
    a + b + c <= n (LPS), and n = 2 (Q2) or 4 (Q4); omega = 1 or exp(-r^2 / m^2).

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


def radial(j, m, omega):
    """int_0^m omega(r) r^j dr, by Simpson's rule for the Gaussian (independent of derive_rules.py)."""
    if omega == "const":
        return m ** (j + 1) / (j + 1)
    n = 20000
    h = m / n
    f = lambda r: math.exp(-(r / m) ** 2) * r ** j
    s = f(0.0) + f(m) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, n))
    return s * h / 3


failures = 0
for rule in data["rules"]:
    m, p, omega = rule["m"], rule["power"], rule["omega"]
    nodes = [tuple(q) for q in rule["nodes"]]
    S = set(nodes)
    ball = {q for q in itertools.product(range(-m, m + 1), repeat=3) if 0 < sum(c * c for c in q) <= m * m}
    problems = []
    if len(S) != len(nodes):
        problems.append("duplicate nodes")
    if rule["set"] == "full" and S != ball:
        problems.append("full node set is not the ball")
    if not S <= ball:
        problems.append("nodes outside the ball")
    for name, w in rule["weights"].items():
        n = int(name[1:])
        W = dict(zip(nodes, w))
        if min(w) <= 0:
            problems.append(f"{name}: non-positive weight")
        for (perm, sign) in OPS:
            if any(W.get(tuple(sign[k] * q[perm[k]] for k in range(3))) != W[q] for q in nodes):
                problems.append(f"{name}: not symmetric")
                break
        worst = 0.0
        for a, b, c in itertools.product(range(n + 1), repeat=3):
            k = a + b + c
            if k > n or k <= p - 3:
                continue
            terms = []
            for (x, y, z), wi in W.items():
                r = math.sqrt(x * x + y * y + z * z)
                om = 1.0 if omega == "const" else math.exp(-(r / m) ** 2)
                terms.append(wi * om * x ** a * y ** b * z ** c / r ** p)
            ex = sphere_moment(a, b, c) * radial(k + 2 - p, m, omega)
            scale = 4 * math.pi * radial(k + 2 - p, m, omega)
            worst = max(worst, abs(math.fsum(terms) - ex) / scale)
        if worst > 1e-10:
            problems.append(f"{name}: exactness residual {worst:.1e}")
        print(f"{rule['name']:21s} {name}: {len(nodes):4d} nodes, weights in "
              f"[{min(w):.5f}, {max(w):.5f}], max relative residual {worst:.1e}")
    for q in problems:
        print("   FAIL:", q)
    failures += len(problems)

print("\nAll checks passed." if failures == 0 else f"\n{failures} check(s) failed.")
