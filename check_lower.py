"""Independent re-check of the LOWER bound (Lemma 4) for the sum-of-radii problem, n = 3, 4 or 5.
Reads only certificates/exact_n{n}.json (exact centres and radii as sympy expressions) and checks, exactly:
  1. every radius is positive;
  2. every disk lies inside the unit square: r_i <= x_i, 1 - x_i, y_i, 1 - y_i;
  3. no two disks overlap: (r_i + r_j)^2 <= (x_i - x_j)^2 + (y_i - y_j)^2;
  4. the sum of radii equals Cantrell's closed form exactly;
  5. the 40-digit values used by verify.py are within 1e-38 of the exact values.
Equalities are decided exactly (minimal polynomial of the difference is x); strict inequalities by sympy's
error-controlled evaluation at 80 digits of a number already known to be non-zero.
Usage: python check_lower.py 3"""
import itertools, json, sys
import sympy as sp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
E = json.load(open(f"certificates/exact_n{n}.json"))
X = sp.Symbol("X")
CANTRELL = {3: 4 - 3 / sp.sqrt(2) - sp.sqrt(4 - 2 * sp.sqrt(2)), 4: 6 - 2 * sp.sqrt(2) - 2 * sp.sqrt(4 - 2 * sp.sqrt(2)),
            5: (3 + sp.sqrt(2)) / 4}
V = {k: sp.sympify(v) for k, v in E["centres_radii_exact"].items()}
x = [V[f"x{i}"] for i in range(n)]; y = [V[f"y{i}"] for i in range(n)]; r = [V[f"r{i}"] for i in range(n)]


def is_zero(e):
    e = sp.expand(e)
    return e == 0 or sp.minimal_polynomial(e, X) == X


def nonneg(e, what):
    if is_zero(e):
        return "tight"
    v = sp.N(e, 80)
    assert v > 0, f"FAIL {what}: {v}"
    return "strict"


tight = 0; checks = 0
for i in range(n):
    assert sp.N(r[i], 80) > 0 and not is_zero(r[i]), f"radius {i} not positive"
    for name, e in (("x", x[i] - r[i]), ("1-x", 1 - x[i] - r[i]), ("y", y[i] - r[i]), ("1-y", 1 - y[i] - r[i])):
        tight += nonneg(e, f"disk {i} wall {name}") == "tight"; checks += 1
for i, j in itertools.combinations(range(n), 2):
    e = (x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2 - (r[i] + r[j]) ** 2
    tight += nonneg(e, f"disks {i},{j} overlap") == "tight"; checks += 1
S = sum(r)
assert is_zero(S - CANTRELL[n]), "sum differs from Cantrell's closed form"
for k, v in E["centres_radii_40"].items():
    assert abs(sp.N(V[k], 80) - sp.Float(v, 60)) < sp.Float("1e-38"), f"40-digit value {k} off"
print(f"LOWER BOUND n={n}: {checks} constraints exact ({tight} tight), sum = {sp.nsimplify(CANTRELL[n])} "
      f"= {sp.N(S, 30)} : PASS")
