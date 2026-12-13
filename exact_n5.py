"""Write certificates/exact_n5.json: Cantrell's n = 5 packing (April 2011, Friedman's "Circles in Squares", sum of radii)
in exact form. Four disks of radius 1/4 in the corners, one disk of radius (sqrt(2) - 1)/4 in the middle.
Disks are numbered by x, then y (the order the prover and verifier use). Every constraint is re-checked exactly by
check_lower.py 5; this script only lists the values and which constraints hold with equality.
Usage: python exact_n5.py"""
import itertools, json
import sympy as sp

n = 5
q, h, t = sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4)
rc = (sp.sqrt(2) - 1) / 4
x = [q, q, h, t, t]
y = [q, t, h, q, t]
r = [q, q, rc, q, q]
X = sp.Symbol("X")


def zero(e):
    e = sp.expand(e)
    return e == 0 or sp.minimal_polynomial(e, X) == X


walls = [[i, k] for i in range(n) for k, w in enumerate((x[i], 1 - x[i], y[i], 1 - y[i])) if zero(w - r[i])]
pairs = [[i, j] for i, j in itertools.combinations(range(n), 2)
         if zero((x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2 - (r[i] + r[j]) ** 2)]
S = sp.nsimplify(sum(r))
out = {"n": n, "sum_exact": str(S), "sum_40": sp.N(S, 41).__str__()[:42], "equals_cantrell": bool(zero(S - (3 + sp.sqrt(2)) / 4)),
       "active_walls": walls, "active_pairs": pairs,
       "centres_radii_exact": {**{f"x{i}": str(v) for i, v in enumerate(x)}, **{f"y{i}": str(v) for i, v in enumerate(y)},
                               **{f"r{i}": str(v) for i, v in enumerate(r)}},
       "centres_radii_40": {**{f"x{i}": sp.N(v, 41).__str__()[:42] for i, v in enumerate(x)},
                            **{f"y{i}": sp.N(v, 41).__str__()[:42] for i, v in enumerate(y)},
                            **{f"r{i}": sp.N(v, 41).__str__()[:42] for i, v in enumerate(r)}}}
json.dump(out, open("certificates/exact_n5.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("sum_exact", "sum_40", "equals_cantrell")}), len(walls), "walls", len(pairs), "pairs")
