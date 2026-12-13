"""Step 2 (RIGOR_PLAN B2): rigorous LOCAL certificate at the exact optimum c*.
Claim proved: for every centre vector c with |c - c*| <= rho_rig, the best radii sum f(c) <= L (L = exact optimum).

Argument (each step checked below, intervals = mpmath.iv outward rounding, duals = exact Fractions):
 1. Radius LP at centres c: max sum r s.t. r_i <= x_i, 1-x_i, y_i, 1-y_i ; r_i + r_j <= d_ij(c); r >= 0.
    Any y >= 0 with (A^T y)_i >= 1 for all i is dual feasible for EVERY c, so f(c) <= D_y(c) := sum_s y_s b_s(c).
 2. Dual vertices y_v supported only on ACTIVE rows at c*: A_S^T y = 1 (0/1 matrix -> y rational).
    Complementary slackness: b_S(c*) = A_S r*  =>  D_v(c*) = y^T A_S r* = 1^T r* = L exactly.
 3. g_v = grad D_v(c*). If the ball B(0,gamma) lies in conv{g_v}, then for every move u some v has g_v.u <= -gamma|u|.
    gamma certified via targets a*(+-e_k): convex weights w (exact rationals, sum 1) give points p_t in conv{g_v}
    with |p_t - a t| <= eps (interval). Support function h(u) >= a*max_k|u_k| - eps >= a/sqrt(d) - eps =: gamma_rig.
 4. Hess of d_ij (as a function of all centres) has norm <= 2/|c_i - c_j|; on the segment |c_i - c_j| >= d*_ij - sqrt2*rho.
    H_v = sum_{pairs in S} y_s * 2/(d*_ij - sqrt2 rho);  H = max_v H_v.
 5. f(c*+u) <= min_v D_v <= L + min_v g_v.u + H|u|^2/2 <= L - gamma|u| + H|u|^2/2 <= L  for |u| <= 2*gamma/H.
    We take rho_rig = gamma_rig/H (checked: rho_rig <= 2 gamma_rig / H(rho_rig)).
Usage: python cert_local.py 3"""
import itertools, json, sys
from fractions import Fraction as F
import numpy as np
import mpmath
from mpmath import iv
from scipy.optimize import linprog

iv.dps = 60; mpmath.mp.dps = 60
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
E = json.load(open(f"certificates/exact_n{n}.json"))
V = E["centres_radii_40"]
I = lambda s: iv.mpf([mpmath.mpf(s) - mpmath.mpf("1e-38"), mpmath.mpf(s) + mpmath.mpf("1e-38")])  # 40-digit -> enclosure
X = [I(V[f"x{i}"]) for i in range(n)]; Y = [I(V[f"y{i}"]) for i in range(n)]
d = 2 * n

# ---- 1-2: active rows, exact rational dual vertices
rows = [("w", i, k) for i, k in E["active_walls"]] + [("p", i, j) for i, j in E["active_pairs"]]
def coef(row):
    a = [0] * n
    if row[0] == "w":
        a[row[1]] = 1
    else:
        a[row[1]] = 1; a[row[2]] = 1
    return a
Arows = [coef(r) for r in rows]


def solve_frac(M, rhs):
    """Exact Gaussian elimination over the rationals; returns None if singular."""
    m = len(M); A = [[F(x) for x in row] + [F(b)] for row, b in zip(M, rhs)]
    for col in range(m):
        piv = next((r for r in range(col, m) if A[r][col] != 0), None)
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        for r in range(m):
            if r != col and A[r][col] != 0:
                f = A[r][col] / A[col][col]
                A[r] = [a - f * b for a, b in zip(A[r], A[col])]
    return [A[i][m] / A[i][i] for i in range(m)]


verts = []
for S in itertools.combinations(range(len(rows)), n):
    MT = [[Arows[s][i] for s in S] for i in range(n)]  # A_S^T  (n x n)
    yS = solve_frac(MT, [1] * n)
    if yS is not None and all(v >= 0 for v in yS):
        verts.append((S, yS))
# exact dual feasibility re-check: coverage of every r_i == 1
for S, yS in verts:
    for i in range(n):
        assert sum(yS[t] * Arows[s][i] for t, s in enumerate(S)) == 1
print("exact rational dual vertices on active rows:", len(verts))


# ---- 3: interval gradients
def grad(row):
    g = [iv.mpf(0)] * d
    if row[0] == "w":
        _, i, k = row
        idx = [i, i, n + i, n + i][k]; g[idx] = iv.mpf([1, -1, 1, -1][k])
    else:
        _, i, j = row
        dd = iv.sqrt((X[i] - X[j]) ** 2 + (Y[i] - Y[j]) ** 2)
        g[i] = (X[i] - X[j]) / dd; g[j] = -g[i]; g[n + i] = (Y[i] - Y[j]) / dd; g[n + j] = -g[n + i]
    return g


rg = [grad(r) for r in rows]
G_iv = [[sum((iv.mpf(yS[t].numerator) / yS[t].denominator) * rg[s][k] for t, s in enumerate(S)) for k in range(d)]
        for S, yS in verts]
G = np.array([[float(gk.mid) for gk in g] for g in G_iv])
print("gradient rank:", np.linalg.matrix_rank(G - G.mean(0), tol=1e-9))

# ---- 3b: largest a with all 2d targets in conv(G) (float LP), then certify with exact weights
m = len(G)
def max_a(t):
    # variables w (m), a ; max a s.t. G^T w - a t = 0, sum w = 1, w >= 0
    Aeq = np.zeros((d + 1, m + 1)); Aeq[:d, :m] = G.T; Aeq[:d, m] = -t; Aeq[d, :m] = 1
    res = linprog(np.r_[np.zeros(m), -1], A_eq=Aeq, b_eq=np.r_[np.zeros(d), 1], bounds=[(0, None)] * m + [(0, None)],
                  method="highs")
    return res.x[m] if res.status == 0 else 0.0
targets = [s * np.eye(d)[k] for k in range(d) for s in (1, -1)]
a = 0.95 * min(max_a(t) for t in targets)
print("float a (95% of min over targets):", a)
eps = iv.mpf(0); a_iv = iv.mpf(mpmath.mpf(a)); WEIGHTS = []
for ti, t in enumerate(targets):
    Aeq = np.zeros((d + 1, m)); Aeq[:d, :] = G.T; Aeq[d, :] = 1
    res = linprog(np.zeros(m), A_eq=Aeq, b_eq=np.r_[a * t, 1], bounds=[(0, None)] * m, method="highs")
    assert res.status == 0
    w = [F(float(max(v, 0.0))).limit_denominator(10 ** 15) for v in res.x]
    tot = sum(w); w = [x / tot for x in w]  # exact convex weights: >= 0, sum exactly 1
    WEIGHTS.append({str(v): f"{x.numerator}/{x.denominator}" for v, x in enumerate(w) if x != 0})
    p = [sum((iv.mpf(wi.numerator) / wi.denominator) * G_iv[v][k] for v, wi in enumerate(w) if wi != 0) for k in range(d)]
    err = iv.sqrt(sum((p[k] - a_iv * float(t[k])) ** 2 for k in range(d)))
    eps = iv.mpf([0, max(float(eps.b), float(err.b))])
gamma = a_iv / iv.sqrt(d) - eps
print("gamma_rig lower bound:", mpmath.nstr(gamma.a, 12), "(eps", mpmath.nstr(eps.b, 3), ")")
assert gamma.a > 0, "gamma not certified"

# ---- 4-5: curvature and radius (fixed point in floats, final check in intervals)
dstar = {(i, j): iv.sqrt((X[i] - X[j]) ** 2 + (Y[i] - Y[j]) ** 2) for i in range(n) for j in range(i + 1, n)}
def H_of(rho):
    H = iv.mpf(0)
    for S, yS in verts:
        h = iv.mpf(0)
        for t, s in enumerate(S):
            if rows[s][0] == "p":
                i, j = rows[s][1], rows[s][2]
                h += (iv.mpf(yS[t].numerator) / yS[t].denominator) * 2 / (dstar[(i, j)] - iv.sqrt(2) * rho)
        H = iv.mpf([0, max(float(H.b), float(h.b))])
    return H
rho = 1e-3
import os
RF = float(os.environ.get("RHO_FACTOR", "1"))  # 1 = rho*H = gamma (n = 3, 4 release); up to < 2 is allowed (step 5)
assert 0 < RF < 2
for _ in range(60):
    rho = RF * float(gamma.a.mid) / float(H_of(iv.mpf(rho)).b.mid)
rho_rig = F(rho).limit_denominator(10 ** 12) * F(999, 1000)  # rational, slightly inside
H = H_of(iv.mpf(mpmath.mpf(rho_rig.numerator) / rho_rig.denominator))
ok = (iv.mpf(mpmath.mpf(rho_rig.numerator) / rho_rig.denominator) * H).b <= 2 * gamma.a
print("H upper:", mpmath.nstr(H.b, 10), "| rho_rig:", float(rho_rig), "| check rho*H <= 2*gamma:", bool(ok))
assert ok

out ={"n": n, "L_40": E["sum_40"], "dual_vertices": [[list(S), [str(v) for v in yS]] for S, yS in verts],
       "active_rows": [list(r) for r in rows], "a": a, "a_exact": f"{F(a).numerator}/{F(a).denominator}", "weights": WEIGHTS, "eps_upper": str(eps.b), "gamma_lower": str(gamma.a),
       "H_upper": str(H.b), "rho_rig": f"{rho_rig.numerator}/{rho_rig.denominator}", "rho_float": float(rho_rig)}
json.dump(out, open(os.environ.get("LOCAL_OUT", f"certificates/local_n{n}.json"), "w"), indent=1)
print(f"LOCAL CERTIFICATE n={n}: PASS  (f <= L on the ball |c - c*| <= {float(rho_rig):.6g})")
