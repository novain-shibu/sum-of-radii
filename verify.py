"""Independent verifier for the global part of the S_n proof (no numpy, no scipy, no code shared with the prover).
Exact rational arithmetic only (fractions + integer square roots).

It re-derives every box itself (top-level half-boxes in itertools.product order, then the split rule:
widest coordinate, lowest index on ties, midpoint, low child first) and reads one log line per node:
  X  -> split (no claim; the verifier performs the split itself)
  S  -> check EXACTLY that the box misses D = {x_0 <= x_1 <= ... <= x_{n-1}, x_0 + x_{n-1} <= 1}
  B k-> check EXACTLY that every point of the box is within rho of symmetric image k of the optimum
  C  -> dual certificate: repair to exact feasibility (each radius covered with total price >= 1), then check
        sum_pairs y_ij * UB(max distance) + sum_i y_i * (max wall distance) <= L_low   (weak duality).
Because the leaves tile the reduced domain and every leaf is certified, no packing with centres in D (and hence,
by the symmetry lemma, no packing at all) outside the certified balls exceeds L. Inside the balls: local certificate.
Usage: python verify.py 3"""
import gzip, itertools, json, math, sys, time
from fractions import Fraction as F

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
d = 2 * n
E = json.load(open(f"certificates/exact_n{n}.json")); LOC = json.load(open(f"certificates/local_n{n}.json"))
Vc = E["centres_radii_40"]
L_low = F(E["sum_40"]) - F(1, 10 ** 38)                 # exact optimum is within 1e-40 of the 40-digit value
num, den = LOC["rho_rig"].split("/"); RHO = F(int(num), int(den))
DELTA = F(1, 10 ** 37)                                  # |centre_40 - exact centre| * sqrt(d), generous
R_EFF2 = (RHO - DELTA) ** 2
C40 = [F(Vc[f"x{i}"]) for i in range(n)] + [F(Vc[f"y{i}"]) for i in range(n)]
PAIRS = [(i, j) for i in range(n) for j in range(i + 1, n)]
SQ = 2 ** 64


def images(c):
    x, y = c[:n], c[n:]; out = []
    for sx, sy, sw in itertools.product((0, 1), repeat=3):
        X = [1 - v if sx else v for v in x]; Y = [1 - v if sy else v for v in y]
        if sw:
            X, Y = Y, X
        pts = sorted(zip(X, Y))
        out.append([p[0] for p in pts] + [p[1] for p in pts])
    # Ties in x: every renumbering of the disks that keeps x sorted is another image of the optimum (f does not
    # depend on the numbering). Appended after the first 8 so the n = 3, 4 indices stay the same.
    seen = [tuple(v) for v in out]
    for sx, sy, sw in itertools.product((0, 1), repeat=3):
        X = [1 - v if sx else v for v in x]; Y = [1 - v if sy else v for v in y]
        if sw:
            X, Y = Y, X
        for p in itertools.permutations(range(n)):
            if all(X[p[i]] <= X[p[i + 1]] for i in range(n - 1)):
                v = tuple(X[i] for i in p) + tuple(Y[i] for i in p)
                if v not in seen:
                    seen.append(v); out.append(list(v))
    return out


IMGS = images(C40)


def sqrt_up(q):
    """Rational upper bound of sqrt(q) for q >= 0 (exact integers)."""
    p, r = q.numerator, q.denominator
    t = p * r * SQ * SQ
    s = math.isqrt(t)
    if s * s < t:
        s += 1
    return F(s, r * SQ)


def wall_max(lo, hi):
    # max over [lo,hi] of min(v, 1-v): 1/2 if 1/2 inside, else the endpoint closer to 1/2
    return F(1, 2) if lo <= F(1, 2) <= hi else max(min(lo, 1 - lo), min(hi, 1 - hi))


SYMV = json.load(open(f"logs/n{n}/summary.json")).get("sym", "X") if __name__ == "__main__" else "X"


def check_S(lo, hi):
    if any(lo[i] > hi[i + 1] for i in range(n - 1)):
        return True
    if SYMV == "D8":  # every packing has an image with x sorted and centroid in cx <= cy <= 1/2 (8 symmetries + relabel)
        return sum(lo[:n]) > sum(hi[n:]) or sum(lo[n:]) > F(n, 2)
    return lo[0] + lo[n - 1] > 1


def check_B(lo, hi, k):
    c = IMGS[k]
    far2 = sum(max(abs(lo[t] - c[t]), abs(hi[t] - c[t])) ** 2 for t in range(d))
    return far2 <= R_EFF2


def check_C(lo, hi, yp, yw):
    if any(v < 0 for v in yp) or any(v < 0 for v in yw):
        return False, "negative price"
    cover = list(yw)
    for (i, j), v in zip(PAIRS, yp):
        cover[i] += v; cover[j] += v
    m = min(cover)
    if m <= 0:
        return False, "uncovered radius"
    s = 1 / m
    bound = F(0)
    for (i, j), v in zip(PAIRS, yp):
        if v:
            dx = max(hi[i] - lo[j], hi[j] - lo[i]); dy = max(hi[n + i] - lo[n + j], hi[n + j] - lo[n + i])
            bound += v * sqrt_up(dx * dx + dy * dy)
    for i, v in enumerate(yw):
        if v:
            bound += v * min(wall_max(lo[i], hi[i]), wall_max(lo[n + i], hi[n + i]))
    bound *= s
    return bound <= L_low, bound


def replay(lines, lo, hi, stats):
    line = next(lines).split()
    t = line[0]
    if t == "X":
        w = [hi[k] - lo[k] for k in range(d)]; k = max(range(d), key=lambda q: (w[q], -q)); mid = (lo[k] + hi[k]) / 2
        h2 = list(hi); h2[k] = mid; replay(lines, lo, h2, stats)
        l3 = list(lo); l3[k] = mid; replay(lines, l3, hi, stats)
        stats["X"] += 1; return
    if t == "S":
        assert check_S(lo, hi), f"S leaf intersects D: {lo} {hi}"
    elif t == "B":
        assert check_B(lo, hi, int(line[1])), f"B leaf not inside ball: {lo} {hi}"
    elif t == "C":
        bar = line.index("|")
        yp = [F(float(v)) for v in line[1:bar]]; yw = [F(float(v)) for v in line[bar + 1:]]
        ok, info = check_C(lo, hi, yp, yw)
        assert ok, f"C leaf fails ({info}): {lo} {hi}"
        if isinstance(info, F):
            stats["max_bound"] = max(stats["max_bound"], info)
    else:
        raise AssertionError(f"unknown record {t}")
    stats[t] += 1


def sqrt_down(q):
    p, r = q.numerator, q.denominator
    return F(math.isqrt(p * r * SQ * SQ), r * SQ)


def verify_local():
    """Independent re-check of Lemma 5 with exact rational intervals (no mpmath, no floats in any decision).
    Proves: f(c) <= L for |c - c*| <= RHO, around c* and (by symmetry) every image of it."""
    rows = [tuple(r) for r in LOC["active_rows"]]
    TOLC = F(1, 10 ** 38)
    lo_c = [v - TOLC for v in C40]; hi_c = [v + TOLC for v in C40]
    R40 = [F(Vc[f"r{i}"]) for i in range(n)]
    # rows used by the certificate must be active at c* (exact activity: Lemma 4; here a consistency check)
    for r in rows:
        if r[0] == "w":
            i, k = r[1], r[2]; val = [C40[i], 1 - C40[i], C40[n + i], 1 - C40[n + i]][k]
            assert abs(val - R40[i]) < F(1, 10 ** 30), f"wall row {r} not active"
        else:
            i, j = r[1], r[2]
            dist2 = (C40[i] - C40[j]) ** 2 + (C40[n + i] - C40[n + j]) ** 2
            assert abs(dist2 - (R40[i] + R40[j]) ** 2) < F(1, 10 ** 30), f"pair row {r} not active"

    def dist_iv(i, j):
        def sq(a, b):  # interval of t^2 for t in [a, b]
            lo = F(0) if a <= 0 <= b else min(a * a, b * b)
            return lo, max(a * a, b * b)
        dxl, dxh = lo_c[i] - hi_c[j], hi_c[i] - lo_c[j]; dyl, dyh = lo_c[n + i] - hi_c[n + j], hi_c[n + i] - lo_c[n + j]
        a2, b2 = sq(dxl, dxh); c2, e2 = sq(dyl, dyh)
        return (dxl, dxh), (dyl, dyh), sqrt_down(a2 + c2), sqrt_up(b2 + e2)

    def div_iv(a, b):  # [a0,a1] / [b0,b1], b0 > 0
        q = [a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1]]
        return min(q), max(q)

    def row_grad(r):
        g = [(F(0), F(0))] * d
        if r[0] == "w":
            i, k = r[1], r[2]; idx = [i, i, n + i, n + i][k]; s = F([1, -1, 1, -1][k]); g[idx] = (s, s)
        else:
            i, j = r[1], r[2]; dx, dy, dlo, dhi = dist_iv(i, j)
            gx = div_iv(dx, (dlo, dhi)); gy = div_iv(dy, (dlo, dhi))
            g[i] = gx; g[j] = (-gx[1], -gx[0]); g[n + i] = gy; g[n + j] = (-gy[1], -gy[0])
        return g

    RG = [row_grad(r) for r in rows]
    verts = []
    for S, ys in LOC["dual_vertices"]:
        y = [F(v) for v in ys]
        assert all(v >= 0 for v in y), "negative dual"
        for i in range(n):  # exact dual feasibility: each radius covered with total price exactly 1
            cov = sum(yv for s, yv in zip(S, y) if (rows[s][0] == "w" and rows[s][1] == i)
                      or (rows[s][0] == "p" and i in (rows[s][1], rows[s][2])))
            assert cov == 1, "dual vertex does not cover a radius exactly"
        G = [(sum(yv * RG[s][k][0] for s, yv in zip(S, y)), sum(yv * RG[s][k][1] for s, yv in zip(S, y))) for k in range(d)]
        verts.append((S, y, G))
    a = F(*map(int, LOC["a_exact"].split("/")))
    targets = [(k, sgn) for k in range(d) for sgn in (1, -1)]
    eps = F(0)
    for (k, sgn), W in zip(targets, LOC["weights"]):
        w = {int(v): F(*map(int, x.split("/"))) for v, x in W.items()}
        assert all(x >= 0 for x in w.values()) and sum(w.values()) == 1, "weights not convex"
        err2 = F(0)
        for q in range(d):
            plo = sum(x * verts[v][2][q][0] for v, x in w.items()); phi = sum(x * verts[v][2][q][1] for v, x in w.items())
            tq = a * sgn if q == k else F(0)
            e = max(abs(plo - tq), abs(phi - tq)); err2 += e * e
        eps = max(eps, sqrt_up(err2))
    gamma = a / sqrt_up(F(d)) - eps
    assert gamma > 0, "gamma not positive"
    s2 = sqrt_up(F(2)); H = F(0)
    for S, y, _ in verts:
        h = F(0)
        for s, yv in zip(S, y):
            if rows[s][0] == "p":
                _, _, dlo, _ = dist_iv(rows[s][1], rows[s][2]); den = dlo - s2 * RHO
                assert den > 0
                h += yv * 2 / den
        H = max(H, h)
    ok = RHO * H <= 2 * gamma
    print(f"LOCAL n={n}: {len(verts)} exact dual vertices, gamma >= {float(gamma):.6f}, H <= {float(H):.4f}, "
          f"rho = {float(RHO):.7f}, rho*H <= 2*gamma: {ok}")
    assert ok, "local certificate fails"


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    T0 = time.time(); stats = {"S": 0, "B": 0, "C": 0, "X": 0, "max_bound": F(0)}
    verify_local()
    for k, bits in enumerate(itertools.product((0, 1), repeat=d)):
        lo = [F(b, 2) for b in bits]; hi = [v + F(1, 2) for v in lo]
        with gzip.open(f"logs/n{n}/sub{k}.txt.gz", "rt") as fh:
            it = iter(fh)
            replay(it, lo, hi, stats)
            assert next(it, None) is None, f"extra lines in sub{k}"
    print(f"VERIFIED n={n}: every node certified. leaves S={stats['S']} B={stats['B']} C={stats['C']}, splits={stats['X']}")
    print(f"largest certified bound outside balls = {float(stats['max_bound']):.12f} <= L_low = {float(L_low):.12f}")
    print(f"PASS ({SYMV} symmetry reduction): local certificate + global tiling verified for n={n}. {time.time() - T0:.0f} s")
