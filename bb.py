"""Limit prover v0 for S_n = max sum of radii of n disks in the unit square (branch-and-bound over CENTRES).
First principles: for FIXED centres, the best radii solve an LP:
    max sum r  s.t.  0 <= r_i <= wall_i,  r_i + r_j <= d_ij.
For a BOX of centre positions, replacing wall_i and d_ij by their maxima over the box gives an LP whose value is an
UPPER bound for every packing with centres in the box (the true feasible set is contained in the relaxed one).
Branch on boxes, prune those with bound < L (best known value). Surviving boxes shrink around the optimum, so the max
bound over all open boxes is a certified upper bound on S_n (up to LP float error; v1 = exact rational dual check).
Symmetry: x_1 <= x_2 <= ... <= x_n (relabelling) and x_1 + x_n <= 1 (mirror in x) cut the search.
Usage: python bb.py --n 3 --tol 1e-3"""
import argparse, heapq, itertools, json, math, time
import numpy as np
from scipy.optimize import linprog
import os
RIGOROUS = os.environ.get("BB_RIGOROUS", "0") == "1"


def box_dw(lo, hi, n):
    """Max wall distance w_i and max pair distance d_ij over the box (the LP right-hand sides)."""
    xl, xh, yl, yh = lo[:n], hi[:n], lo[n:], hi[n:]
    fx = np.where((xl <= 0.5) & (xh >= 0.5), 0.5, np.maximum(np.minimum(xl, 1 - xl), np.minimum(xh, 1 - xh)))
    fy = np.where((yl <= 0.5) & (yh >= 0.5), 0.5, np.maximum(np.minimum(yl, 1 - yl), np.minimum(yh, 1 - yh)))
    iu, ju = np.triu_indices(n, 1)
    dx = np.maximum(xh[iu] - xl[ju], xh[ju] - xl[iu]); dy = np.maximum(yh[iu] - yl[ju], yh[ju] - yl[iu])
    return np.minimum(fx, fy), np.sqrt(dx * dx + dy * dy)


def cert_bound(cert, lo, hi, n):
    """Re-use a parent's dual certificate on a child box: still feasible (coverage does not depend on the box),
    bound = s * (yp . d + yw . w) with distances rounded up. Microseconds instead of an LP solve."""
    yp, yw, s = cert
    w, d = box_dw(lo, hi, n)
    return s * (math.fsum(yp * (d * (1 + 4e-16))) + math.fsum(yw * (w * (1 + 4e-16)))) * (1 + 1e-13)


LAST_CERT = {}


def box_ub(lo, hi, n):
    xl, xh, yl, yh = lo[:n], hi[:n], lo[n:], hi[n:]
    # max over the box of min(x, 1-x): 0.5 if 0.5 inside, else the endpoint nearer 0.5
    fx = np.where((xl <= 0.5) & (xh >= 0.5), 0.5, np.maximum(np.minimum(xl, 1 - xl), np.minimum(xh, 1 - xh)))
    fy = np.where((yl <= 0.5) & (yh >= 0.5), 0.5, np.maximum(np.minimum(yl, 1 - yl), np.minimum(yh, 1 - yh)))
    w = np.minimum(fx, fy)
    iu, ju = np.triu_indices(n, 1)
    dx = np.maximum(xh[iu] - xl[ju], xh[ju] - xl[iu]); dy = np.maximum(yh[iu] - yl[ju], yh[ju] - yl[iu])
    d = np.sqrt(dx * dx + dy * dy)
    m = len(iu)
    A = np.zeros((m, n)); A[np.arange(m), iu] = 1; A[np.arange(m), ju] = 1
    res = linprog(-np.ones(n), A_ub=A, b_ub=d, bounds=list(zip([0] * n, w)), method="highs")
    if res.status != 0:
        return -1.0
    if not RIGOROUS:
        return -res.fun
    # Certificate instead of trust: dual prices from the solver, repaired to be exactly feasible
    # (each r_i must be covered with total price >= 1), bound recomputed with distances rounded UP.
    yp = np.maximum(-np.asarray(res.ineqlin.marginals), 0.0)
    yw = np.maximum(-np.asarray(res.upper.marginals), 0.0)
    cover = yw.copy(); np.add.at(cover, iu, yp); np.add.at(cover, ju, yp)
    if cover.min() <= 0:
        return 1e9  # cannot certify -> force a split
    s = 1.0 / cover.min()  # scaling makes every coverage >= 1 (weak duality then holds exactly)
    LAST_CERT["c"] = (yp, yw, s)
    d_up = d * (1 + 4e-16) + 1e-300
    w_up = w * (1 + 4e-16)
    bound = s * (math.fsum(yp * d_up) + math.fsum(yw * w_up))
    return bound * (1 + 1e-13)  # covers rounding in the products and the sum


_VERTS = {}


def dual_vertices(n):
    """Every vertex of the price polytope {y >= 0 : each radius covered with total price >= 1} (pairs in i<j order,
    then walls), found once with exact fractions: choose k price rows and k radii whose coverage is tight, solve, keep
    the non-negative solutions that cover every radius, drop any list that is >= another one entry by entry.
    The radius LP bound on a box equals min over these vertices of prices . (max distances) (LP duality; the
    right-hand sides are >= 0, so the minimum is reached at a vertex). Replaces one HiGHS solve per box by a small
    matrix product. Soundness never depends on this list being complete: the verifier re-checks every logged list."""
    if n in _VERTS:
        return _VERTS[n]
    from fractions import Fraction as Fr
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cols = [set(p) for p in pairs] + [{i} for i in range(n)]
    found = set()
    for k in range(1, n + 1):
        for S in itertools.combinations(range(len(cols)), k):
            for T in itertools.combinations(range(n), k):
                M = [[Fr(1 if v in cols[s] else 0) for s in S] + [Fr(1)] for v in T]
                ok = True
                for c in range(k):  # exact Gauss-Jordan
                    piv = next((r for r in range(c, k) if M[r][c] != 0), None)
                    if piv is None:
                        ok = False; break
                    M[c], M[piv] = M[piv], M[c]
                    for r in range(k):
                        if r != c and M[r][c] != 0:
                            f = M[r][c] / M[c][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
                if not ok:
                    continue
                y = [Fr(0)] * len(cols)
                for c, s in enumerate(S):
                    y[s] = M[c][k] / M[c][c]
                if min(y) < 0 or any(sum(y[s] for s in range(len(cols)) if v in cols[s]) < 1 for v in range(n)):
                    continue
                found.add(tuple(y))
    found = sorted(found)
    keep = [y for y in found if not any(z != y and all(a <= b for a, b in zip(z, y)) for z in found)]
    V = np.array([[float(v) for v in y] for y in keep])
    _VERTS[n] = V
    return V


def box_ub_vert(lo, hi, n):
    """Same bound as box_ub with BB_RIGOROUS, by minimising over the precomputed price vertices."""
    V = dual_vertices(n)
    w, d = box_dw(lo, hi, n)
    b = np.r_[d * (1 + 4e-16) + 1e-300, w * (1 + 4e-16)]
    vals = V @ b
    k = int(np.argmin(vals))
    m = len(d)
    LAST_CERT["c"] = (V[k, :m], V[k, m:], 1.0)
    return float(vals[k]) * (1 + 1e-13)


def feasible_sym(lo, hi, n):
    for i in range(n - 1):  # x ordering
        if lo[i] > hi[i + 1]:
            return False
    return lo[0] + lo[n - 1] <= 1  # mirror: x_1 + x_n <= 1 must be possible


def run(n, L, tol, max_boxes, time_cap):
    T0 = time.time()
    lo, hi = np.zeros(2 * n), np.ones(2 * n)
    heap = [(-box_ub(lo, hi, n), 0, lo, hi)]; cnt = 1; done_small = []; evaluated = 1; pruned = 0
    while heap:
        nub, _, lo, hi = heapq.heappop(heap)
        ub = -nub
        if ub < L:
            pruned += 1 + len(heap); heap = []; break  # best-first: everything left is below L
        widths = hi - lo
        if widths.max() < tol:
            done_small.append(ub); continue
        if evaluated > max_boxes or time.time() - T0 > time_cap:
            heapq.heappush(heap, (nub, cnt, lo, hi)); break
        k = int(np.argmax(widths)); mid = (lo[k] + hi[k]) / 2
        for a, b in ((lo[k], mid), (mid, hi[k])):
            l2, h2 = lo.copy(), hi.copy(); l2[k], h2[k] = a, b
            if not feasible_sym(l2, h2, n):
                pruned += 1; continue
            u = box_ub(l2, h2, n); evaluated += 1
            if u < L:
                pruned += 1; continue
            cnt += 1; heapq.heappush(heap, (-u, cnt, l2, h2))
    open_max = max([-h[0] for h in heap] + done_small + [L])
    return {"n": n, "L": L, "certified_ub": open_max, "gap": open_max - L, "open_boxes": len(heap),
            "tiny_boxes": len(done_small), "evaluated": evaluated, "pruned": pruned, "seconds": round(time.time() - T0, 1),
            "finished": len(heap) == 0}


KNOWN = {1: 0.5, 2: 2 - math.sqrt(2), 3: 4 - 3 / math.sqrt(2) - math.sqrt(4 - 2 * math.sqrt(2)),
         4: 6 - 2 * math.sqrt(2) - 2 * math.sqrt(4 - 2 * math.sqrt(2)), 5: (3 + math.sqrt(2)) / 4}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3); ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--max_boxes", type=int, default=2_000_000); ap.add_argument("--time_cap", type=float, default=600)
    A = ap.parse_args()
    r = run(A.n, KNOWN[A.n], A.tol, A.max_boxes, A.time_cap)
    print(json.dumps(r))
    json.dump(r, open(f"bb_n{A.n}.json", "w"))
