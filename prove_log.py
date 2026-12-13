"""Step 3b: rigorous B&B that LOGS every node, so an independent verifier can replay the proof.
Domain: centres in [0,1]^(2n), coordinates (x_0..x_{n-1}, y_0..y_{n-1}). Top level: the 2^(2n) half-boxes in
itertools.product((0,1), repeat=2n) order; each non-trivially-feasible one gets its own log file logs/n{n}/sub{k}.txt.gz.
Node order (depth first): process node; if split, process LOW child (coordinate k in [lo, mid]) then HIGH child.
Split rule: widest coordinate, lowest index on ties, midpoint. Log lines, one per node in that order:
  X                 node is split (no claim)
  S                 node lies outside the reduced domain D (x sorted, x_0 + x_{n-1} <= 1)
  B <img>           node lies inside the certified ball around symmetric image <img> of the optimum
  C <yp...> | <yw...>  dual certificate: pair prices (pairs in i<j order) and wall prices, bound <= L
Usage: python prove_log.py 3 [workers]"""
import gzip, itertools, json, math, os, sys, time
from multiprocessing import Pool
import numpy as np
import bb

bb.RIGOROUS = True
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
WORKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 6
E = json.load(open(f"certificates/exact_n{n}.json")); Vc = E["centres_radii_40"]
LOC = json.load(open(f"certificates/local_n{n}.json"))
C0 = np.array([float(Vc[f"x{i}"]) for i in range(n)] + [float(Vc[f"y{i}"]) for i in range(n)])
RHO = LOC["rho_float"] * (1 - 1e-9)
L = float(E["sum_40"]) - 1e-14  # prune strictly below L


def images(c):
    """All 8 square symmetries, each followed by sorting circles by x (the relabelling the verifier also uses)."""
    x, y = c[:n], c[n:]; out = []
    for sx, sy, sw in itertools.product((0, 1), repeat=3):
        X, Y = (1 - x if sx else x), (1 - y if sy else y)
        if sw:
            X, Y = Y, X
        o = np.lexsort((Y, X)); out.append(np.r_[X[o], Y[o]])
    # Ties in x (n = 5: two disks at x = 1/4 and two at x = 3/4): every renumbering that keeps x sorted is also an
    # image of the optimum inside D. Append the missing ones after the first 8, so n = 3, 4 indices do not change.
    seen = [tuple(v) for v in out]
    for sx, sy, sw in itertools.product((0, 1), repeat=3):
        X, Y = (1 - x if sx else x), (1 - y if sy else y)
        if sw:
            X, Y = Y, X
        for p in itertools.permutations(range(n)):
            if all(X[p[i]] <= X[p[i + 1]] for i in range(n - 1)):
                v = tuple(X[list(p)]) + tuple(Y[list(p)])
                if v not in seen:
                    seen.append(v); out.append(np.array(v))
    return out


IMGS = images(C0)


DUAL = os.environ.get("DUAL", "lp")  # "lp": HiGHS per box (n = 3, 4 release); "vert": min over precomputed price vertices
BOX_UB = bb.box_ub_vert if DUAL == "vert" else bb.box_ub
SYM = os.environ.get("SYM", "X")  # "X": x-sort + x-mirror (v1);  "D8": x-sort + centroid in cx <= cy <= 1/2 (all 8 symmetries)


def sym_out(lo, hi):
    if any(lo[i] > hi[i + 1] for i in range(n - 1)):
        return True
    if SYM == "D8":
        sx_lo, sy_lo, sy_hi = lo[:n].sum(), lo[n:].sum(), hi[n:].sum()
        return sx_lo > sy_hi or sy_lo > n / 2   # box misses {sum x <= sum y <= n/2}
    return lo[0] + lo[n - 1] > 1


def in_ball(lo, hi):
    if float((hi - lo).max()) > 2 * RHO:  # a box wider than the ball's diameter cannot lie inside it
        return -1
    for k, c0 in enumerate(IMGS):
        far = np.maximum(np.abs(lo - c0), np.abs(hi - c0))
        if math.sqrt(float((far ** 2).sum())) <= RHO:
            return k
    return -1


def fmt(cert):
    yp, yw, s = cert
    return "C " + " ".join(repr(float(v) * float(s)) for v in yp) + " | " + " ".join(repr(float(v) * float(s)) for v in yw)


def node(lo, hi, parent_cert, out, stats):
    if sym_out(lo, hi):
        out.write("S\n"); stats["S"] += 1; return
    k = in_ball(lo, hi)
    if k >= 0:
        out.write(f"B {k}\n"); stats["B"] += 1; return
    if DUAL != "vert" and parent_cert is not None and bb.cert_bound(parent_cert, lo, hi, n) < L:
        out.write(fmt(parent_cert) + "\n"); stats["C"] += 1; return
    u = BOX_UB(lo, hi, n); cert = bb.LAST_CERT.get("c")
    if u < L:
        out.write(fmt(cert) + "\n"); stats["C"] += 1; return
    w = hi - lo
    if w.max() < 1e-7:
        raise RuntimeError("box too small without a certificate - proof fails here")
    out.write("X\n"); stats["X"] += 1
    kk = int(np.argmax(w)); mid = (lo[kk] + hi[kk]) / 2
    l2, h2 = lo.copy(), hi.copy(); h2[kk] = mid
    node(l2, h2, cert, out, stats)
    l3, h3 = lo.copy(), hi.copy(); l3[kk] = mid
    node(l3, h3, cert, out, stats)


def work(k):
    bits = list(itertools.product((0, 1), repeat=2 * n))[k]
    lo = np.array(bits, float) * 0.5; hi = lo + 0.5
    stats = {"S": 0, "B": 0, "C": 0, "X": 0}
    os.makedirs(f"logs/n{n}", exist_ok=True)
    done = f"logs/n{n}/sub{k}.done"  # resume marker, written only after the log file is complete and closed
    if os.environ.get("RESUME") == "1" and os.path.exists(done):
        return json.load(open(done))["stats"]
    t = time.time()
    with gzip.open(f"logs/n{n}/sub{k}.txt.gz", "wt") as out:
        node(lo, hi, None, out, stats)
    json.dump({"stats": stats, "seconds": round(time.time() - t, 1)}, open(done, "w"))
    print("sub", k, stats, round(time.time() - t, 1), "s", flush=True)
    return stats


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    T0 = time.time()
    with Pool(WORKERS) as p:
        res = p.map(work, range(2 ** (2 * n)), chunksize=1)
    tot = {k: sum(r[k] for r in res) for k in res[0]}
    json.dump({"n": n, "sym": SYM, "dual": DUAL, "totals": tot, "seconds": round(time.time() - T0, 1)},
              open(f"logs/n{n}/summary.json", "w"))
    print("PROVER DONE", n, tot, round(time.time() - T0, 1), "s")
