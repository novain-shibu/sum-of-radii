# Maximum sum of radii of 3, 4 and 5 disks in a square: optimality proofs (computer-assisted)

**Theorem.** Let S_n be the largest possible value of r_1 + ... + r_n over n closed disks with pairwise disjoint
interiors inside the unit square. Then

    S_3 = 4 - 3/sqrt(2) - sqrt(4 - 2 sqrt(2)) = 0.79628745614796345799...
    S_4 = 6 - 2 sqrt(2) - 2 sqrt(4 - 2 sqrt(2)) = 1.00678847466902196479...
    S_5 = (3 + sqrt(2)) / 4 = 1.10355339059327376220...

All three values are attained by the packings found by David W. Cantrell (April 2011), listed on Erich Friedman's
page "Circles in Squares" (sum of radii). So those packings are optimal.

Status: every step below is either proved on paper here or checked by a program with exact rational arithmetic.
Not yet peer reviewed.

## Setup
Write each disk as a centre c_i = (x_i, y_i) and a radius r_i >= 0 (allowing r_i = 0 does not change the supremum,
and the maximum is then attained). A list of disks is a valid packing exactly when
- each disk is inside the square: r_i <= w_i(c) := min(x_i, 1 - x_i, y_i, 1 - y_i), and
- no two disks overlap: r_i + r_j <= d_ij(c) := |c_i - c_j|.

## Lemma 1 (fix the centres, then the radii form a linear program)
For fixed centres c, the best total radius is
    f(c) = max { r_1 + ... + r_n : 0 <= r_i <= w_i(c), r_i + r_j <= d_ij(c) }.
So S_n = max over c in [0,1]^(2n) of f(c). The maximum exists because f is continuous on a compact set.

## Lemma 2 (one price list bounds f everywhere)
Take prices y_i >= 0 (one per disk, on its wall row) and y_ij >= 0 (one per pair) such that each radius is
covered with total price at least 1, that is y_i + sum_j y_ij >= 1 for every i. Then for EVERY c
    f(c) <= sum_i y_i w_i(c) + sum_{i<j} y_ij d_ij(c).
Proof: for any valid r, sum r_i <= sum_i r_i (y_i + sum_j y_ij) = sum_i y_i r_i + sum_{i<j} y_ij (r_i + r_j), and each
bracket is at most w_i or d_ij. On a box of centres, replacing each w_i and d_ij by its largest value on the box
gives one number that bounds f on the whole box.

## Lemma 3 (symmetry: search only a small part of the square)
f does not change under the 8 symmetries of the square or under renumbering the disks.
- n = 3: every packing has a copy with x_1 <= x_2 <= x_3 and x_1 + x_3 <= 1 (renumber by x; if x_1 + x_3 > 1,
  reflect x -> 1 - x and renumber again, which gives x_1 + x_3 < 1).
- n = 4 and n = 5: every packing has a copy with x_1 <= ... <= x_n and mean(x) <= mean(y) <= 1/2 (reflect
  y -> 1 - y if mean(y) > 1/2; reflect x -> 1 - x if mean(x) > 1/2; swap x and y if mean(x) > mean(y); then renumber
  by x, which changes no mean).
Call this region D. It is enough to show f <= L on D.

## Lemma 4 (the value is reached: lower bound)
Cantrell's packing, with its centres and radii written exactly in Q(sqrt 2, sqrt(4 - 2 sqrt 2)), satisfies every
constraint exactly (n = 3: 15 constraints, 9 of them with equality; n = 4: 22 constraints, 13 with equality;
n = 5: 30 constraints, 16 with equality), and its radii add up exactly to the value L in the theorem. So S_n >= L.
For n = 5 the packing is fully rational except one radius: centres (1/4, 1/4), (1/4, 3/4), (1/2, 1/2), (3/4, 1/4),
(3/4, 3/4); radius 1/4 for the four corner disks and (sqrt 2 - 1)/4 for the middle one (`exact_n5.py` writes it).
Checked by `check_lower.py` (sympy): equalities by exact minimal polynomials, strict inequalities by evaluation at
80 digits of numbers already known to be non-zero.

## Lemma 5 (near the optimum: local certificate)
Let c* be the optimal centres. Price lists y_v that use only the constraints holding with equality at c* satisfy
D_v(c*) = L exactly (the price list covers each radius exactly once, so it adds up the radii). Let g_v be the
gradient of D_v at c* and H_v a bound on its curvature.
1. Ball inside the gradients: for each of the 2d targets t = +-a e_k (d = 2n), exact convex weights give a point
   p_t of conv{g_v} with |p_t - t| <= eps. For a unit move u, pick k with |u_k| largest (so |u_k| >= 1/sqrt(d)) and
   t = -a sign(u_k) e_k: then p_t . u <= -a |u_k| + eps <= -gamma, with gamma = a / sqrt(d) - eps > 0. Since p_t is
   an average of the g_v, some v has g_v . u <= -gamma |u| for every move u.
2. Curvature: the Hessian of d_ij, as a function of all centres, has norm at most 2 / |c_i - c_j|. Along a move of
   length at most rho, |c_i - c_j| >= d*_ij - sqrt(2) rho. So H_v <= sum over pair rows of y_ij * 2 / (d*_ij - sqrt(2) rho).
3. Taylor: f(c* + u) <= min_v D_v(c* + u) <= L - gamma |u| + H |u|^2 / 2 <= L whenever |u| <= rho and rho H <= 2 gamma.
   For n = 3, 4 we took rho with rho H = gamma; for n = 5, rho H = 1.9 gamma (a bigger ball, still inside the rule).

| n | price lists | gamma >= | H <= | rho |
|---|---|---|---|---|
| 3 | 45 | 0.056412 | 5.8318 | 0.0096632 |
| 4 | 248 | 0.102268 | 8.2331 | 0.0124088 |
| 5 | 1060 | 0.139533 | 12.5585 | 0.0210875 |

The same ball works around every symmetric copy of c* and around every renumbering of its disks (f does not depend
on the numbering). This matters for n = 5: two disks share x = 1/4 and two share x = 3/4, so the optimum has 4
copies with x sorted, and the search and the verifier use all of them.
Produced by `cert_local.py`; re-checked independently inside
`verify.py` (function `verify_local`) with exact fractions and integer square roots only (no floating point in any
decision).

## Lemma 6 (everywhere else: global search)
`prove_log.py` cuts [0,1]^(2n) into the 2^(2n) half-boxes, then splits boxes in half (widest side first, lowest
index on ties) and writes one line per box. Each final box gets one claim:
- S: the box misses D (Lemma 3);
- B: the box lies inside a certified ball around a symmetric copy of c* (Lemma 5);
- C: a price list (Lemma 2) whose bound on the box is below L.
For n = 5 the prover takes, for each box, the best of the 143 vertices of {y >= 0 : every radius covered at least
once} (all entries 0, 1/2 or 1, found once with exact fractions); this gives the same bound as solving the linear
program, much faster. The verifier does not use that list: it checks every logged price list on its own.
`verify.py` re-creates every box itself from the split rule and checks every claim with exact fractions. For C it
first rescales the prices so that every radius is covered at least once, then adds up the exact upper bounds.

| n | final boxes | S | B | C | largest C bound | L |
|---|---|---|---|---|---|---|
| 3 | 77,834 | 6,966 | 484 | 70,384 | 0.796285933602 | 0.796287456148 |
| 4 | 386,578 | 93,169 | 1,774 | 291,635 | 1.006780951541 | 1.006788474669 |
| 5 | 30,864,394 | 7,513,293 | 89,154 | 23,261,947 | 1.103552313050 | 1.103553390593 |

For n = 5 the gap between the largest C bound and L is about 1.1e-6. It is small, but every bound is an exact upper
bound, so it is still a proof.

## Conclusion
On D, every point lies in a box that misses D, in a certified ball (f <= L there), or in a box where f < L. With
Lemma 3, f <= L for every packing, so S_n <= L. With Lemma 4, S_n = L for n = 3, 4 and 5.

## Checks run
- `verify.py 3` and `verify.py 4`: PASS on 2026-12-13 (certificates/verify_n3_2026-12-13.txt, verify_n4_2026-12-13.txt).
- `check_lower.py 3` and `check_lower.py 4`: PASS on 2026-12-13.
- `verify.py 5`: PASS on 2026-12-13 (certificates/verify_n5_2026-12-13.txt; 30 minutes on one core).
  `check_lower.py 5`: PASS on 2026-12-13. With the v1.1.0 code, `verify.py 3` and `verify.py 4` PASS with the same
  counts, and `prove_log.py` rebuilds the shipped n = 3 and n = 4 logs exactly (every file identical).
- A second machine (Kaggle CPU) re-ran the whole pipeline from scratch on 2026-12-01: same logs, node for node, PASS.
- n = 5: a second machine (Kaggle CPU, 4 cores) re-ran the whole pipeline from scratch on 2026-12-13: same
  ball radius rho, same logs node for node (all 1,024 log fingerprints equal), `verify.py 5` PASS.

## Known before
Friedman's page lists n = 3, 4 and 5 as found by D. W. Cantrell in April 2011, not proved (checked 2026-12-13).
Berthold et al. (arXiv 2605.04850, 2026) report optimality proofs for this problem only for trivial cases. n = 1 and
n = 2 are trivial.
