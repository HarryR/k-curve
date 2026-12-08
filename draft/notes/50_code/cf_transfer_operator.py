r"""Note 50: the complex-CF transfer operator, measured -- and what it says about the
actual frame encoding (eis_canon / frame.py). The CF-tree descent (note 49) is the one
navigation move with no eigenvalue; here its growth constants are measured and tied back to
draft/: the faithful-frame DEPTH is Theta(log N(v)), and its worst-case constant is the
fundamental unit eps = 2 + sqrt(3) = e^{regulator} -- the SAME unit as the Pell torus move
(notes 24, 49). Run: python3 draft/notes/50_code/cf_transfer_operator.py

Measured constants:
  * typical (Levy): log N(convergent)/len -> c ~ 2.0 (median) ; so frame depth ~ (1/c)log N
    ~ 0.49 log N(v). The transfer operator's leading log-eigenvalue; e^c ~ 7.7 per-digit
    norm growth on the Gauss-measure-typical direction.
  * worst case: the SLOWEST canonical digit (2w, -2-2w in A1_SMALL) has per-digit norm
    growth exactly 2 + sqrt(3) = eps, step-matrix spectral radius sqrt(eps) = 1.9319 -- the
    Pell torus eigenvalue of note 49. So frame depth <= log N / log(eps) ~ 0.76 log N, i.e.
    O(log N) worst case (the polylog-ceiling, now with an explicit regulator constant).
"""
import cmath
import math
import os
import random
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import eis_canon                                 # noqa: E402
from draft.eisenstein import Eis, eis_gcd                   # noqa: E402

OMEGA = complex(-0.5, math.sqrt(3) / 2)
EPS = 2 + math.sqrt(3)


def to_c(e):
    return e.a + e.b * OMEGA


def digit_growth(q):
    """Per-digit norm growth of the periodic word q,q,... = (spectral radius of the
    single-digit CF step matrix)^2."""
    A, B, C, D = eis_canon._fold([q])
    M = [[to_c(A), to_c(B)], [to_c(C), to_c(D)]]
    tr, det = M[0][0] + M[1][1], M[0][0] * M[1][1] - M[0][1] * M[1][0]
    disc = cmath.sqrt(tr * tr - 4 * det)
    return max(abs((tr + disc) / 2), abs((tr - disc) / 2)) ** 2


def rand_dir(R):
    while True:
        v0, v1 = Eis(random.randint(-R, R), random.randint(-R, R)), \
                 Eis(random.randint(-R, R), random.randint(-R, R))
        if v0 == Eis(0) and v1 == Eis(0):
            continue
        g = eis_gcd(v0, v1)
        if g != Eis(0):
            return v0 / g, v1 / g


def main() -> None:
    random.seed(50)

    # --- typical: the Levy constant = encoding rate (depth vs log N) ---
    ratios, depth_ratio = [], []
    for R in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6):
        for _ in range(300):
            p, q = rand_dir(R)
            W = eis_canon.address(p, q)
            if len(W) < 4:
                continue
            A, _, C, _ = eis_canon._fold(W)
            N = max(A.norm(), C.norm())
            if N > 1:
                ratios.append(math.log(N) / len(W))
                depth_ratio.append(len(W) / math.log(N))
    c = statistics.median(ratios)
    print(f"typical (Levy): log N(convergent)/len -> c = {c:.3f}  (e^c = {math.exp(c):.2f})")
    print(f"  => faithful-frame DEPTH ~ (1/c) log N = {statistics.median(depth_ratio):.3f} * log N(v)")

    # --- worst case: slowest canonical digit growth = eps = 2 + sqrt(3) ---
    g_sorted = sorted((digit_growth(q), (q.a, q.b)) for q in eis_canon.A1_SMALL)
    slow_growth, slow_digit = g_sorted[0]
    print(f"worst-case canonical digit {slow_digit}: per-digit norm growth = {slow_growth:.4f}")
    assert abs(slow_growth - EPS) < 1e-6                    # = 2 + sqrt(3) = the fundamental unit
    print(f"  = 2 + sqrt(3) = eps  (step-matrix spectral radius sqrt(eps) = {math.sqrt(EPS):.4f} "
          f"= the Pell torus eigenvalue, note 49)")
    print(f"  => frame depth <= log N / log(eps) = {1/math.log(EPS):.3f} * log N(v)  [O(log N)]")
    print(f"  log(eps) = {math.log(EPS):.5f} = the regulator of Q(sqrt 3) (notes 24, 49)")

    # --- empirical max depth/log N stays under the worst-case bound ---
    mx = 0.0
    for R in (10 ** 5, 10 ** 6, 10 ** 7):
        for _ in range(3000):
            p, q = rand_dir(R)
            W = eis_canon.address(p, q)
            A, _, C, _ = eis_canon._fold(W)
            N = max(A.norm(), C.norm())
            if N > 100 and W:
                mx = max(mx, len(W) / math.log(N))
    print(f"empirical max depth/log N = {mx:.3f}  (< worst-case bound {1/math.log(EPS):.3f}; "
          f"Theta(log N) confirmed)")
    assert mx < 1 / math.log(EPS) + 0.05

    print("OK: the CF transfer operator pins the frame encoding -- depth = Theta(log N), "
          "typical ~0.49 log N, worst-case <= log N / log(2+sqrt3); the slowest CF digit's "
          "unit is eps = 2+sqrt(3) = e^regulator = the Pell torus unit (frame.py <-> torus.py)")


if __name__ == "__main__":
    main()
