r"""Note 47: the SEXTIC layer -- how the six twists y^2 = x^3 + g^j act on the Hecke-angle
Weyl spectrum. Completes the arc notes 23 -> 25 -> 46. Run:
python3 draft/notes/47_code/sextic_twist_harmonics.py [--X 30000]

For a fixed split prime p = 1 mod 3 and a sextic non-residue g, the six twists
y^2 = x^3 + g^j (j = 0..5) multiply the Frobenius by the sextic residue character
chi = (4 . /pi)_6 in mu_6 -- i.e. they ROTATE the Frobenius angle through the full mu_6:
    a_p^{(j)} = 2 sqrt(p) cos(alpha_p + k(j) pi/3),   {k(j)} = {0,..,5} (a permutation).
So the six normalized traces are a single mu_6 orbit of cosines. The m-th Chebyshev Weyl
sum  S_m^{(j)} = sum_p T_m(a_p^{(j)} / 2 sqrt p)  then obeys the sextic selection rule:

  * 6 | m  : S_m^{(j)} is INDEPENDENT of the twist j (cos(m(alpha + k pi/3)) = cos(m alpha)).
  * 6 !| m : the twist-AVERAGE (1/6) sum_j S_m^{(j)} = 0 (geometric sum of 6th roots).

This is exactly the order-6 finite part of the Grossencharacter psi: psi^m has trivial
sextic part (is "geometric") iff 6 | m, else it is rotated by the twist. Each twist is
itself a CM curve, so each equidistributes arcsine at the ERH 1/sqrt(N) rate (note 46); the
rate is twist-invariant (its constant splits by the three mu_6 cosine-magnitude classes, an
artifact of the real arccos-folding -- the complex Hecke magnitude is exactly invariant).
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                               # noqa: E402
from draft import Curve                                    # noqa: E402
from draft.curve import _sextic_nonresidue                 # noqa: E402


def twist_traces(X):
    rows = []
    for p in sympy.primerange(7, X):
        if p % 3 != 1:
            continue
        g = _sextic_nonresidue(p)
        a = [p + 1 - Curve.j0(p, pow(g, j, p)).order for j in range(6)]
        rows.append((p, a))
    return rows


def cheb(m, x):                                            # T_m(cos) = cos(m . arccos)
    return math.cos(m * math.acos(max(-1.0, min(1.0, x))))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--X", type=int, default=30000)
    args = ap.parse_args()
    rows = twist_traces(args.X)
    N = len(rows)
    print(f"{N} split primes p=1 mod 3 below {args.X}; six twists each")

    # (a) the six twist traces form a mu_6 orbit: a_p(j+3) = -a_p(j)
    assert all(a[j + 3] == -a[j] for _, a in rows for j in range(3))
    # (b) hence <= 3 distinct |a/2sqrt p| (the three mu_6 cosine magnitudes)
    assert all(len({round(abs(v) / (2 * math.sqrt(p)), 9) for v in a}) <= 3 for p, a in rows)
    print("(a,b) a_p(j+3) = -a_p(j): six traces are one mu_6 orbit (3 cosine magnitudes)")

    # (c) the sextic selection rule on the Weyl spectrum
    print("  m | max_j |S_m^j - S_m^0| | (1/6) sum_j S_m^j")
    for m in range(1, 8):
        S = [sum(cheb(m, a[j] / (2 * math.sqrt(p))) for p, a in rows) for j in range(6)]
        spread = max(abs(S[j] - S[0]) for j in range(6))
        avg = sum(S) / 6
        print(f"  {m} |   {spread:9.3f}        |   {avg:+9.4f}   "
              f"{'[6|m: twist-INVARIANT]' if m % 6 == 0 else '[avg = 0]'}")
        if m % 6 == 0:
            assert spread < 1e-6                           # twist-invariant
        else:
            assert abs(avg) < 1e-6                         # twist-average vanishes exactly
    print("(c) S_m twist-INVARIANT iff 6|m; twist-AVERAGE = 0 otherwise (the sextic character)")

    # (d) each twist equidistributes arcsine at the 1/sqrt(N) rate (rate twist-invariant;
    #     constant splits by the 3 cosine-magnitude classes, j and j+3 mirror)
    print("  twist j | D_N . sqrt(N)")
    for j in range(6):
        t = sorted(math.acos(max(-1.0, min(1.0, a[j] / (2 * math.sqrt(p))))) / math.pi
                   for p, a in rows)
        D = max(max(abs((i + 1) / N - t[i]), abs(i / N - t[i])) for i in range(N))
        assert D * math.sqrt(N) < 3.0                      # bounded: the 1/sqrt(N) rate
        print(f"    j={j}   | {D * math.sqrt(N):.3f}")
    print("(d) every twist is arcsine at the same ERH 1/sqrt(N) rate (note 46 across the "
          "whole mu_6 orbit); the finite-N constant splits by cosine-magnitude class")
    print("OK: the sextic twist = mu_6 rotation of the Hecke angle; harmonic twist-invariant "
          "iff 6|m -- the order-6 finite part of psi, completing notes 23->25->46")


if __name__ == "__main__":
    main()
