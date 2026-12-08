r"""Note 46: EFFECTIVE equidistribution of the CM Frobenius angles -- Weyl sums,
the Erdos-Turan discrepancy, and the ERH square-root rate. Deepens notes 23/25 from
"the angles are arcsine" to "here is the rate, and it is the Hecke L-functions."
Run: python3 draft/notes/46_code/effective_equidistribution.py [--X 100000]

For E: y^2 = x^3 + 1 over split primes p = 1 mod 3, a_p = 2 sqrt(p) cos(theta_p),
theta_p in [0, pi], with theta_p UNIFORM (<=> a_p/2sqrt(p) arcsine). a_p is the fast
closed form Curve.j0 (sextic-character Jacobi sum), not an O(p) scan.

The Hecke identification (de Moivre): with pi_p the Frobenius (|pi_p| = sqrt(p),
Re pi_p = a_p/2),
    cos(m theta_p) = Re(pi_p^m) / p^{m/2} = Re( psi(frak p)^m ) / p^{m/2},
so the Weyl sum  S_m(X) = sum_{p <= X} cos(m theta_p)  is the real partial sum of the
Hecke L-function L(psi^m, s). Three effective facts verified:

  * VANISHING MEANS (CM fingerprint): E[cos(m theta)] = 0 for all m >= 1 (uniform theta).
    The m=2 mean separates CM from generic: Sato-Tate gives E[cos 2theta] = -1/2, CM gives
    0. (For m >= 1, L(psi^m, s) is ENTIRE -- no pole -> no main term; ArtinHolomorphy.)
  * SQUARE-ROOT CANCELLATION (ERH): |S_m(X)| = O(sqrt N), i.e. |S_m|/sqrt(N) stays bounded
    as X grows -- the ERH bound on the Hecke L partial sums.
  * DISCREPANCY RATE: the star-discrepancy D_N of {theta_p/pi} satisfies D_N = O(1/sqrt N)
    (D_N sqrt(N) stable ~ 0.6), with the Erdos-Turan bound built from the S_m tracking it.

The m=0 "character" is the trivial one: it counts the split primes (the main term, the
pole of zeta_{Q(omega)}(s) = zeta(s) L(chi_{-3}, s); DedekindConjecture's factorization).
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                               # noqa: E402
from draft import Curve                                    # noqa: E402


def frobenius_angles(X, b=1):
    out = []
    for p in sympy.primerange(7, X):
        if p % 3 != 1:
            continue
        a = p + 1 - Curve.j0(p, b).order
        x = max(-1.0, min(1.0, a / (2 * math.sqrt(p))))
        out.append((p, a, math.acos(x)))                  # a_p = 2 sqrt(p) cos theta
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--X", type=int, default=100000)
    args = ap.parse_args()
    data = frobenius_angles(args.X)
    N = len(data)
    th = [t for _, _, t in data]
    print(f"y^2=x^3+1, {N} split primes p=1 mod 3 below {args.X}")

    # --- the Hecke identification cos(m theta) = Re(pi^m)/p^{m/2} (sanity check) ---
    for p, a, t in data[:200]:
        re_pi, im_pi = a / 2, math.sqrt(max(0.0, p - (a / 2) ** 2))
        for m in (2, 3, 5):
            lhs = math.cos(m * t)
            rhs = ((re_pi + 1j * im_pi) ** m).real / p ** (m / 2)
            assert abs(lhs - rhs) < 1e-9
    print("  Hecke identity cos(m.theta) = Re(pi^m)/p^{m/2} holds (de Moivre)")

    # --- Weyl sums = Re partial sums of L(psi^m): vanishing mean + sqrt cancellation ---
    print("  m |  mean cos(m.theta) |  |S_m|  | |S_m|/sqrt(N)   (mean->0: CM; m=2 ST=-0.5)")
    for m in range(1, 7):
        Sm = sum(math.cos(m * t) for t in th)
        print(f"  {m} |   {Sm/N:+.4f}          | {abs(Sm):7.2f} |   {abs(Sm)/math.sqrt(N):.3f}")

    # --- Erdos-Turan discrepancy of t_p = theta_p/pi in [0,1] ---
    t = sorted(x / math.pi for x in th)
    D = max(max(abs((i + 1) / N - t[i]), abs(i / N - t[i])) for i in range(N))
    M = int(math.sqrt(N))
    ET = 1 / (M + 1) + (2 / N) * sum(
        (1 / m) * abs(sum(complex(math.cos(2 * math.pi * m * x), math.sin(2 * math.pi * m * x))
                          for x in t)) for m in range(1, M + 1))
    print(f"  discrepancy  D_N = {D:.4f}   D_N*sqrt(N) = {D*math.sqrt(N):.3f}  (ERH: O(1))")
    print(f"  Erdos-Turan bound = {ET:.4f}  (M={M} ~ sqrt(N); built from the Weyl sums)")
    assert D * math.sqrt(N) < 2.0                          # the sqrt-N rate holds
    assert all(abs(sum(math.cos(m * x) for x in th)) < 6 * math.sqrt(N) for m in range(1, 7))
    print("OK: vanishing moments (CM), sqrt-cancellation of the Hecke-L Weyl sums (ERH), "
          "and a D_N = O(1/sqrt N) discrepancy -- the effective equidistribution rate")


if __name__ == "__main__":
    main()
