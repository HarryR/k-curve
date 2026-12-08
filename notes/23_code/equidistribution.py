"""Note 23: CM Frobenius angles equidistribute ARCSINE (uniform on the circle),
the hallmark that L(E, s) is the CM Hecke Grössencharacter L of Q(omega).

For y^2 = x^3 + 1 over primes p = 1 mod 3, a_p = p + 1 - #E = 2 sqrt(p) cos(theta_p).
CM => theta_p uniform on the circle => x = a_p/(2 sqrt p) is arcsine distributed
(density 1/(pi sqrt(1-x^2)), peaked at +-1), NOT the Sato-Tate semicircle.

Run:  python3 draft/notes/23_code/equidistribution.py [--bmax 20000]
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                               # noqa: E402
from draft import Curve                                    # noqa: E402


def frobenius_x(bmax: int, b: int = 1) -> list[float]:
    xs = []
    for p in sympy.primerange(7, bmax):
        if p % 3 != 1:
            continue
        try:
            E = Curve.j0(p, b)
        except Exception:
            continue
        a = p + 1 - E.order
        xs.append(a / (2 * math.sqrt(p)))
    return sorted(xs)


def F_arcsine(x: float) -> float:
    return 0.5 + math.asin(x) / math.pi


def F_semicircle(x: float) -> float:
    return 0.5 + (x * math.sqrt(1 - x * x) + math.asin(x)) / math.pi


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bmax", type=int, default=20000)
    ap.add_argument("--b", type=int, default=1)
    a = ap.parse_args()
    xs = frobenius_x(a.bmax, a.b)
    n = len(xs)

    def emp(x: float) -> float:
        return sum(1 for v in xs if v <= x) / n

    grid = [i / 50 for i in range(-49, 50)]
    ks_arc = max(abs(emp(x) - F_arcsine(x)) for x in grid)
    ks_semi = max(abs(emp(x) - F_semicircle(x)) for x in grid)
    print(f"y^2=x^3+{a.b}, {n} primes p=1 mod 3 below {a.bmax}")
    print(f"  mean|x| = {sum(abs(v) for v in xs)/n:.3f}  "
          f"(arcsine 2/pi={2/math.pi:.3f}, semicircle 8/3pi={8/(3*math.pi):.3f})")
    print(f"  KS to arcsine    = {ks_arc:.3f}")
    print(f"  KS to semicircle = {ks_semi:.3f}")
    verdict = "ARCSINE (CM Hecke L)" if ks_arc < ks_semi else "semicircle (non-CM)"
    print(f"  => {verdict}")
    assert ks_arc < ks_semi and ks_arc < 0.05       # CM signature


if __name__ == "__main__":
    main()
