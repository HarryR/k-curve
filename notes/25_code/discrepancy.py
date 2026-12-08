"""Note 25 (B): the ERH-effective layer.

The arcsine law for a_p/(2 sqrt p) (note 23, CM Hecke equidistribution) has a
discrepancy D(X) = sup_x |empirical_CDF(x) - arcsine_CDF(x)| that decays at the
square-root-cancellation rate: D(X) ~ C / sqrt(#primes). That is exactly what GRH/ERH
for the Hecke L(psi, s) supplies (the explicit formula gives O(sqrt X)-type error). At
this scale it is indistinguishable from 1/sqrt(N) sampling noise; ERH's content is the
*provable* effective uniformity for all X.

Run:  python3 draft/notes/25_code/discrepancy.py
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                               # noqa: E402
from draft import Curve                                    # noqa: E402


def F_arcsine(x: float) -> float:
    return 0.5 + math.asin(max(-1.0, min(1.0, x))) / math.pi


def discrepancy(bound: int, b: int = 1) -> tuple[int, float]:
    xs = sorted((p + 1 - Curve.j0(p, b).order) / (2 * math.sqrt(p))
                for p in sympy.primerange(7, bound) if p % 6 == 1)
    n = len(xs)
    grid = [i / 100 for i in range(-99, 100)]

    def emp(x: float) -> float:
        return sum(1 for v in xs if v <= x) / n

    return n, max(abs(emp(x) - F_arcsine(x)) for x in grid)


def main() -> None:
    print(f"{'bound':>7} {'#primes':>8} {'D(X)':>8} {'D*sqrt(N)':>10}")
    scaled = []
    for bd in (2000, 8000, 20000, 40000):
        n, d = discrepancy(bd)
        scaled.append(d * math.sqrt(n))
        print(f"{bd:>7} {n:>8} {d:>8.4f} {d * math.sqrt(n):>10.3f}")
    # D(X)*sqrt(N) stays bounded => D(X) ~ C/sqrt(N), the sqrt-cancellation rate
    assert max(scaled) < 1.0
    print("D(X) ~ C/sqrt(#primes): the ERH square-root-cancellation rate")


if __name__ == "__main__":
    main()
