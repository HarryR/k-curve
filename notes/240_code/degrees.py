"""Exact degrees at S=infinity for note 240's two-digit toy aggregates."""
from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from math import isqrt
from typing import NamedTuple

if __package__:
    from .bounds import Query
    from .toy import Toy, models
else:
    if __name__ == "__main__":
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from bounds import Query
    from toy import Toy, models


@dataclass(frozen=True)
class Family:
    query: Query
    xi: tuple[int, int]

    @property
    def curve(self) -> Toy:
        return self.query.curve

    @property
    def slopes(self) -> tuple[int, int]:
        c = self.curve
        return (c.base[0]-self.xi[0]) % c.p, (c.target[0]-self.xi[1]) % c.p

    def __post_init__(self) -> None:
        p = self.curve.p
        if (self.curve.b == 1 or 0 in self.slopes or self.xi[0] == self.xi[1]
                or any(not 0 < x < p or pow(1+4*x, (p-1)//2, p) != 1 for x in self.xi)):
            raise ValueError("need distinct split nodal inputs and nonzero slopes")

    def denominator(self) -> tuple[int, int]:
        a, b = self.slopes
        cross = b-a if b != a else self.xi[1]-self.xi[0]
        return 8+int(a != b), (a*b)**2*cross % self.curve.p


def families(c: Toy, radix: int | None = None) -> Iterator[Family]:
    """Vary the second nodal abscissa only, independent of degree or target hit."""
    query = Query.for_model(c, radix)
    xs = (x for x in range(1, 1+2*c.p.bit_length()) if x not in (c.base[0], c.target[0])
          and pow(1+4*x, (c.p-1)//2, c.p) == 1)
    first = next(xs, None)
    for _ in range(2):
        second = next(xs, None)
        if first is None or second is None:
            raise ValueError("fixture nodal abscissa budget exhausted")
        yield Family(query, (first, second))


def highest(query: Query, energy: int) -> int | None:
    """Certify the largest index when the largest possible high digit works."""
    if not 0 <= energy <= query.max_energy:
        raise ValueError("outside two-digit fixture")
    high = isqrt(energy)
    low = isqrt(energy-high*high)
    if low*low+high*high == energy:
        return query.radix*high+low
    if 2*(high-1)**2 < energy:
        return None
    raise ValueError("cannot certify this sphere with the single square test")


def cap(n: int, m: int) -> int:
    """Upper S exponent of W_(n,m) on the two small ordinate branches."""
    return (5*n*n+5*m*m-6*n*m-4)//8


def top(family: Family, n: int, m: int) -> tuple[int, int]:
    """Drop and first coefficient. A double cancellation needs more precision."""
    p = family.curve.p
    a, b = family.slopes
    q = 1-family.curve.b
    j, r = divmod(n+m, 4)
    unit = pow(a, n, p)*pow(b, m, p)*pow(q, -j, p) % p
    theta = (-1 if j % 2 else 1)*pow(q, -j*(j-1)//2, p)*pow(unit, -j, p)
    drop = 0
    if not r and unit == 1:
        # After shifting by j periods the remaining theta starts with 1-Z.
        # Compute the first relative corrections at t = 1/S.
        u1 = family.xi[0]*pow(a, -1, p)+2-2*a
        u2 = family.xi[1]*pow(b, -1, p)+2-2*b
        period = 6+pow(family.curve.b-1, -1, p)
        theta *= j*period-n*u1-m*u2
        drop = 1
    elif not r:
        theta *= 1-unit
    sign = -1 if (n*n+m*m-n*m-1) % 2 else 1
    return drop, sign*theta*pow(a, n*(n-1)//2, p)*pow(b, m*(m-1)//2, p) % p


def leading(family: Family, n: int, m: int) -> int:
    """Coefficient at the cap, even when zero."""
    drop, coefficient = top(family, n, m)
    return 0 if drop else coefficient


class Result(NamedTuple):
    p: int
    b: int
    order: int
    trace: int
    xi1: int
    xi2: int
    energy: int
    deg_D: int
    clearing: int
    drop: int
    growth: int
    K_actual: int
    leading_coefficient: int
    K_sufficient: int


def degree(family: Family, energy: int) -> Result | None:
    i = highest(family.query, energy)
    if i is None:
        return None  # empty sphere, zero polynomial
    c = family.curve
    p, m = c.p, c.order
    den, lc = family.denominator()
    power = family.query.clearing_power
    growth = cap(m*i, -m)+cap(m*i+2, -m)-cap(i, -1)
    base = leading(family, i, -1)
    left_drop, left = top(family, m*i, -m)
    right_drop, right = top(family, m*i+2, -m)
    drop = left_drop+right_drop
    numerator = left*right % p
    if not base or not numerator or drop > 1:
        raise ArithmeticError(f"leading term inconclusive at {family}, J={energy}")
    growth -= drop
    coefficient = pow(lc, power, p)*numerator*pow(base, -1, p) % p
    return Result(p, c.b, m, p+1-m, *family.xi, energy, den, den*power, drop, growth,
                  den*power+growth, coefficient, family.query.cutoff)


def cancellation_case() -> Family:
    """Additional regression case outside the two preselected families."""
    return Family(Query.for_model(next(models())), (1, 128))


def results() -> Iterator[Result]:
    for c in models():
        for family in families(c):
            for energy in range(family.query.max_energy+1):
                row = degree(family, energy)
                if row is not None:
                    yield row


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cancellation", action="store_true", help="extra deformation at J=5")
    parser.add_argument("--csv", action="store_true", help="all nonempty spheres")
    args = parser.parse_args()
    if args.cancellation:
        print(degree(cancellation_case(), 5))
    elif args.csv:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(Result._fields)
        writer.writerows(results())
    else:
        print("J=5    p   b    M    xi   deg D   clearing     growth   K_actual   leading")
        for r in results():
            if r.energy == 5:
                print(f"    {r.p:4} {r.b:3} {r.order:4} {r.xi1:3},{r.xi2:<2} {r.deg_D:5}"
                      f" {r.clearing:11} {r.growth:10} {r.K_actual:10} {r.leading_coefficient:8}")


if __name__ == "__main__":
    main()
