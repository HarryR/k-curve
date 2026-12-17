"""Upper degrees on a short Weierstrass pencil with fixed abscissas."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from dataclasses import replace
from math import isqrt
from pathlib import Path
from typing import Iterator, NamedTuple

NOTES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NOTES/"246_code"))
from measure import Trial, mixed_plan, models
from laurent import support
from manuscript import Factor, Term, Transformed
from nets import Vector


def weight(v: Vector) -> int:
    """Weight of W_v after clearing only the same-sign column differences."""
    return (sum(map(abs, v))**2+sum(x*x for x in v))//2-1


def norm_caps(factor: Factor, energy: int) -> tuple[int, int]:
    """Bounds on ||v||_1 and ||v||_2^2 without visiting any digit tuples."""
    rows = factor.rows
    a, *cols = zip(*rows, strict=True)
    one = sum(map(abs, a))+isqrt(energy*sum(sum(map(abs, col))**2 for col in cols))
    box = [abs(c)+isqrt(energy*sum(v*v for v in tail)) for c, *tail in rows]
    def dot(u: Vector, v: Vector) -> int:
        return sum(x*y for x, y in zip(u, v, strict=True))
    radius = max((sum(abs(dot(u, v)) for v in cols) for u in cols), default=0)
    two = dot(a, a)+isqrt(4*energy*sum(dot(a, c)**2 for c in cols))+energy*radius
    return min(one, sum(box)), min(two, sum(x*x for x in box))


def factor_weight(factor: Factor, energy: int) -> int:
    one, two = norm_caps(factor, energy)
    bound = (one*one+two)//2
    if factor.multiplier is None:
        return max(0, bound-1)
    return factor.change_power*bound


def degree(term: Term, energy: int) -> int:
    # Reduce products of ordinates before rounding the total weight.
    return sum(factor_weight(f, energy) for f in term.factors)//4


def revised(plan: Transformed) -> Transformed:
    """The common clearing polynomial is one. Keep b <= sqrt(K) for Section 6."""
    def adjust(term: Term) -> Term:
        floor = max((f.multiplier or 1)**2 for f in term.factors)
        K = max(degree(term, plan.sphere.energy), floor)
        return replace(term, bounds=term.bounds._replace(clearing=0, cutoff=K))
    return replace(plan, terms=tuple(adjust(t) for t in plan.terms))


class Pencil(NamedTuple):
    gamma: int
    node: int
    extension: int


def pencil(plan: Transformed) -> Pencil:
    """At most two forbidden nodes per column, plus the discriminant test."""
    c = plan.sphere.curve
    p = c.p
    xs = [col.point[0] for col in plan.basis]
    if len(set(xs)) != len(xs) or p <= 3:
        raise ValueError("distinct abscissas in characteristic > 3 required")
    for gamma in range(1, min((p-1)//2, 2*len(xs)+4)+1):
        d = gamma**2*pow(12, -1, p) % p
        if (c.b+d**3) % p == 0 or d in xs or (-2*d) % p in xs:
            continue
        split = all(pow((x+2*d) % p, (p-1)//2, p) == 1 for x in xs)
        return Pencil(gamma, d, 1 if split else 2)
    raise ValueError("not enough nodal choices in this field")


class Record(NamedTuple):
    p: int
    curve_b: int
    link: int
    gamma: int
    node: int
    extension: int
    old_K: int
    degree_cap: int
    K: int
    old_modes: int
    modes: int


def rows(center: int, width: int, energy: int, levels: int) -> Iterator[Record]:
    if levels < 1:
        raise ValueError("positive depth required")
    for c in models():
        plan = mixed_plan(Trial(c, center, width, energy, levels=levels))
        chart = pencil(plan)
        for i, (before, after) in enumerate(zip(plan.terms, revised(plan).terms, strict=True)):
            old, new = before.bounds.cutoff, after.bounds.cutoff
            bs = [f.multiplier for f in before.factors if f.multiplier is not None]
            # Individual quotient supports, never their Cartesian product.
            yield Record(c.p, c.b, i, *chart, old, degree(before, energy), new,
                         sum(support(b, old).count for b in bs),
                         sum(support(b, new).count for b in bs))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(Record._fields)
    writer.writerows(rows(*args.sphere, args.levels))
