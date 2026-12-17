"""Count formal Laurent modes and scalar-dependent slopes in the mixed CM plans."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from fractions import Fraction
from math import prod
from pathlib import Path
from typing import Iterator, NamedTuple

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from laurent import shifted_count, support, theta_count

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"245_code"))
from folding import simplify
from blocks import Trial, mixed_plan, models
from manuscript import Factor, Sphere, digits
from nets import Vector


def rank(vectors: list[Vector]) -> int:
    basis: dict[int, list[Fraction]] = {}
    for vector in vectors:
        v = list(map(Fraction, vector))
        for i in sorted(basis):
            if v[i]:
                v = [a-v[i]*b for a, b in zip(v, basis[i], strict=True)]
        pivot = next((i for i, a in enumerate(v) if a), None)
        if pivot is not None:
            basis[pivot] = [a/v[pivot] for a in v]
    return len(basis)


def vector(f: Factor, slopes: bool) -> Vector:
    return tuple(x for row in f.rows for x in row[int(slopes):])


def degree_zero(sphere: Sphere, shifts: Vector, factors: tuple[Factor, ...]) -> int:
    """Certificate of distinct quotient monomials in the grade-zero part."""
    if sphere.width < 1:
        raise ValueError("at least one free scalar digit required")
    c = digits(sphere.center, sphere.params.B)
    quotient = []
    for f in factors:
        # Undo the first-row column shift for the intercept and first slope.
        a, s = (f.rows[0][k]+sum(row[k]*h for row, h in zip(f.rows, shifts, strict=True))
                for k in (0, 1))
        offset = a-(c[0] if c else 0)*s
        if f.multiplier is not None:
            if offset:
                raise ArithmeticError("nonzero quotient grade")
            quotient.append(f)
        elif offset <= 0:
            raise ArithmeticError("ordinary grade must be positive")
    if rank([tuple(row[1] for row in f.rows) for f in quotient]) != len(quotient):
        raise ArithmeticError("dependent quotient directions")
    return prod(f.multiplier for f in quotient if f.multiplier is not None)


class Counts(NamedTuple):
    affine: int
    slopes: int


def box(factors: tuple[Factor, ...], squares: Vector, cutoff: int) -> Counts:
    """Exact rectangular counts for independent rows or one aligned theta/quotient."""
    columns = [vector(f, True) for f in factors]
    if rank([vector(f, False) for f in factors]) != len(factors):
        raise ValueError("dependent affine indices outside the two-axis comparison")
    widths = [(theta_count(cutoff, i in squares) if f.multiplier is None
               else support(f.multiplier, cutoff).count) for i, f in enumerate(factors)]
    affine = prod(widths)
    r = rank(columns)
    if r == len(factors):
        return Counts(affine, affine)
    if r == len(factors)-1:
        for j, f in enumerate(factors):
            b = f.multiplier
            if b is None:
                continue
            for i, a in enumerate(factors):
                if a.multiplier is not None:
                    continue
                if any(columns[i] == tuple(sign*b*v for v in columns[j]) for sign in (-1, 1)):
                    rest = affine//(widths[i]*widths[j])
                    return Counts(affine, rest*shifted_count(b, cutoff, widths[i]))
    raise ValueError("unclassified dependency among scalar slopes")


def rows(center: int, width: int, energy: int, depth: int) -> Iterator[dict[str, int | str]]:
    if depth < 1 or width < 1:
        raise ValueError("positive depth and width required")
    for c in models():
        plan = mixed_plan(Trial(c, center, width, energy, levels=depth))
        shifts = tuple(col.shift for col in plan.basis)
        certificates = [degree_zero(plan.sphere, shifts, t.factors) for t in plan.terms]
        if 27*max(certificates)**2 < c.order:
            raise ArithmeticError("missing large link")
        for i, term in enumerate(plan.terms):
            _, slim, squares = simplify(plan, term)
            fs = slim.factors
            K = term.bounds.cutoff
            low = box(fs, squares, K//len(fs))
            high = box(fs, squares, K)
            bs = [f.multiplier for f in fs if f.multiplier is not None]
            yield dict(p=c.p, curve_b=c.b, order=c.order, term=i, K=K,
                       multipliers="/".join(map(str, bs)),
                       quotient_slots="/".join(str(support(b, K).count) for b in bs),
                       grade_zero=certificates[i], affine_rank=rank([vector(f, False) for f in fs]),
                       slope_rank=rank([vector(f, True) for f in fs]),
                       affine_low=low.affine, affine_high=high.affine,
                       slope_low=low.slopes, slope_high=high.slopes)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", type=int, nargs=3, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    records = rows(*args.sphere, args.levels)
    first = next(records)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(first), lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(records)
