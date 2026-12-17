"""Leading term of each quotient mode after the Ward-weighted formal sphere sum."""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Iterator, NamedTuple

NOTES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NOTES/"246_code"))
from laurent import support
from measure import Trial, mixed_plan, models
from manuscript import Term, Transformed
from nets import Vector


class Certificate(NamedTuple):
    p: int
    b: int
    link: int
    multiplier: int
    intercept: int
    scale: int
    degree: int
    slots: int


def certify(plan: Transformed, index: int, term: Term) -> Certificate:
    sphere = plan.sphere
    if (sphere.center, sphere.width, sphere.energy) != (0, 2, 5):
        raise ValueError("certificate for the note 246 sphere only")
    quotient, = (f for f in term.factors if f.multiplier is not None)
    keys = [col.key for col in plan.basis]
    # T is the target unit on the axis actually used by this quotient.
    target, = (i for i, key in enumerate(keys)
               if key[0] % 2 and quotient.rows[i][0] == -1)
    axis, place = keys[target]
    if place != 0:
        raise ValueError("expected the first radix place")
    left, right = (keys.index((axis-1, i)) for i in range(2))

    def limit_power(values: Vector) -> Vector:
        exponents = list(values)
        exponents[target] -= values[left]+values[right]
        exponents[left] = exponents[right] = 0
        return tuple(exponents)

    normal = (2, 1)
    witness = tuple(-v for v in normal)
    if sum(v*v for v in normal) != sphere.energy or not plan.external(term, witness):
        raise ArithmeticError("invalid leading digit or zero external multiplier")
    order = [0]*(1+sphere.width)
    for f in term.factors:
        q, *slopes = f.rows[target]
        if any(slopes):
            raise ArithmeticError("target row must be constant")
        for j in range(len(order)):
            order[j] -= f.change_power*q*(2*f.rows[left][j]+f.rows[right][j])
        power = limit_power(f.index(witness))
        if f is quotient:
            if power[target] != 2 or sum(map(abs, power)) != 2:
                raise ArithmeticError("quotient character does not reduce to T^2")
        elif not any(power):
            raise ArithmeticError("ordinary theta vanishes in the leading coefficient")
    intercept, a, c = order
    if a != 2*c or c <= 0:
        raise ArithmeticError("linear functional does not expose the chosen digit")
    b = quotient.multiplier
    assert b is not None
    slots = support(b, term.bounds.cutoff).count
    return Certificate(sphere.curve.p, sphere.curve.b, index, b, intercept, c,
                       intercept-sphere.energy*c, slots)


def certificates(depth: int) -> Iterator[Certificate]:
    for curve in models():
        plan = mixed_plan(Trial(curve, 0, 2, 5, levels=depth))
        for i, term in enumerate(plan.terms):
            if any(f.multiplier is not None for f in term.factors):
                yield certify(plan, i, term)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, required=True)
    data = list(certificates(parser.parse_args().levels))
    print(",".join(Certificate._fields))
    for row in data:
        print(*row, sep=",")
    print(f"{len(data)} links, {sum(r.multiplier for r in data)} constant-degree modes, "
          f"{sum(r.slots for r in data)} through the link cutoffs", file=sys.stderr)
