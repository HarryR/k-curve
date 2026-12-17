"""Section 3 only. Two-direction Ward telescoping on note 240's toy models."""
from __future__ import annotations

import sys
from collections import Counter
from itertools import accumulate
from math import isqrt, prod
from pathlib import Path
from typing import NamedTuple

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "240_code"))
from manuscript import Parameters, chain, digits
from nets import FixedNet, Vector
from toy import Point, Toy, add, models, multiple, require


class CM(NamedTuple):
    beta: int
    a: int
    b: int

    def turn(self, p: int, point: Point) -> Point:
        return self.beta*point[0] % p, point[1]


def annihilator(c: Toy) -> CM:
    """Use the trace and tangent action to orient pi-1, then verify the kernel."""
    p, r = c.p, c.order
    beta = pow(c.b, (p-1)//3, p)
    require(beta != 1 and pow(beta, 3, p) == 1, c)
    trace = p+1-r
    size = isqrt((4*p-trace**2)//3)
    require(3*size**2 == 4*p-trace**2, c)
    for b in (size, -size):
        a = (trace+b)//2-1
        if (a+b*beta+1) % p:
            continue
        cm = CM(beta, a, b)
        require(a*a-a*b+b*b == r, cm)
        require(add(p, multiple(p, c.base, a),
                    multiple(p, cm.turn(p, c.base), b)) is None, cm)
        return cm
    raise ValueError("no matching Frobenius orientation")


class FourNet(FixedNet):
    """Two disjoint CM orbits ensure the parity pivot in FixedNet is safe."""

    def __init__(self, c: Toy, q: Point, cm: CM) -> None:
        super().__init__(c, True)
        self.points = (c.base, q, cm.turn(c.p, c.base), cm.turn(c.p, q))
        if len({x for x, _ in self.points}) != len(self.points):
            raise ValueError("coincident abscissae in the four input columns")


class Step(NamedTuple):
    axis: int
    sign: int
    odd: int
    place: int

    @property
    def depth(self) -> int:
        return self.place+int(self.odd > 1)


def path(cm: CM, Y: int) -> tuple[Step, ...]:
    result = []
    for axis, coefficient in enumerate((cm.a, cm.b)):
        for j, digit in enumerate(digits(abs(coefficient), Y)):
            if digit:
                for odd in ((digit,) if digit % 2 else (digit-1, 1)):
                    result.append(Step(axis, 1 if coefficient > 0 else -1, odd, j))
    return tuple(result)


def gate(net: FourNet, cm: CM, steps: tuple[Step, ...], Y: int, i: int,
         *, omit_phase: bool = False) -> int:
    """One fixed index. No walk over scalar classes, no cancellation at a zero."""
    p = net.p
    v, w = (i, -1, 0, 0), (0, 0, i, -1)
    phase = pow(cm.beta**2, i*i+i, p)
    require(net(w) == phase*net(v) % p, i)

    def plus(x: Vector, y: Vector) -> Vector:
        return tuple(a+b for a, b in zip(x, y, strict=True))

    def shift(x: Vector, count: int) -> Vector:
        return (x[0]+count, *x[1:])

    changes = [tuple(s.sign*s.odd*Y**s.place*x for x in (v, w)[s.axis])
               for s in steps]
    ends = tuple(accumulate(changes, plus, initial=(0, 0, 0, 0)))
    z = ends[-1]
    require(z == (cm.a*i, -cm.a, cm.b*i, -cm.b), z)
    squares = [net(shift(x, 1))**2 % p for x in ends]
    total = 0
    for j, s in enumerate(steps):
        direction = (v, w)[s.axis]
        factor = s.sign
        if s.axis and not omit_phase:
            factor *= phase
        for _ in range(s.place):
            factor = factor*net.quotient(Y, direction) % p
            direction = tuple(Y*x for x in direction)
        if s.odd != 1:
            factor = factor*net.quotient(s.odd, direction) % p
        middle = net(shift(plus(ends[j], ends[j+1]), 2))
        total += factor*middle*prod(squares[:j])*prod(squares[j+2:])
    value = total % p
    if not omit_phase:
        require(net(z) == 0, z)
        if net(v):
            require(value == 0, (i, value))
        else:
            # At a hit x(T)/x((pi-1)T) tends to 1. Check the squared limit.
            def X(t: Vector) -> int:
                return -net(shift(t, 1))*net(shift(t, -1)) % p
            other = net(shift(z, 2))*prod(squares[1:-1]) % p
            require(value != 0 and (value**2*X(v)-X(z)*other**2) % p == 0,
                    (i, value, other))
    return value


def experiment(c: Toy) -> Counter[str]:
    cm = annihilator(c)
    Y = Parameters.for_curve(c).Y
    steps = path(cm, Y)
    counts: Counter[str] = Counter()
    counts["links"] = len(steps)
    counts["depth"] = max(s.depth for s in steps)
    counts["integer_depth"] = max(s.place+int(s.odd > 1) for s in chain(c))
    p = c.p
    # Two fixtures constructed by affine doubling, including a nontrivial hit phase.
    double = add(p, c.base, c.base)
    fourth = add(p, double, double)
    if double is None or fourth is None:
        raise ArithmeticError("unexpected torsion")
    # A smaller shell radix deliberately exercises multi-level quotient composition.
    smaller = (isqrt(Y-1)//2)**2 + 1
    if smaller <= 1 or smaller % 2 == 0:
        raise ValueError("no smaller odd test radix")
    stress = path(cm, smaller)
    counts["stress_depth"] = max(s.depth for s in stress)
    for q in (c.target, double, fourth):
        net = FourNet(c, q, cm)
        for i in (-1, 0, 1, 2, -2, 4, Y):
            hit = multiple(p, c.base, i) == q
            value = gate(net, cm, steps, Y, i)
            require(bool(value) == hit, (c, q, i))
            counts["hit" if hit else "miss"] += 1
            wrong = gate(net, cm, steps, Y, i, omit_phase=True)
            counts["false_hits_without_phase"] += int(bool(wrong) and not hit)
            for walk in (stress, stress[::-1]):
                require(bool(gate(net, cm, walk, smaller, i)) == hit, (c, q, i))
                counts["stress_checks"] += 1
    return counts


if __name__ == "__main__":
    totals: Counter[str] = Counter()
    for curve in models():
        params = annihilator(curve)
        result = experiment(curve)
        totals.update(result)
        print(curve.p, curve.b, params, dict(result))
    print("totals", dict(totals))
