"""Small numerical checks for the shared midpoint grid, separate from the cost audit."""
from __future__ import annotations

import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from math import erf, prod, sqrt
from pathlib import Path

if __package__:
    from .midpoint import Grid, weight
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from midpoint import Grid, weight

Pair = tuple[Fraction, Fraction]


def decimal(x: Fraction) -> Decimal:
    return Decimal(x.numerator)/Decimal(x.denominator)


def pi(digits: int) -> Decimal:
    def atan_inv(q: int) -> Decimal:
        factor = Decimal(1)/q
        result = Decimal(0)
        for i in range(digits+1):
            result += factor/(2*i+1)
            factor /= -(q*q)
        return result
    return 16*atan_inv(5)-4*atan_inv(239)


def check(pairs: tuple[Pair, ...], length: int, nodes: int) -> tuple[float, float]:
    """One fixed set of endpoints. Factor the finite grid exactly at fixed z."""
    grid = Grid(len(pairs), length, nodes, 0)
    with localcontext() as ctx:
        ctx.prec = nodes+32
        circle = pi(ctx.prec)
        total = Decimal(0)
        for j in range(1, nodes+1):
            offsets = [decimal(grid.offset(j, k-j//2)) for k in range(j)]
            term = decimal(weight(nodes, j))
            for x, y in pairs:
                X, Y = decimal(x), decimal(y)
                term *= sum((-circle*(Y+t)**2).exp()-(-circle*(X+t)**2).exp()
                            for t in offsets)*length/j
            total += term
        direct = prod((erf(sqrt(float(circle))*float(x))-erf(sqrt(float(circle))*float(y)))/2
                      for x, y in pairs)
        return float(total), direct


if __name__ == "__main__":
    example = ((Fraction(1, 3), Fraction(-2, 3)), (Fraction(-1), Fraction(-1, 2)))
    print("grids midpoint direct absolute_error")
    for size in (4, 8, 16, 32, 64):
        result, target = check(example, 6, size)
        print(size, result, target, abs(result-target))
