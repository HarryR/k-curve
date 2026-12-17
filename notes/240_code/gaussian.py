"""Centered one-dimensional Gaussian recursion for the identities in note 240."""
from __future__ import annotations

from cmath import exp as cexp
from fractions import Fraction as F
from math import exp, floor, lcm, pi, sqrt, tau
from typing import NamedTuple

DAMPING = F(1, 3)
PARITIES = range(4)


def phase(turns: float) -> complex:
    return cexp(1j*tau*(turns % 1))


class Minimum(NamedTuple):
    distance: F
    phase_sum: complex
    ties: int


def minimum(b: F, shear: F, x: F, y: F, f: F, g: F) -> Minimum:
    """Closest points in (x,y) + {(u,k-shear*u)} in diag(b,1/b)."""
    # The nearest integer in each direction gives distance <= (b+1/b)/4.
    # Here b >= 2/3 so any minimizer has |x+u| < 1.
    if b < F(2, 3):
        raise ValueError("outside the test's metric range")
    best: F | None = None
    value = 0j
    ties = 0
    for u in (floor(-x), floor(-x)+1):
        v = y-shear*u
        for k in (floor(-v), floor(-v)+1):
            X, Y = x+u, v+k
            d = b*X*X + Y*Y/b
            if best is None or d < best:
                best, value, ties = d, 0j, 0
            if d == best:
                value += phase(float(f*X+g*Y))
                ties += 1
    assert best is not None
    return Minimum(best, value, ties)


def linear(b: F, shear: F, x: F, y: F, f: F, g: F) -> complex:
    """Appendix A normalized doubling for the two-dimensional Poisson sum."""
    def translates(h: F, k: F) -> list[Minimum]:
        return [minimum(b, shear, h+F(i & 1, 2),
                        k+F(i >> 1, 2)-shear*F(i & 1, 2), f, g) for i in PARITIES]

    cells = translates(F(0), F(0)) + translates(x, y)
    # A common denominator for squared lengths bounds the first positive gap.
    q = lcm(2*shear.denominator, x.denominator, y.denominator)
    gap_inverse = q*q*b.denominator*b.numerator
    depth = (16*gap_inverse).bit_length()
    gaps = [[float(cells[i ^ j].distance + cells[j].distance - cell.distance)
             for j in PARITIES] for i, cell in enumerate(cells)]
    if any(min(row) < 0 for row in gaps):
        raise ArithmeticError("negative doubling gap")
    masses = [float(cell.ties) for cell in cells]
    values = [cell.phase_sum for cell in cells]
    for level in reversed(range(depth)):
        next_masses: list[float] = []
        next_values: list[complex] = []
        scale = -tau*(1 << level)
        for i, row in enumerate(gaps):
            square, mixed = 0.0, 0j
            for j, gap in enumerate(row):
                w = exp(scale*gap)
                square += w*masses[i ^ j]*masses[j]
                mixed += w*values[i ^ j]*values[j]
            mass = sqrt(square)
            next_masses.append(mass)
            next_values.append(mixed/mass)
        masses, values = next_masses, next_values
    return exp(-pi*float(cells[4].distance))*values[4]


def column(a: F, c: F, l: F, e: int) -> complex:
    """Gram entry child[e] times conjugate(child[0]), via Poisson summation."""
    b, shear = 2*a, 4*c
    shift = F(-e, 2)
    out = 0j
    for rho in (0, 1):
        f = 2*c*e + F(rho, 2)
        g = f + 2*l
        prefactor = phase(float(c*e*e + l*e + f*shift))
        out += prefactor*linear(b, shear, -shift, -g, f, -shift)
    return out/(2*sqrt(float(b)))


def theta(a: F, c: F, l: F) -> complex:
    """Centered 1D quadratic phase. Only the even child recurses."""
    if a < DAMPING:
        raise ValueError("even pivot bound requires a >= 1/3")
    if a >= 16:
        return 1+0j  # both tails together below 4e-22
    if l > F(1, 2):
        return theta(a, c, 1-l)
    if c > F(1, 2):
        return theta(a, 1-c, l).conjugate()
    even = theta(4*a, 4*c % 1, 2*l % 1)
    return (column(a, c, l, 0)+column(a, c, l, 1))/even.conjugate()
