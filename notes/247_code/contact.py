"""Radix-column contact at the nodal end, over a product of finite fields."""
from __future__ import annotations

from functools import lru_cache
from math import gcd
from typing import NamedTuple

from sympy import Poly
from torus import Algebra, Element, U, polynomial, roots


@lru_cache(maxsize=None)
def admissible(p: int, m: int, order: int) -> Poly:
    """Remove self-inverse parameters and coincident abscissas before any test."""
    if order not in (p-1, p+1) or m <= 1:
        raise ValueError("expected a split or norm-one torus and multiplier > 1")
    f = Poly(U**order-1, U, modulus=p)
    for k in (2, 2*m, m-1, m+1):
        f = f.exquo(f.gcd(Poly(U**gcd(k, order)-1, U, modulus=p)))
    return f.monic()


class Column(NamedTuple):
    xi: Element
    derivative: Element
    correction: Element

    def second(self, scaled_x: Element, scaled_b: Element, p: int) -> Element:
        """D times the t^2 coefficient of log(U(t)/u). Only 2 is inverted."""
        x, D, C = self
        inv = x.inverse()
        f = C-scaled_x
        linear = f*D.inverse()
        s2 = 307-scaled_b
        return ((scaled_x+x)*s2-(59**2+2*8400)*x-1690+118*(f+inv)
                -pow(2, -1, p)*x*(1+6*x)*linear**2+f*inv**2-9*inv-2*inv**2)


def column(u: Element) -> Column:
    inv = (1-u).inverse()
    x = u*inv**2
    D = x*(1+u)*inv
    return Column(x, D, 119*x+10-x.inverse())


class Pair(NamedTuple):
    first: Column
    second: Column
    ratio: Element


def pair(f: Poly, m: int, order: int) -> Pair:
    u = Algebra(f).generator
    a, b = column(u), column(u**(m % order))
    return Pair(a, b, m*b.derivative*a.derivative.inverse())


class Contact(NamedTuple):
    allowed: int
    rotations: tuple[Poly, ...]
    nonsquares: tuple[Poly, ...]
    no_scale: Poly
    any_scale: Poly
    zero_scale: Poly
    second: Poly
    scale: Poly


def contact(p: int, b: int, x: int, y: int, m: int, order: int, beta: int) -> Contact:
    """Solve the first-order scale equation and test the second at its roots."""
    f = admissible(p, m, order)
    if f.degree() == 0:
        return Contact(0, (f,)*3, (f,)*3, f, f, f, f, f)
    a, z, ratio = pair(f, m, order)
    A, B = z.correction-ratio*a.correction, ratio*x-y
    singular = roots(B)
    free = singular.gcd(polynomial(A))
    impossible = singular.exquo(free)
    zero = roots(A).exquo(free)
    def orbit(d: int) -> tuple[Poly, ...]:
        return tuple(roots(A+B*(d*pow(beta, j, p) % p)) for j in range(3))
    turns, twists = orbit(1), orbit(b)
    live = f.exquo(singular*zero)
    if live.degree() == 0:
        raise ValueError("no unique nonzero scales")
    if live != f:
        a, z, ratio = pair(live, m, order)
        A, B = z.correction-ratio*a.correction, ratio*x-y
    scale = -A*B.inverse()
    # Inversion of u leaves the scale fixed. On the nonsplit torus this is Frobenius.
    twist_b = b*scale**3
    residual = z.second(scale*y, twist_b, p)-ratio*a.second(scale*x, twist_b, p)
    return Contact(f.degree(), turns, twists, impossible, free, zero,
                   roots(residual), polynomial(scale))
