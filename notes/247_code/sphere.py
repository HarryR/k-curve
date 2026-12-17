"""Bare Laurent character on the two-digit toy sphere, before Ward prefactors."""
from __future__ import annotations

import sys
from functools import lru_cache
from math import isqrt
from pathlib import Path
from typing import Iterator

from sympy import Expr, Poly, Symbol, factor, symbols

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import Row, Trial, models, multiple, save
from contact import admissible
from deformation import Series, family
from torus import Algebra, Element, polynomial, roots


def projected_weights(energy: int, order: int) -> Expr:
    """Independent formal coefficients for each digit pair in the zero-mode test."""
    if energy < 0 or order < 1:
        raise ValueError("invalid energy or order")
    radius = isqrt(energy)
    t = Symbol("t")
    digits = range(-radius, radius+1)
    left = sum(order*Symbol(f"a_{i}")*t**(i*i) for i in digits if i % order == 0)
    right = sum(Symbol(f"b_{j}")*t**(j*j) for j in digits)
    return Poly((left*right).expand(), t).nth(energy)


def sphere_polynomial(energy: int) -> Poly:
    """Extract a coefficient of a product of univariate energy series by SymPy."""
    x, y, t = symbols("X Y t")
    def axis(z: Symbol) -> Expr:
        a, b, out = 2, z, 1
        k = 1
        while k*k <= energy:
            out += b*t**(k*k)
            a, b = b, z*b-a
            k += 1
        return out
    return Poly((axis(x)*axis(y)).expand().coeff(t, energy), x, y)


def tangent(p: int, trace: int, endpoint: int) -> int:
    inv = trace-2
    xi = pow(inv, -1, p)
    return -inv**2*(119*xi+10-inv-endpoint) % p


@lru_cache(maxsize=None)
def chart(p: int, b: int) -> tuple[Series, Series, Series]:
    return family(p, b)


def moving_trace(p: int, b: int, trace: int, endpoint: int, depth: int) -> Series:
    """Recover U+U^-1 directly from the Tate X series by fixed-point iteration."""
    s, gamma, r = chart(p, b)
    xi = pow(trace-2, -1, p)
    target = (xi+(endpoint-xi)*s-r)*gamma**-2
    if not 0 < depth < len(s.a):
        raise ValueError("depth exceeds the inherited series precision")
    z = Series(p, [trace])
    for _ in range(depth):
        tail = Series(p, [])
        prev, current = Series(p, [2]), z
        for k in range(1, depth+1):
            for n in range(k, depth+1, k):
                tail += k*(current-2).shift(n)
            prev, current = current, z*current-prev
        z = 2+(target-tail).inverse()
    if z.a[1] != tangent(p, trace, endpoint):
        raise ArithmeticError("trace derivative")
    return z


def traces(g: Poly, m: int) -> tuple[int, int]:
    def ground(a: Element) -> int:
        z = polynomial(a)
        if z.degree() > 0:
            raise ArithmeticError("nonrational trace")
        return int(z.nth(0)) % a.ext.p
    u = Algebra(g).generator
    v = u**m
    return ground(u+u.inverse()), ground(v+v.inverse())


def rows() -> Iterator[Row]:
    energy = 5
    sphere = sphere_polynomial(energy)
    x, y = sphere.gens
    if factor(sphere.as_expr()) != (x+y)*(x*y-2):
        raise ArithmeticError("unexpected sphere polynomial")
    for c in models():
        p = c.p
        m = Trial(c, 0, 2, energy).params.B
        point = multiple(p, c.base, m)
        if point is None:
            raise ArithmeticError("infinite endpoint")
        for n in (p-1, p+1):
            f = admissible(p, m, n)
            u = Algebra(f).generator
            v = u**(m % n)
            left, right = u+u.inverse(), v+v.inverse()
            tests = (roots(left+right), roots(left*right-2))
            if tests[0].gcd(tests[1]).degree():
                raise ArithmeticError("double zero must be handled separately")
            for label, zeros in zip(("sum", "product"), tests, strict=True):
                hits = sorted({traces(g, m) for g, _ in zeros.factor_list()[1]})
                if len(hits)*2 != zeros.degree():
                    raise ArithmeticError("incomplete trace pairs")
                for a, b in hits:
                    def linear(d: int) -> int:
                        A = tangent(p, a, d*c.base[0])
                        B = tangent(p, b, d*point[0])
                        return (A+B if label == "sum" else A*b+B*a) % p

                    slope = (linear(1)-linear(0)) % p
                    if not slope and not linear(0):
                        raise ArithmeticError("need higher-order scale equation")
                    d = -linear(0)*pow(slope, -1, p) % p if slope else 0
                    scale = d or 1
                    twist = c.b*scale**3 % p
                    depth = 4
                    X = moving_trace(p, twist, a, scale*c.base[0], depth)
                    Y = moving_trace(p, twist, b, scale*point[0], depth)
                    value = (X+Y)*(X*Y-2)
                    degree = next(j for j in range(depth+1) if value.a[j])
                    coeff = value.a[degree]
                    if (degree >= 2) != bool(d):
                        raise ArithmeticError("inconsistent first-order cancellation")
                    yield dict(p=p, b=c.b, N=n, m=m, trace=a, trace_m=b,
                               zero=label, scale=d or "", degree=degree, coefficient=coeff)


if __name__ == "__main__":
    save(Path(__file__).with_suffix(".csv"), list(rows()))
