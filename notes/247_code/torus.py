"""Tiny polynomial quotient algebras for simultaneous contact tests with SymPy."""
from __future__ import annotations

from sympy import Poly, Symbol, ZZ
from sympy.polys.galoistools import (gf_add, gf_gcd, gf_gcdex, gf_mul, gf_neg,
                                     gf_pow_mod, gf_rem)

U = Symbol("u")


class Algebra:
    def __init__(self, modulus: Poly) -> None:
        self.modulus = modulus
        self.p = int(modulus.get_modulus())
        self.f = [int(x) % self.p for x in modulus.all_coeffs()]
        self.generator = Element(self, gf_rem([1, 0], self.f, self.p, ZZ))

    def constant(self, c: int) -> Element:
        return Element(self, [c % self.p] if c % self.p else [])


class Element:
    def __init__(self, algebra: Algebra, data: list[int]) -> None:
        self.ext, self.data = algebra, data

    def coerce(self, b: Element | int) -> list[int]:
        if isinstance(b, int):
            return self.ext.constant(b).data
        if b.ext is not self.ext:
            raise ValueError("different moduli")
        return b.data

    def __add__(self, b: Element | int) -> Element:
        return Element(self.ext, gf_add(self.data, self.coerce(b), self.ext.p, ZZ))

    __radd__ = __add__

    def __neg__(self) -> Element:
        return Element(self.ext, gf_neg(self.data, self.ext.p, ZZ))

    def __sub__(self, b: Element | int) -> Element:
        return self + (-b)

    def __rsub__(self, b: int) -> Element:
        return -self + b

    def __mul__(self, b: Element | int) -> Element:
        p = self.ext.p
        c = gf_mul(self.data, self.coerce(b), p, ZZ)
        return Element(self.ext, gf_rem(c, self.ext.f, p, ZZ))

    __rmul__ = __mul__

    def __pow__(self, n: int) -> Element:
        if n < 0:
            return self.inverse()**(-n)
        return Element(self.ext, gf_pow_mod(self.data, n, self.ext.f, self.ext.p, ZZ))

    def inverse(self) -> Element:
        a, _, h = gf_gcdex(self.data, self.ext.f, self.ext.p, ZZ)
        if h != [1]:
            raise ZeroDivisionError("nonunit")
        return Element(self.ext, list(map(int, a)))


def polynomial(a: Element) -> Poly:
    return Poly.from_list(a.data, U, modulus=a.ext.p)


def roots(a: Element) -> Poly:
    g = gf_gcd(a.data, a.ext.f, a.ext.p, ZZ)
    return Poly.from_list(g, U, modulus=a.ext.p)
