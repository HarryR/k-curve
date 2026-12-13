"""Hurwitz quaternions in the Hamilton basis, with exact lattice conversions.

Choose w = (-1+i+j+k)/2. Identify u + i*v in Z12 with u + v*i here,
where u,v are Eisenstein integers. Multiplication by w acts on the left
and multiplication by i on the right. These actions commute, even though
the Hamilton product of the corresponding quaternions does not.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from typing import NamedTuple

from .eisenstein import Eis
from .torus import Z12


class OrientedMetrics(NamedTuple):
    """Squared lengths of u+vi and u-vi, ordered as (X-D, X+D)."""

    minus: int
    plus: int

    @property
    def energy(self) -> int:
        return (self.minus + self.plus) // 2

    @property
    def area(self) -> int:
        return (self.plus - self.minus) // 2

    def cyclotomic_norm(self) -> int:
        return self.energy**2 - 3*self.area**2

    def pell_step(self) -> OrientedMetrics:
        """Transport by the cyclotomic multiplier U = 1 + zeta."""
        return OrientedMetrics(4*self.minus - self.plus, self.minus)


@dataclass(frozen=True, slots=True)
class Hurwitz:
    """(r2 + i2*i + j2*j + k2*k)/2. Doubled coordinates have common parity."""

    r2: int = 0
    i2: int = 0
    j2: int = 0
    k2: int = 0

    def __post_init__(self):
        coords = (self.r2, self.i2, self.j2, self.k2)
        if not all(isinstance(x, int) for x in coords):
            raise TypeError("doubled Hurwitz coordinates must be integers")
        if any((x - self.r2) % 2 for x in coords):
            raise ValueError("doubled Hurwitz coordinates must have common parity")

    @classmethod
    def from_eis_coords(cls, u: Eis, v: Eis) -> Hurwitz:
        """Expand u + v*i using w*i = (-1-i+j-k)/2."""
        a, b, c, d = u.a, u.b, v.a, v.b
        return cls(2*a - b - d, 2*c + b - d, b + d, b - d)

    def eis_coords(self) -> tuple[Eis, Eis]:
        """Recover the unique u,v in Z[w] with q = u + v*i."""
        r, x, y, z = self.r2, self.i2, self.j2, self.k2
        return Eis((r+y)//2, (y+z)//2), Eis((x-z)//2, (y-z)//2)

    @classmethod
    def from_z12(cls, value: Z12) -> Hurwitz:
        """Change basis using zeta = -w*i, zeta^2 = 1+w, zeta^3 = i in Z12."""
        a, b, c, d = value.c
        return cls.from_eis_coords(Eis(a+c, c), Eis(d, -b))

    def to_z12(self) -> Z12:
        """Return the same lattice vector in the cyclotomic power basis."""
        u, v = self.eis_coords()
        return Z12(u.a - u.b, -v.b, u.b, v.a)

    def __add__(self, other: Hurwitz) -> Hurwitz:
        return Hurwitz(self.r2 + other.r2, self.i2 + other.i2,
                       self.j2 + other.j2, self.k2 + other.k2)

    def __neg__(self) -> Hurwitz:
        return Hurwitz(-self.r2, -self.i2, -self.j2, -self.k2)

    def __sub__(self, other: Hurwitz) -> Hurwitz:
        return self + (-other)

    def __mul__(self, other: Hurwitz) -> Hurwitz:
        """Hamilton product. Common parity makes each division exact."""
        a, b, c, d = self.r2, self.i2, self.j2, self.k2
        e, f, g, h = other.r2, other.i2, other.j2, other.k2
        return Hurwitz((a*e - b*f - c*g - d*h)//2,
                       (a*f + b*e + c*h - d*g)//2,
                       (a*g - b*h + c*e + d*f)//2,
                       (a*h + b*g - c*f + d*e)//2)

    def conj(self) -> Hurwitz:
        return Hurwitz(self.r2, -self.i2, -self.j2, -self.k2)

    def norm(self) -> int:
        """Quaternion reduced norm."""
        return (self.r2**2 + self.i2**2 + self.j2**2 + self.k2**2)//4

    def metrics(self) -> OrientedMetrics:
        """Measure the exact representative in both Gaussian orientations."""
        u, v = self.eis_coords()
        return OrientedMetrics(self.norm(), Hurwitz.from_eis_coords(u, -v).norm())


# Vertices of the regular 24-cell, also the units under Hamilton multiplication.
HI = Hurwitz(0, 2, 0, 0)
HJ = Hurwitz(0, 0, 2, 0)
HW = Hurwitz(-1, 1, 1, 1)
HURWITZ_UNITS = (
    Hurwitz(2), Hurwitz(-2), HI, -HI, HJ, -HJ, HI*HJ, -(HI*HJ),
) + tuple(Hurwitz(*coords) for coords in product((-1, 1), repeat=4))
