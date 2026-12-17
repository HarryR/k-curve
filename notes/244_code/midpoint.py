"""Common midpoint extrapolation for one damped Section 9 scale group."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import factorial, isqrt


def ceil_root(x: int) -> int:
    return 1+isqrt(x-1) if x else 0


def weight(nodes: int, j: int) -> Fraction:
    """Lagrange weight at zero for abscissa 1/j² among 1, 1/4, ..., 1/nodes²."""
    if not 1 <= j <= nodes:
        raise ValueError("grid index out of range")
    return Fraction((-1)**(nodes-j)*2*j**(2*nodes),
                    factorial(nodes-j)*factorial(nodes+j))


@dataclass(frozen=True)
class Grid:
    axes: int
    length: int
    nodes: int
    box_bits: int

    @property
    def box(self) -> int:
        """Largest absolute half-open endpoint after centering the grid."""
        return (self.nodes+1)//2

    def offset(self, j: int, k: int) -> Fraction:
        """Physical offset for a centered lattice coordinate, also off the box."""
        if not 1 <= j <= self.nodes:
            raise ValueError("grid index out of range")
        return Fraction(self.length*(2*(k+j//2)+1), 2*j)

    def exponent(self, j: int, endpoints: tuple[Fraction, ...],
                 k: tuple[int, ...]) -> Fraction:
        """Extra real Gaussian exponent. The original rational phase is untouched."""
        if len(k) != self.axes or len(endpoints) != self.axes:
            raise ValueError("wrong endpoint dimension")
        return sum(((x+self.offset(j, u))**2 for x, u in zip(endpoints, k, strict=True)),
                   Fraction(0))

    def coefficient(self, j: int, x_choices: int) -> Fraction:
        """Each choice of x instead of y in I(y)-I(x) negates the coefficient."""
        if not 0 <= x_choices <= self.axes:
            raise ValueError("wrong sign count")
        return (-1)**x_choices*weight(self.nodes, j)*Fraction(self.length, j)**self.axes


def plan(axes: int, precision: int, mass_bits: int) -> Grid:
    """Precision here is P at an epsilon node, after the first extrapolation budget."""
    if axes <= 0 or min(precision, mass_bits) < 0:
        raise ValueError("expected positive dimension and nonnegative budgets")
    guard = precision+mass_bits+axes+16
    length = 2*(1+ceil_root((guard+3)//4))
    size = (2*length-1).bit_length()
    nodes = 20*axes*length**2+axes*size+mass_bits+precision+16
    return Grid(axes, length, nodes, precision+3*nodes+axes*size+16)
