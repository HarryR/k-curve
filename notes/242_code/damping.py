"""Section 8.2 with one period per table length. All precision bounds use integers."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, prod
from typing import Iterator, NamedTuple, Sequence


def ceil_log2(value: int) -> int:
    if value < 1:
        raise ValueError("expected a positive integer")
    return (value-1).bit_length()


def block_mass(lengths: Sequence[int], dimensions: Sequence[int]) -> int:
    """G0 = 0, squared norms of disjoint blocks before the parity substitution."""
    bound = 1
    for L, dim in zip(lengths, dimensions, strict=True):
        if L < 1 or dim < 0:
            raise ValueError("invalid block")
        bound *= (2+isqrt(2*L-1))**dim
    return bound


class Term(NamedTuple):
    """Contribution weight * exp(pi * growth) * exp(2 pi i * turns)."""
    weight: Fraction
    growth: Fraction
    turns: Fraction


@dataclass(frozen=True)
class Filter:
    periods: tuple[int, ...]
    damping: int
    alias_bits: int
    eta_bits: int
    theta_bits: int

    @property
    def count(self) -> int:
        return prod(self.periods)

    def coefficient(self, axis: int, table: Sequence[int], b: int) -> Iterator[Term]:
        """Exact arguments for one Fourier coefficient, with trailing zeros omitted."""
        L = self.periods[axis]
        if len(table) != L or not 0 <= b < L:
            raise ValueError("inconsistent period or frequency")
        for j, a in enumerate(table):
            if a:
                yield Term(Fraction(a, L), Fraction(self.damping*j, L),
                           Fraction((-b*j) % L, L))


def budget(lengths: tuple[int, ...], p0: int, mass: int, amplitude: int) -> Filter:
    """P0 is the accuracy per outer frequency. Bound B_* by mass and A_* by amplitude."""
    if not lengths or min(lengths) < 1 or p0 < 0:
        raise ValueError("expected nonempty positive lengths and nonnegative precision")
    h = len(lengths)
    bits = ceil_log2(mass)+h*ceil_log2(amplitude)
    damping = max(h+1, p0+bits+12)
    # exp(-pi t) <= 2^(-4t) for t >= 0.
    alias_bits = 4*damping-2*(h+1)-bits
    count = prod(lengths)
    weight = (count*amplitude**h) << (5*damping*h)
    eta_bits = p0+8+ceil_log2(count*(1+mass)*(1+weight))
    theta_bits = eta_bits+ceil_log2(4*h*weight)
    return Filter(lengths, damping, alias_bits, eta_bits, theta_bits)


def auxiliary(lengths: tuple[int, ...], dimensions: tuple[int, ...], prime: int) -> Filter:
    """Use after reduction modulo M0 and then the auxiliary prime."""
    if prime < 3 or prime % 2 == 0:
        raise ValueError("expected an odd auxiliary prime")
    return budget(lengths, 8+2*ceil_log2(prime), block_mass(lengths, dimensions), prime)
