"""Sections 6 and 7. Per-group tables and prime-field lifting arithmetic."""
from __future__ import annotations

from dataclasses import dataclass
from math import prod

if __package__:
    from .groups import Group
    from .nets import Vector
    from .shells import Shell, shell_tables
else:
    from groups import Group
    from nets import Vector
    from shells import Shell, shell_tables


def interpolate(samples: list[tuple[int, int]], modulus: int) -> list[int]:
    """Ordinary Lagrange interpolation, one basis polynomial at a time."""
    result = [0]*len(samples)
    for i, (x, value) in enumerate(samples):
        basis = [1]
        denominator = 1
        for j, (y, _) in enumerate(samples):
            if i == j:
                continue
            denominator = denominator*(x-y) % modulus
            basis = [(a-y*b) % modulus for a, b in
                     zip([0, *basis], [*basis, 0], strict=True)]
        scale = value*pow(denominator, -1, modulus) % modulus
        for j, coefficient in enumerate(basis):
            result[j] = (result[j]+scale*coefficient) % modulus
    return result


def split_denominator(p: int, denominator: int) -> tuple[int, int]:
    """Return p^e and the prime-to-p part of a positive denominator."""
    if denominator <= 0 or p < 2:
        raise ValueError("expected a positive denominator and a prime")
    prime_part = 1
    while denominator % p == 0:
        prime_part *= p
        denominator //= p
    return prime_part, denominator


def recover(coordinates: list[int], p: int, denominator: int) -> list[int]:
    """Divide only the retained coordinates in the power basis."""
    prime_part, coprime = split_denominator(p, denominator)
    inverse = pow(coprime, -1, p)
    out = []
    for x in coordinates:
        quotient, remainder = divmod(x % (prime_part*p), prime_part)
        if remainder:
            raise ValueError("coordinate outside the cleared ideal")
        out.append(quotient*inverse % p)
    return out


@dataclass(frozen=True)
class Lift:
    """The scalar sphere and top ball remain implicit point and constant weights."""
    p: int
    levels: tuple[Shell, ...]
    denominator: int
    modulus: int
    tables: tuple[Vector, ...]

    def divide_low(self, coordinates: list[int]) -> list[int]:
        return recover(coordinates, self.p, self.denominator)

    def auxiliary_table(self, level: int, prime: int) -> Vector:
        """Section 8.1 requires reducing the chosen M_0 representatives again."""
        return tuple(x % prime for x in self.tables[level])


def lift_group(group: Group) -> Lift:
    """Derive all tables before testing interpolation capacity."""
    sphere = group.plan.sphere
    # Width is maximal at the lowest level when all quotients use the last
    # slope. One pass gives the required levels for the whole query.
    largest = max(sum(1 if f.multiplier is None else 3 for f in term.factors)
                  for term in group.plan.terms)
    choices = shell_tables(sphere.params.B, largest)
    levels = tuple(choices[h-1] for h in group.level_widths)
    if tuple(level.cutoff for level in levels) != group.shell_bounds:
        raise ArithmeticError("shell table size disagrees with the geometric bound")
    denominator = prod(level.denominator for level in levels)
    p = sphere.curve.p
    prime_part, _ = split_denominator(p, denominator)
    modulus = p*prime_part
    tables = tuple(tuple(x % modulus for x in level.numerators) for level in levels)
    return Lift(p, levels, denominator, modulus, tables)
