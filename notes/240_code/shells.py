"""Section 6 common rational weights, with exact integer row operations."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, lcm

Vector = tuple[int, ...]


def shell_bound(radix: int, width: int) -> int:
    return width*(4*radix)**2//12


def coordinate_polynomials(radix: int, cutoff: int) -> tuple[Vector, ...]:
    """Coefficients of V_b for each residue, sharing identical polynomials."""
    a = isqrt(radix-1)
    if a < 2 or a % 2 or a*a+1 != radix:
        raise ValueError("expected B = A^2+1 for even A >= 2")
    rows = [[0]*(cutoff+1) for _ in range(radix)]
    radius = isqrt(cutoff)
    for v in range(-radius, radius+1):
        remaining = isqrt(cutoff-v*v)
        for w in range(-remaining, remaining+1):
            rows[(v+a*w) % radix][v*v+w*w] += 1
    return tuple(dict.fromkeys(map(tuple, rows)))


@dataclass(frozen=True)
class Shell:
    radix: int
    width: int
    numerators: Vector
    denominator: int
    rank: int

    @property
    def cutoff(self) -> int:
        return len(self.numerators)-1


def solve(rows: dict[int, Vector], cutoff: int) -> tuple[Vector, int]:
    """Use the pivot minor, with every nonpivot weight zero."""
    weights: dict[int, Fraction] = {}
    for j in sorted(rows, reverse=True):
        row = rows[j]
        rhs = row[-1]-sum(row[i]*x for i, x in weights.items() if row[i])
        weights[j] = Fraction(rhs, row[j])
    denominator = lcm(*(x.denominator for x in weights.values()))
    out = [0]*(cutoff+1)
    for j, x in weights.items():
        out[j] = x.numerator*(denominator//x.denominator)
    return tuple(out), denominator


def reduce_row(row: list[int], pivots: dict[int, Vector], size: int) -> int | None:
    """Fraction-free elimination, carrying the RHS and the row relation along."""
    for j in range(size):
        if not row[j]:
            continue
        if j not in pivots:
            return j
        other = pivots[j]
        divisor = gcd(row[j], other[j])
        a, b = other[j]//divisor, row[j]//divisor
        for k, value in enumerate(other):
            row[k] = a*row[k]-b*value
        if a != 1:
            for k in range(len(other), len(row)):
                row[k] *= a
            common = gcd(*row)
            if common > 1:
                row[:] = [x//common for x in row]
    return None


def _eliminate(images: dict[Vector, int], slots: int, bits: int,
               mass: int) -> tuple[dict[Vector, int], dict[int, Vector]]:
    """An independent prefix proves independence. Dependence needs the full product.

    Each packed integer is a nonnegative polynomial evaluated at 2**bits.
    If the residual's coefficient bound is below that base, a zero packed
    residual proves every coefficient vanishes, by successive reduction.
    Otherwise extend the elimination through all slots.
    """
    length = min(slots, len(images))
    while True:
        keep: dict[Vector, int] = {}
        pivots: dict[int, Vector] = {}
        step = bits//8
        mask = (1 << (bits*length))-1
        for word, image in images.items():
            data = (image & mask).to_bytes(length*step, "little")
            row = [int.from_bytes(data[i:i+step], "little") for i in range(0, len(data), step)]
            row.extend([1]+[0]*len(keep)+[1])
            pivot = reduce_row(row, pivots, length)
            if pivot is not None:
                pivots[pivot] = tuple(row)
                keep[word] = image
            elif length == slots:
                if row[length]:
                    raise ArithmeticError("inconsistent common weights")
            else:
                relation = row[length+1:]
                if (row[length] or mass*sum(map(abs, relation)) >= 1 << bits or
                        relation[-1]*image + sum(a*v for a, v in zip(
                            relation[:-1], keep.values(), strict=True) if a)):
                    # Prefix rank was insufficient, or the guard was inconclusive.
                    length = min(slots, 2*length)
                    break
        else:
            return keep, {k: v[:length+1] for k, v in pivots.items()}


def _resize(poly: int, slots: int, old: int, new: int) -> int:
    """Repack a known coefficient bound, using byte strides to avoid carries."""
    if old == new:
        return poly
    data = poly.to_bytes(old*slots, "little")
    result = bytearray(new*slots)
    for i in range(min(old, new)):
        result[i::new] = data[i::old]
    return int.from_bytes(result, "little")


WeightSolver = Callable[[dict[int, Vector], int], tuple[Vector, int]]


@lru_cache(maxsize=1)
def shell_tables(radix: int, width: int, *, solver: WeightSolver = solve) -> tuple[Shell, ...]:
    """Section 6 for widths 1..width. Verify any choice of weights on the same basis."""
    if width < 1:
        raise ValueError("expected a positive shell width")
    cutoff = shell_bound(radix, width)
    base = coordinate_polynomials(radix, cutoff)
    # Kronecker substitution. Total mass bounds every product coefficient.
    total = max(map(sum, base))
    slots = cutoff+1
    old = 1
    basis: dict[Vector, int] = {(): 1}
    tables = []
    for level in range(1, width+1):
        mass = total**level
        size = (mass.bit_length()+7)//8
        mask = (1 << (slots*size*8))-1
        multipliers = [int.from_bytes(b"".join(c.to_bytes(size, "little") for c in row), "little")
                       for row in base]
        images: dict[Vector, int] = {}
        for word, parent in basis.items():
            parent = _resize(parent, slots, old, size)
            for i, multiplier in enumerate(multipliers):
                key = tuple(sorted((*word, i)))
                if key not in images:
                    # Equal coordinate polynomials and commuted products give the same pair.
                    image = parent*multiplier & mask
                    # Extra space for signed row relations, checked in _eliminate.
                    images[key] = _resize(image, slots, size, 2*size)
        old = 2*size
        bits = 8*old
        basis, rows = _eliminate(images, slots, bits, mass)
        bound = shell_bound(radix, level)
        if max(rows) > bound:
            # Projection to this width lost a pivot. Recompute at its own truncation.
            tables.append(shell_tables(radix, level, solver=solver)[-1])
            continue
        weights, denominator = solver(rows, bound)
        active = [(j*bits, x) for j, x in enumerate(weights) if x]
        digit = (1 << bits)-1
        for polynomial in basis.values():
            if sum(x*((polynomial >> shift) & digit) for shift, x in active) != denominator:
                raise ArithmeticError("shell functional failed on a retained product")
        tables.append(Shell(radix, level, weights, denominator, len(basis)))
    return tuple(tables)
