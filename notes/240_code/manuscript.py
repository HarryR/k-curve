"""December 16, Sections 3–5. Symbolic sphere queries for the toy CM models."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from math import isqrt
from typing import NamedTuple

if __package__:
    from .nets import FixedNet, Vector
    from .toy import Point, Toy, add, multiple
else:
    from nets import FixedNet, Vector
    from toy import Point, Toy, add, multiple


def ceil_root(n: int) -> int:
    return 1+isqrt(n-1) if n else 0


@dataclass(frozen=True)
class Parameters:
    n: int
    a: int
    d: int
    g: int
    B: int
    Y: int

    @classmethod
    def for_curve(cls, curve: Toy) -> Parameters:
        n = 3+(curve.p-1).bit_length()
        a = ceil_root(n)
        log_n = (n-1).bit_length()
        d = ceil_root((12*n+log_n-1)//log_n)
        g = (a+d-1)//d
        rad = 1 << ((n+2*a-1)//(2*a))
        B = rad**2+1
        return cls(n, a, d, g, B, B**g)

    @property
    def max_energy(self) -> int:
        return self.a*((self.B-1)//2)**2

    @property
    def order_threshold(self) -> int:
        return 8*self.a*self.B


@dataclass(frozen=True)
class Sphere:
    curve: Toy
    center: int
    width: int
    energy: int
    search: bool = True

    def __post_init__(self) -> None:
        params = self.params
        if not 0 <= self.width <= params.a or not 0 <= self.energy <= params.max_energy:
            raise ValueError("sphere outside Section 4 width or energy bounds")
        if abs(self.center) > (10*params.a*params.B+2)*params.B**params.a:
            raise ValueError("center outside Section 4 bound")

    @property
    def params(self) -> Parameters:
        return Parameters.for_curve(self.curve)

    def restrict(self, digit: int) -> Sphere:
        """Fix the highest remaining digit without inspecting the other digits."""
        if not self.width or digit**2 > self.energy:
            raise ValueError("infeasible restriction")
        center = self.center + digit*self.params.B**(self.width-1)
        return Sphere(self.curve, center, self.width-1, self.energy-digit**2, self.search)


def digits(n: int, base: int) -> Vector:
    """Least significant place first, including signed centers after restriction."""
    sign = -1 if n < 0 else 1
    n = abs(n)
    out = []
    while n:
        n, digit = divmod(n, base)
        out.append(sign*digit)
    return tuple(out)


class Link(NamedTuple):
    start: int
    end: int
    odd: int
    place: int


def chain(curve: Toy) -> tuple[Link, ...]:
    Y = Parameters.for_curve(curve).Y
    links = []
    start = 0
    for h, c in enumerate(digits(curve.order, Y)):
        if c:
            for odd in ((c,) if c % 2 else (c-1, 1)):
                end = start+odd*Y**h
                links.append(Link(start, end, odd, h))
                start = end
    return tuple(links)


# A logical column is (original point number, radix place).
Key = tuple[int, int]


@dataclass(frozen=True)
class RawFactor:
    """Index (sum(endpoints)*v + offset*e) before a column change."""
    endpoints: Vector
    offset: int
    multiplier: int | None = None  # None means W, otherwise C.

    def expand(self, sphere: Sphere) -> dict[Key, Vector]:
        """One affine row (constant, slopes...) per logical column."""
        params = sphere.params
        center = digits(sphere.center, params.B)
        rows: dict[Key, list[int]] = {}

        def row(key: Key) -> list[int]:
            return rows.setdefault(key, [0]*(sphere.width+1))

        row((0, 0))[0] = self.offset
        # No carries in the convolution. For C the only endpoint is Y^j.
        for endpoint in self.endpoints:
            for j, c in enumerate(digits(endpoint, params.Y)):
                if not c:
                    continue
                for i, digit in enumerate(center):
                    row((0, params.g*j+i))[0] += c*digit
                for i in range(sphere.width):
                    row((0, params.g*j+i))[1+i] += c
                if sphere.search:
                    row((1, j))[0] -= c
        return {key: tuple(values) for key, values in rows.items() if any(values)}


def factors(links: tuple[Link, ...], j: int, Y: int) -> tuple[RawFactor, ...]:
    """One summand of (3.9), retaining multiplicity for the squared nets."""
    link = links[j]
    out = [RawFactor((link.start, link.end), 2)]
    endpoints = (0, *(step.end for step in links))
    for h, endpoint in enumerate(endpoints):
        if h not in (j, j+1):
            out.extend([RawFactor((endpoint,), 1)]*2)
    out.extend(RawFactor((Y**h,), 0, Y) for h in range(link.place))
    if link.odd > 1:
        out.append(RawFactor((Y**link.place,), 0, link.odd))
    return tuple(out)


class Column(NamedTuple):
    key: Key
    shift: int
    vector: Vector
    point: Point


def columns(sphere: Sphere, keys: set[Key],
            points: tuple[Point, ...] | None = None) -> tuple[Column, ...]:
    """Admissible T. Equal abscissas exclude both a point and its negative."""
    p, P, Q = sphere.curve.p, sphere.curve.base, sphere.curve.target
    if points is None:
        points = (P, Q) if sphere.search else (P,)
    if not points or points[0] != P:
        raise ValueError("first column must be the original base")
    params = sphere.params
    selected: list[Column] = []
    used: set[int] = set()
    for key in sorted(keys | {(0, 0)}):
        number, place = key
        # Each input pair uses B-places for the scalar and Y-places for the target.
        scale = (params.Y if number % 2 else params.B)**place
        point = multiple(p, points[number], scale)
        # After j previous points, exclude O and at most 2j signed points.
        for shift in range(2*(len(selected)+1)):
            if point is not None and point[0] not in used:
                vector = [0]*len(points)
                vector[number] = scale
                vector[0] += shift
                selected.append(Column(key, shift, tuple(vector), point))
                used.add(point[0])
                break
            point = add(p, point, P)
        else:
            raise ValueError("Section 4 column shifts exhausted")
    return tuple(selected)


def dot(a: Vector, b: Vector) -> int:
    return sum(x*y for x, y in zip(a, b, strict=True))


def net_powers(v: Vector) -> Vector:
    """A_j then B_ij in the order of the fixed change-of-column bases."""
    total = sum(v)
    return (*(x*(2*x-total) for x in v), *(x*y for x, y in combinations(v, 2)))


@dataclass(frozen=True)
class Factor:
    rows: tuple[Vector, ...]
    multiplier: int | None

    def index(self, x: Vector) -> Vector:
        return tuple(dot(row, (1, *x)) for row in self.rows)

    @property
    def change_power(self) -> int:
        return 1 if self.multiplier is None else self.multiplier**2-1

    def norm_bound(self, energy: int) -> int:
        radius = ceil_root(energy)
        return max(1, sum(abs(row[0])+radius*sum(map(abs, row[1:])) for row in self.rows))


def transform(raw: RawFactor, sphere: Sphere, basis: tuple[Column, ...]) -> Factor:
    expanded = raw.expand(sphere)
    zero = (0,)*(sphere.width+1)
    rows = [expanded.get(col.key, zero) for col in basis]
    shifts = tuple(col.shift for col in basis)
    rows[0] = tuple(c-dot(shifts, values) for c, values in
                    zip(rows[0], zip(*rows, strict=True), strict=True))
    return Factor(tuple(rows), raw.multiplier)


class Bounds(NamedTuple):
    H_W: int
    H_C: int
    clearing: int
    cutoff: int


@dataclass(frozen=True)
class Term:
    link: Link
    factors: tuple[Factor, ...]
    bounds: Bounds

    def prefactor(self, x: Vector) -> tuple[int, tuple[tuple[int, int], ...]]:
        """Sign and extra (fixed unit, quadratic power) pairs, if any."""
        return 1, ()

    def change_exponents(self, x: Vector) -> Vector:
        """Quadratic powers of the external constants, before specialization."""
        powers = [tuple(f.change_power*a for a in net_powers(f.index(x))) for f in self.factors]
        return tuple(map(sum, zip(*powers, strict=True)))


def degree_bound(sphere: Sphere, terms: tuple[Factor, ...], rank: int) -> Bounds:
    ordinary = [f.norm_bound(sphere.energy) for f in terms if f.multiplier is None]
    quotients = [f.norm_bound(sphere.energy) for f in terms if f.multiplier is not None]
    hw, hc = max(ordinary), max(quotients, default=1)
    squares = sum(f.multiplier**2 for f in terms if f.multiplier is not None)
    clearing = len(ordinary)*hw**2+(hc+2)**2*squares
    return Bounds(hw, hc, clearing, max(4*sphere.params.Y**2, 128*rank**2*(clearing+1)))


@dataclass(frozen=True)
class Transformed:
    sphere: Sphere
    basis: tuple[Column, ...]
    constants: Vector
    terms: tuple[Term, ...]

    def fixed_bases(self, term: Term) -> Vector:
        _, extra = term.prefactor((0,)*self.sphere.width)
        return self.constants + tuple(base for base, _ in extra)

    def external(self, term: Term, x: Vector) -> int:
        p = self.sphere.curve.p
        value, extra = term.prefactor(x)
        for c, power in extra:
            value = value*pow(c, power, p) % p
        for c, power in zip(self.constants, term.change_exponents(x), strict=True):
            value = value*pow(c, power, p) % p
        return value


def prepare(sphere: Sphere) -> Transformed:
    """Build the normal form symbolically. No loop over a sphere or curve."""
    links = chain(sphere.curve)
    raw = [factors(links, j, sphere.params.Y) for j in range(len(links))]
    keys = {key for group in raw for factor in group for key in factor.expand(sphere)}
    basis = columns(sphere, keys)
    net = FixedNet(sphere.curve, sphere.search)
    vectors = [c.vector for c in basis]
    constants = tuple(net(v) for v in vectors) + tuple(
        net(tuple(x+y for x, y in zip(v, w, strict=True))) for v, w in combinations(vectors, 2))
    if not all(constants):
        raise ArithmeticError("zero change-of-column base")
    terms = []
    for link, group in zip(links, raw, strict=True):
        transformed = tuple(transform(f, sphere, basis) for f in group)
        terms.append(Term(link, transformed, degree_bound(sphere, transformed, len(basis))))
    return Transformed(sphere, basis, constants, tuple(terms))
