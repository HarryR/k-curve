"""Representation audit for note 240's two-digit one-link queries, before lifting."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import chain, combinations
from math import comb, isqrt
from typing import NamedTuple

if __package__:
    from .toy import Toy
else:
    from toy import Toy

VARIABLES = ("low", "high", "theta", "ell", "nu", "k")
DIM = len(VARIABLES)
WIDTH = comb(DIM+2, 2)


@dataclass(frozen=True)
class Query:
    """One certified toy model and a balanced two-digit window."""
    curve: Toy
    radix: int

    def __post_init__(self) -> None:
        if type(self.radix) is not int or self.radix < 3 or self.radix % 2 == 0:
            raise ValueError("balanced radix must be an odd integer >= 3")

    @classmethod
    def for_model(cls, curve: Toy, radix: int | None = None) -> Query:
        if radix is not None:
            return cls(curve, radix)
        # Largest paper-form radix 4^k+1 with sphere span below the order.
        power = 4
        while cls(curve, 4*power+1).isolated:
            power *= 4
        query = cls(curve, power+1)
        if not query.isolated:
            raise ValueError("no isolated two-digit paper radix for this order")
        return query

    @property
    def max_energy(self) -> int:
        return 2*(self.radix//2)**2

    @property
    def isolated(self) -> bool:
        return 4*self.max_energy*(1+self.radix**2) < self.curve.order**2

    @property
    def limit(self) -> int:
        # Probe exponents are bounded by 16 R^2, second differences by 64 R^2.
        radius = self.curve.order*(2*self.radix+2)+2
        return 64*radius**2

    @property
    def bits(self) -> int:
        return self.limit.bit_length()+1

    @property
    def clearing_power(self) -> int:
        order = self.curve.order
        hc = isqrt(self.max_energy*(1+self.radix**2))+1
        hw = order*hc+2
        return hw**2+(hc+2)**2*order**2

    @property
    def cutoff(self) -> int:
        """Sufficient precision for the ungrouped two-column plan only."""
        return max(4*self.curve.order**2, 128*2**2*(self.clearing_power+1))

    def check_nodes(self, count: int) -> None:
        capacity = self.curve.p-1
        if not 1 <= count <= capacity:
            raise ValueError(f"{count:,} interpolation nodes requested, {capacity} available")


class Forms(NamedTuple):
    gamma_lambda: int
    u1: int
    u2: int
    theta1: int
    theta2: int
    theta12: int
    t: int
    sign: int
    energy: int


def triangular(x: int) -> int:
    return x*(x-1)//2


def exponents(query: Query, low: int, high: int, theta: int, ell: int, nu: int, k: int) -> Forms:
    """Raw Tate product before pairing, shell expansion or branch projection.

    The common Lambda^-1 and signed indicator [nu >= 0] - [k < 0]
    are fixed outside these forms. No summand or point is evaluated.
    """
    M = query.curve.order
    i = low+query.radix*high
    a, b = M*i+2, -M
    h = M*M-1
    angle = M*ell+k
    # A_1, A_2, B_12 of the terminal index plus h times those of (i,-1).
    first = a*(a-b)+h*i*(i+1)
    second = b*(b-a)+h*(1+i)
    cross = a*b-h*i
    return Forms(
        first+second+cross-1,
        triangular(a)+triangular(M*i)-triangular(i)+theta*a+angle*i,
        2*triangular(b)-triangular(-1)+theta*b-angle,
        -first, -second, -cross,
        triangular(theta)+triangular(ell)+triangular(nu+1)+nu*k,
        theta+ell+nu, low*low+high*high,
    )


@dataclass(frozen=True)
class Description:
    """One Forms tuple per basis element, never per digit vector."""
    query: Query
    columns: tuple[Forms, ...]

    def __post_init__(self) -> None:
        if type(self.columns) is not tuple or len(self.columns) != WIDTH:
            raise ValueError("wrong number of quadratic basis elements")
        limit = self.query.limit
        for column in self.columns:
            if type(column) is not Forms or any(type(x) is not int or abs(x) > limit
                                                for x in column):
                raise ValueError("invalid or oversized exponent coefficient")

    def pack(self) -> bytes:
        """Fixed-width signed fields. The schema and constants are shared."""
        bits = self.query.bits
        value = 0
        for column in self.columns:
            for x in column:
                value = (value << bits) | (x % (1 << bits))
        return value.to_bytes((WIDTH*len(Forms._fields)*bits+7)//8, "big")


def describe(query: Query) -> Description:
    """Finite differences in the integral basis of lifting.tex."""
    zero = exponents(query, *([0]*DIM))
    units = [tuple(int(i == j) for j in range(DIM)) for i in range(DIM)]
    linear = [Forms(*(x-c for x, c in zip(exponents(query, *e), zero))) for e in units]
    columns = [zero, *linear]
    for i, j in chain(zip(range(DIM), range(DIM)), combinations(range(DIM), 2)):
        z = tuple(x+y for x, y in zip(units[i], units[j]))
        columns.append(Forms(*(x-c-u-v for x, c, u, v in
                               zip(exponents(query, *z), zero, linear[i], linear[j]))))
    return Description(query, tuple(columns))


def audit(query: Query) -> None:
    description = describe(query)
    c = query.curve
    print(f"p={c.p} b={c.b} M={c.order} radix={query.radix} "
          f"J_max={query.max_energy} isolated={query.isolated}")
    print(f"Raw one-link forms: {len(Forms._fields)} x {WIDTH} signed {query.bits}-bit "
          f"coefficients, {len(description.pack())} bytes packed")
    print(f"Basis probes: {WIDTH}. Digit tuples summed: 0.")
    # N = 1 + E_* + 3 K r_0 J_0 >= K+1 for this nonconstant product.
    # Reject even the weaker requirement before allocating any series.
    try:
        query.check_nodes(query.cutoff+1)
    except ValueError as exc:
        print(f"Ungrouped plan rejected: at least {exc}.")
    else:
        print("The minimum node count fits. The full interpolation count is unchecked.")
    print("Unresolved: bounded aggregate reconstruction at S=1. No scalar computed.")
