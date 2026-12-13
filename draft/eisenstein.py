"""Eisenstein integers Z[omega], omega^2 + omega + 1 = 0.

An element is (a, b) meaning a + b*omega. This is the lattice kernel the whole
package rests on; everything field-side lives here as methods on Eis, not as free
functions on tuples. (Ported/adapted from the eis-curve project's Eis class.)
"""
from __future__ import annotations

from fractions import Fraction
from typing import Optional, Union

# What __add__ and friends accept: an Eis, or a plain int (coerced to a + 0w).
EisLike = Union["Eis", int]


class Eis:
    __slots__ = ("a", "b")

    def __init__(self, a: int, b: int = 0):
        self.a = int(a)
        self.b = int(b)

    # --- arithmetic ---------------------------------------------------------
    def __add__(self, o: EisLike) -> "Eis":
        o = _coerce(o)
        return Eis(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o: EisLike) -> "Eis":
        o = _coerce(o)
        return Eis(self.a - o.a, self.b - o.b)

    def __rsub__(self, o: EisLike) -> "Eis":
        return _coerce(o) - self

    def __neg__(self) -> "Eis":
        return Eis(-self.a, -self.b)

    def __mul__(self, o: EisLike) -> "Eis":
        o = _coerce(o)
        a, b, c, d = self.a, self.b, o.a, o.b     # (a+bw)(c+dw), w^2 = -1 - w
        return Eis(a * c - b * d, a * d + b * c - b * d)

    __rmul__ = __mul__

    def __pow__(self, e: int, modulo: Optional[EisLike] = None) -> "Eis":
        """Power by repeated squaring, optionally reducing modulo an ideal."""
        if e < 0:
            raise ValueError("negative exponents are unsupported for Eisenstein integers")
        r, x = Eis(1), self
        if modulo is not None:
            r, x = r % modulo, x % modulo
        while e:
            if e & 1:
                r = r * x
                if modulo is not None:
                    r %= modulo
            x = x * x
            if modulo is not None:
                x %= modulo
            e >>= 1
        return r

    def conj(self) -> "Eis":
        return Eis(self.a - self.b, -self.b)       # conj(w) = w^2 = -1 - w

    # --- tau-basis (tau = 1 - w, the prime over 3, N(tau) = 3) --------------
    @staticmethod
    def from_tau(x: int, y: int) -> "Eis":
        """x + y*tau  ->  (x+y) - y*w."""
        return Eis(x + y, -y)

    def to_tau(self) -> tuple[int, int]:
        """a + b*w  ->  (x, y) with a + b*w = x + y*tau."""
        return (self.a + self.b, -self.b)

    def norm(self) -> int:
        a, b = self.a, self.b
        return a * a - a * b + b * b

    def trace(self) -> int:
        return 2 * self.a - self.b                 # self + conj(self)

    def mul_matrix(self) -> list[list[int]]:
        """2x2 integer matrix of multiplication-by-self on the basis 1, w
        (columns = self*1, self*w; w^2 = -1 - w). det = norm, trace = trace.
        Its Smith normal form gives Z[w]/(self) as an abelian group."""
        a, b = self.a, self.b
        return [[a, -b], [b, a - b]]               # self*1 = (a, b); self*w = (-b, a-b)

    # --- division: nearest, remainder, exact --------------------------------
    def round_div(self, o: EisLike) -> "Eis":
        """Nearest Eisenstein integer to self / o (true nearest: the 9 lattice
        points around the rounded quotient, by the A_2 norm)."""
        o = _coerce(o)
        n = o.norm()
        num = self * o.conj()
        fa, fb = Fraction(num.a, n), Fraction(num.b, n)
        ra, rb = round(fa), round(fb)
        best = None
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                ca, cb = ra + da, rb + db
                ex, ey = fa - ca, fb - cb
                d = ex * ex - ex * ey + ey * ey
                if best is None or d < best[0]:
                    best = (d, Eis(ca, cb))
        return best[1]

    def __mod__(self, o: EisLike) -> "Eis":
        """Remainder self - round_div(o)*o; N(result) <= N(o)/3."""
        o = _coerce(o)
        return self - self.round_div(o) * o

    def divides(self, o: EisLike) -> bool:
        o = _coerce(o)
        n = self.norm()
        q = o * self.conj()
        return q.a % n == 0 and q.b % n == 0

    def __truediv__(self, o: EisLike) -> "Eis":
        """Exact division in Z[omega]; raises if not divisible."""
        o = _coerce(o)
        n = o.norm()
        q = self * o.conj()
        if q.a % n or q.b % n:
            raise ValueError(f"{o} does not divide {self}")
        return Eis(q.a // n, q.b // n)

    # --- units / canonicalisation -------------------------------------------
    def unit_index(self) -> Optional[int]:
        """If self is a unit, the k with self == (-omega)^k (k in 0..5), else None."""
        for k, u in enumerate(UNITS_NEG_W):
            if u == self:
                return k
        return None

    def is_primary(self) -> bool:
        """Ireland-Rosen primary: a = 2 mod 3, b = 0 mod 3 (canonical up to units)."""
        return self.a % 3 == 2 and self.b % 3 == 0

    def primary_associate(self) -> "Eis":
        """The unique unit multiple that is primary -- a field-only canonical
        associate (needs no curve order), complementary to the Frobenius pi_E."""
        for u in UNITS:
            c = u * self
            if c.is_primary():
                return c
        raise ValueError(f"{self} has no primary associate (divisible by tau?)")

    # --- misc ---------------------------------------------------------------
    def __eq__(self, o: object) -> bool:
        o = _coerce(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self) -> int:
        return hash((self.a, self.b))

    def __repr__(self) -> str:
        return f"({self.a}{self.b:+d}w)"


def _coerce(o: EisLike) -> "Eis":
    return o if isinstance(o, Eis) else Eis(o, 0)


ZERO, ONE, W = Eis(0, 0), Eis(1, 0), Eis(0, 1)
TAU = Eis(1, -1)                                       # 1 - w, the prime over 3
UNITS = [Eis(1), W, W * W, Eis(-1), -W, -(W * W)]      # {1, w, w^2, -1, -w, -w^2}
UNITS_NEG_W = [(-W) ** k for k in range(6)]            # mu_6 generator ordering


def eis_gcd(a: Eis, b: Eis) -> Eis:
    """Euclidean gcd in Z[omega] (norm-Euclidean: each step drops the norm by
    >= 3x, so it terminates). Defined up to units. gcd(a, 0) = a."""
    while not (b.a == 0 and b.b == 0):
        a, b = b, a % b
    return a
