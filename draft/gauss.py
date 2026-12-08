"""Gaussian integers Z[i] and their canonical continued-fraction frame -- the Q(i)
counterpart of eisenstein.py / eis_canon.py / frame.py.

Why this module exists (note 52). The rank-4 torus Z[zeta_12] decomposes by
Gal(Q(zeta_12)/Q) = (Z/2)^2 into three quadratic subfields: Q(omega) (CM units mu_6,
the frame), Q(sqrt 3) (the Pell unit eps=2+sqrt3, infinite-order -> NO frame, note
20/50), and Q(i) (the i-direction / crossing / quartic twist, note 28/29). Q(i) = Z[i]
is norm-Euclidean with FINITE units mu_4, so -- unlike the Pell direction -- it DOES
admit a faithful canonical frame. The earlier "the torus is frame-blocked" was only the
Q(sqrt 3) obstruction; this is the buildable Q(i) half.

Z[i]: a+bi, i^2=-1; norm a^2+b^2; units mu_4={1,i,-1,-i}; Voronoi cell = the unit square
(round each coordinate). The canonical (prefix-closed) address ports the eis_canon
reversal trick verbatim with mu_4 and the square in place of mu_6 and the hexagon:
a word is canonical iff rho_k = q_{k-1}/q_k lies in the half-open square for all k>=1.
Ties: open edge -> keep the remainder with cross>0 (mu_4-invariant); corner (both
coords half-integer, N(a1)=2) -> decided at k=1 by A1_SMALL.

Z[zeta_12] = Z[i].1 (+) Z[i].zeta  (since zeta^2 = 1 + i*zeta and zeta^3 = i), so every
torus element has EXACT Gaussian coordinates (g0, g1) and a Gaussian slope (g0:g1) in
P^1(Z[i]); z12_to_gauss / Z12.gauss_coords expose it (see Torus).

Operational scope (honest): this frames the Q(i)/crossing DIRECTION of a torus move
dlog-free; it does NOT realise the point-level G1<->G2 crossing, which stays ECDLP-grade
(notes 29, 32).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Optional

Vec = tuple["Zi", "Zi"]
Fold = tuple["Zi", "Zi", "Zi", "Zi"]


class Zi:
    """A Gaussian integer a + b*i, i^2 = -1."""

    __slots__ = ("a", "b")

    def __init__(self, a: int, b: int = 0):
        self.a, self.b = int(a), int(b)

    def __add__(self, o: "ZiLike") -> "Zi":
        o = _c(o)
        return Zi(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o: "ZiLike") -> "Zi":
        o = _c(o)
        return Zi(self.a - o.a, self.b - o.b)

    def __rsub__(self, o: "ZiLike") -> "Zi":
        return _c(o) - self

    def __neg__(self) -> "Zi":
        return Zi(-self.a, -self.b)

    def __mul__(self, o: "ZiLike") -> "Zi":
        o = _c(o)
        return Zi(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def conj(self) -> "Zi":
        return Zi(self.a, -self.b)

    def norm(self) -> int:
        return self.a * self.a + self.b * self.b

    def round_div(self, o: "ZiLike") -> "Zi":
        """Nearest Gaussian integer to self/o (the 9 lattice points around the rounded
        quotient, by the square norm)."""
        o = _c(o)
        n = o.norm()
        num = self * o.conj()
        fa, fb = Fraction(num.a, n), Fraction(num.b, n)
        ra, rb = round(fa), round(fb)
        best = None
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                ca, cb = ra + da, rb + db
                ex, ey = fa - ca, fb - cb
                d = ex * ex + ey * ey
                if best is None or d < best[0]:
                    best = (d, Zi(ca, cb))
        return best[1]

    def __mod__(self, o: "ZiLike") -> "Zi":
        o = _c(o)
        return self - self.round_div(o) * o

    def __truediv__(self, o: "ZiLike") -> "Zi":
        """Exact division in Z[i]; raises if not divisible."""
        o = _c(o)
        n = o.norm()
        q = self * o.conj()
        if q.a % n or q.b % n:
            raise ValueError(f"{o} does not divide {self}")
        return Zi(q.a // n, q.b // n)

    def divides(self, o: "ZiLike") -> bool:
        o = _c(o)
        n = self.norm()
        q = o * self.conj()
        return q.a % n == 0 and q.b % n == 0

    def __eq__(self, o: object) -> bool:
        o = _c(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self) -> int:
        return hash((self.a, self.b))

    def __repr__(self) -> str:
        return f"({self.a}{self.b:+d}i)"


ZiLike = "Zi | int"

ZERO, ONE, I = Zi(0, 0), Zi(1, 0), Zi(0, 1)
UNITS = [Zi(1, 0), Zi(0, 1), Zi(-1, 0), Zi(0, -1)]            # mu_4 = i^k
A1_SMALL = {Zi(1, 1), Zi(1, -1), Zi(-1, 1), Zi(-1, -1)}       # corner digits (N=2 = mu_4 . (1+i))


def _c(o: "ZiLike") -> "Zi":
    return o if isinstance(o, Zi) else Zi(o, 0)


def _cross(x: Zi, y: Zi) -> int:
    return x.a * y.b - x.b * y.a                              # Im(conj(x)*y)


def _exact_div(x: Zi, y: Zi) -> Zi:
    n = y.norm()
    c = x * y.conj()
    return Zi(c.a // n, c.b // n)


def _nearest(al: Zi, be: Zi) -> list[tuple[Zi, Zi]]:
    """All q minimising N(al - q*be), as (q, rem); length 1 (interior), 2 (edge), 4 (corner)."""
    n = be.norm()
    num = al * be.conj()
    fa, fb = Fraction(num.a, n), Fraction(num.b, n)
    ra, rb = round(fa), round(fb)
    best, out = None, []
    for da in (-1, 0, 1):
        for db in (-1, 0, 1):
            q = Zi(ra + da, rb + db)
            r = al - q * be
            nr = r.norm()
            if best is None or nr < best:
                best, out = nr, [(q, r)]
            elif nr == best:
                out.append((q, r))
    return out


def _rdiv(al: Zi, be: Zi) -> Zi:
    return _nearest(al, be)[0][0]


def _cf_word(al: Zi, be: Zi) -> list[Zi]:
    w = []
    while be != ZERO:
        q = _rdiv(al, be)
        w.append(q)
        al, be = be, al - q * be
    return w


def _fold(word: list[Zi]) -> Fold:
    """Product of [[a,1],[1,0]]; returns (A,B,C,D). Slope=(A,C); prev convergent=(B,D)."""
    A, B, C, D = ONE, ZERO, ZERO, ONE
    for q in word:
        A, B, C, D = A * q + B, A, C * q + D, C
    return A, B, C, D


def _gcd(x: Zi, y: Zi) -> Zi:
    while y != ZERO:
        x, y = y, x - _rdiv(x, y) * y
    return x


def _finish(bs: list[Zi], X: Vec, Y: Vec) -> list[Zi]:
    q0, eps = X[1], Y[0]
    mu = _exact_div(eps, q0)
    word = [_exact_div(X[0], q0)]
    for k, b in enumerate(reversed(bs), start=1):
        word.append(b * mu if k % 2 == 0 else _exact_div(b, mu))
    return word


def _descend(X: Vec, Y: Vec, bs: list[Zi], drop: bool) -> Optional[list[Zi]]:
    while Y[1] != ZERO:
        cands = _nearest(X[1], Y[1])
        if len(cands) == 2 and _cross(cands[0][1], cands[1][1]) != 0:
            (q1, r1), (q2, r2) = cands
            b = q1 if _cross(r1, r2) > 0 else q2
        elif len(cands) == 1:
            b = cands[0][0]
        else:                                                 # corner: decided by a1
            for b, _ in cands:
                R = (X[0] - b * Y[0], X[1] - b * Y[1])
                w = _descend(Y, R, bs if drop else bs + [b], False)
                if w is not None and (w[1].norm() > 2 or w[1] in A1_SMALL):
                    return w
            return None
        R = (X[0] - b * Y[0], X[1] - b * Y[1])
        if not drop:
            bs = bs + [b]
        drop = False
        X, Y = Y, R
    return _finish(bs, X, Y)


def address(p: Zi, q: Zi) -> list[Zi]:
    """Canonical word of the slope p/q in P^1(Z[i]). One xgcd + one Euclid, O(log N(q))."""
    if q == ZERO:
        return []
    g = _gcd(p, q)
    v = (_exact_div(p, g), _exact_div(q, g))
    _, B, _, D = _fold(_cf_word(*v))
    return _descend((B, D), v, [], True)


def child_ok(M: Fold, a: Zi, depth: int) -> bool:
    """Is word+[a] canonical, given M=_fold(canonical word) of length depth? O(1)."""
    if depth == 0:
        return True
    if a.norm() < 2:
        return False
    if depth == 1:
        return a.norm() > 2 or a in A1_SMALL
    if a.norm() > 2:
        return True
    A, B, C, D = M
    r1, qn = C, C * a + D
    for u in UNITS:
        r2 = r1 - u * qn
        d = r2.norm() - r1.norm()
        if d < 0 or (d == 0 and _cross(r1, r2) <= 0):
            return False
    return True


def is_canonical(word: list[Zi]) -> bool:
    M: Fold = (ONE, ZERO, ZERO, ONE)
    for k, a in enumerate(word):
        if not child_ok(M, a, k):
            return False
        M = _fold(word[:k + 1])
    return True


def z12_to_gauss(c: tuple[int, int, int, int]) -> Vec:
    """Z[zeta_12] element c0+c1 z+c2 z^2+c3 z^3 in the Z[i]-module basis {1, zeta}:
    using zeta^2 = 1 + i*zeta and zeta^3 = i,  U = g0.1 + g1.zeta with
    g0 = (c0+c2) + c3 i,  g1 = c1 + c2 i.  Exact (no denominators)."""
    c0, c1, c2, c3 = c
    return Zi(c0 + c2, c3), Zi(c1, c2)


def _bal(c: int, p: int) -> int:
    c %= p
    return c - p if c > p // 2 else c


def lift_fp2(x: Zi, p: int) -> Zi:
    """xi_i: F_{p^2} = Z[i]/(p) (p = 3 mod 4, p inert in Z[i]) -> Z[i], the balanced
    minimal-norm representative. The degree-2-residue analogue of Curve.lift (which is
    mod the degree-1 split prime pi of Z[omega]). mu_4-equivariant: xi_i(u*x) = u*xi_i(x)
    for u in mu_4 (units preserve the balanced rep)."""
    return Zi(_bal(x.a, p), _bal(x.b, p))


@dataclass(frozen=True)
class GaussFrame:
    """The faithful Q(i) datum of a Gaussian vector v = (v0, v1): canonical direction
    word W + the EXACT scalar s, with v = s * p(W) (p(W) = canonical primitive of
    fold(W)). The Q(i) counterpart of frame.Frame, same algebra: s = delta * det(v, r)
    (delta = (-1)^len W, r = previous convergent) absorbs the unit, so .vector recovers
    (v0, v1) exactly -- nothing forgotten."""
    word: tuple[Zi, ...]
    s: Zi

    @classmethod
    def from_vector(cls, v0: Zi, v1: Zi) -> "GaussFrame":
        if v0 == v1 == ZERO:
            return cls((), ZERO)  # The zero vector has no direction.
        g = _gcd(v0, v1)
        W = address(_exact_div(v0, g), _exact_div(v1, g))
        _, B, _, D = _fold(W)
        delta = Zi((-1) ** len(W))
        s = delta * (v0 * D - v1 * B)                # v = s * p(W); delta^2 = 1
        return cls(tuple(W), s)

    # from_slope is an alias: a slope (p:q) is just the vector (p, q).
    from_slope = from_vector

    @classmethod
    def from_z12(cls, c: tuple[int, int, int, int]) -> "GaussFrame":
        """Frame the Q(i)/crossing direction of a torus element (its Z[i]-slope)."""
        return cls.from_vector(*z12_to_gauss(c))

    @classmethod
    def from_fp2(cls, x: Zi, y: Zi, p: int) -> "GaussFrame":
        """Frame a point (x, y) of a j=0 curve over F_{p^2} = Z[i]/(p) (p = 3 mod 4):
        lift both coordinates into Z[i], then from_vector. The surface/Weil-restriction
        point frame (note 29's Res_{F_{p^2}/F_p}E'), the degree-2 analogue of
        Frame.from_xy over F_p. dlog-free; frames the surface point, does not cross it."""
        if p < 3 or p % 4 != 3:
            raise ValueError("the Gaussian model of F_{p^2} requires p = 3 mod 4")
        return cls.from_vector(lift_fp2(x, p), lift_fp2(y, p))

    def to_fp2(self, p: int) -> Vec:
        """Reduce the exact vector to coordinates in Z[i]/(p), p = 3 mod 4."""
        if p < 3 or p % 4 != 3:
            raise ValueError("the Gaussian model of F_{p^2} requires p = 3 mod 4")
        x, y = self.vector
        return Zi(x.a % p, x.b % p), Zi(y.a % p, y.b % p)

    @property
    def content(self) -> Zi:
        return self.s

    def depth(self) -> int:
        return len(self.word)

    @property
    def slope(self) -> Vec:
        """The canonical primitive direction p(W) = (A, C) in P^1(Z[i])."""
        if self.s == ZERO:
            raise ValueError("the zero vector has no direction")
        A, _, C, _ = _fold(list(self.word))
        return A, C

    @property
    def vector(self) -> Vec:
        """The EXACT vector v = s * p(W) -- faithful (recovers (v0, v1))."""
        A, _, C, _ = _fold(list(self.word))
        return self.s * A, self.s * C
