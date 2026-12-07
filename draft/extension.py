"""Pushing through the wall: real coordinates over F_{p^n} and on sextic twists.

The lattice-side transfers (counts, group structure, twist Frobenius) all live in
Z[omega] and are free at any size. This module REALIZES them as actual points:

  * Fq            -- the field F_{p^n} = F_p[X]/(f), f irreducible, full arithmetic
  * ExtensionCurve-- the same j=0 curve y^2 = x^3 + b over Fq. We never enumerate
                     the group (the order is the theorem N(1-pi^n), not a scan).
                     We realize only SPECIFIC points: embed(P) (a base point's
                     image), point_from_x (one sqrt), and -- the structural link --
                     torsion as roots of a division polynomial, which is what
                     group_structure(n) predicts is rational.
  * Twist.weierstrass (in curve.py via here) -- the concrete F_p curve matching a
                     Frobenius-level twist, via the closed-form j0_order.

Everything here is poly-time in log q and runs at cryptographic p: one Tonelli
sqrt per point, SEA-style root-finding of a small division polynomial for torsion
(bounded by the torsion index m and extension degree n, not by q). No O(q) scan.
"""
from __future__ import annotations

import random
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from .base import Point
    from .curve import Curve

# An F_p polynomial as ascending integer coeffs; an Fq point (x, y) or None.
FpPoly = list[int]
FqPoint = Optional[tuple["Fqe", "Fqe"]]
# An element A(x) + B(x)*y of R = F_p[x,y]/(y^2 - x^3 - b), as the pair (A, B).
RElt = tuple[FpPoly, FpPoly]
# An F_q polynomial as ascending Fq coeffs.
FqPoly = list["Fqe"]


# --- F_{p^n} = F_p[X]/(f) ----------------------------------------------------
def _poly_mulmod(a: FpPoly, b: FpPoly, mod: FpPoly, p: int) -> FpPoly:
    """Multiply two coefficient lists mod the monic poly `mod` (its lower coeffs,
    length n, so X^n = -sum mod[i] X^i) over F_p."""
    n = len(mod)
    r = [0] * (2 * n - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                r[i + j] = (r[i + j] + ai * bj) % p
    for d in range(len(r) - 1, n - 1, -1):            # reduce top down
        c = r[d]
        if c:
            r[d] = 0
            for i in range(n):
                r[d - n + i] = (r[d - n + i] - c * mod[i]) % p
    return r[:n]


def _find_irreducible(p: int, n: int) -> FpPoly:
    """A monic irreducible of degree n over F_p as its lower coeffs (ascending,
    length n), i.e. f = X^n + sum mod[i] X^i. Via sympy (seeded for a stable
    field across runs); any irreducible gives an isomorphic F_{p^n}."""
    if n == 1:
        return [0]
    from sympy.polys.galoistools import gf_irreducible
    from sympy.polys.domains import ZZ
    from sympy.core import random as srandom
    seed = p * 1000 + n
    st = random.getstate()
    random.seed(seed); srandom.seed(seed)
    try:
        hi2lo = gf_irreducible(n, p, ZZ)               # monic, high->low, len n+1
    finally:
        random.setstate(st)
    return [int(c) for c in reversed(hi2lo[1:])]        # drop leading 1, ascending


class Fq:
    """The field F_{p^n}. Elements are coefficient tuples (a0,...,a_{n-1})."""

    def __init__(self, p: int, n: int, mod: Optional[FpPoly] = None):
        self.p, self.n = p, n
        self.q = p ** n
        self.mod = mod if mod is not None else _find_irreducible(p, n)

    def __call__(self, coeffs) -> "Fqe":
        c = list(coeffs) + [0] * (self.n - len(coeffs))
        return Fqe(self, tuple(x % self.p for x in c[:self.n]))

    def embed(self, a: int) -> "Fqe":                  # scalar F_p -> Fq
        return self([a % self.p])

    def zero(self) -> "Fqe":
        return self([0])

    def one(self) -> "Fqe":
        return self([1])

    def __repr__(self) -> str:
        return f"Fq(p={self.p}, n={self.n})"


class Fqe:
    __slots__ = ("F", "c")

    def __init__(self, F: Fq, c: tuple[int, ...]):
        self.F, self.c = F, c

    def __add__(self, o: "Fqe") -> "Fqe":
        p = self.F.p
        return Fqe(self.F, tuple((a + b) % p for a, b in zip(self.c, o.c)))

    def __sub__(self, o: "Fqe") -> "Fqe":
        p = self.F.p
        return Fqe(self.F, tuple((a - b) % p for a, b in zip(self.c, o.c)))

    def __neg__(self) -> "Fqe":
        p = self.F.p
        return Fqe(self.F, tuple((-a) % p for a in self.c))

    def __mul__(self, o: "Fqe") -> "Fqe":
        return Fqe(self.F, tuple(_poly_mulmod(list(self.c), list(o.c), self.F.mod, self.F.p)))

    def __pow__(self, e: int) -> "Fqe":
        r, base = self.F.one(), self
        if e < 0:
            base, e = base.inv(), -e
        while e:
            if e & 1:
                r = r * base
            base = base * base
            e >>= 1
        return r

    def inv(self) -> "Fqe":
        return self ** (self.F.q - 2)                  # Fermat in Fq*

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)

    def is_square(self) -> bool:
        if self.is_zero():
            return True
        return (self ** ((self.F.q - 1) // 2)) == self.F.one()

    def sqrt(self) -> Optional["Fqe"]:
        """A square root in Fq (Tonelli-Shanks), or None if non-square."""
        if self.is_zero():
            return self.F.zero()
        if not self.is_square():
            return None
        q = self.F.q
        Q, S = q - 1, 0
        while Q % 2 == 0:
            Q //= 2; S += 1
        if S == 1:
            return self ** ((q + 1) // 4)
        # a quadratic non-residue z. Sample RANDOM field elements: ~half are
        # non-residues, so O(1) tries. (Scanning by index would walk all of F_p
        # first -- every F_p element is a square in an even-degree extension --
        # giving an O(p) search that never terminates at crypto size.)
        rng = random.Random(q)
        z = None
        while z is None:
            cand = self.F(_digits(rng.randrange(q), self.F.p, self.F.n))
            if not cand.is_zero() and not cand.is_square():
                z = cand
        M, c, t, R = S, z ** Q, self ** Q, self ** ((Q + 1) // 2)
        one = self.F.one()
        while not (t == one):
            i, t2 = 0, t
            while not (t2 == one):
                t2 = t2 * t2; i += 1
            b = c ** (2 ** (M - i - 1))
            M, c, t, R = i, b * b, t * b * b, R * b
        return R

    def __eq__(self, o: object) -> bool:
        return isinstance(o, Fqe) and self.c == o.c and self.F is o.F

    def __hash__(self) -> int:
        return hash(self.c)

    def __repr__(self) -> str:
        return f"Fqe{self.c}"


# --- division polynomials: F_p[x] whose roots are the m-torsion abscissae -----
# Computed in R = F_p[x,y]/(y^2 - f), f = x^3 + b (j=0, a=0), element = (A, B)
# meaning A(x) + B(x) y. Validated against the group law (every root P has [m]P=O).
def _fp_add(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
    return [(a[i] + b[i]) % p for i in range(n)]


def _fp_sub(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
    return [(a[i] - b[i]) % p for i in range(n)]


def _fp_scale(a: FpPoly, s: int, p: int) -> FpPoly:
    return [(c * s) % p for c in a]


def _fp_mul(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                r[i + j] = (r[i + j] + ai * bj) % p
    return r


def _fp_trim(a: FpPoly) -> FpPoly:
    while len(a) > 1 and a[-1] == 0:
        a = a[:-1]
    return a


def _fp_divexact(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    a = _fp_trim(a[:]); b = _fp_trim(b[:])
    q = [0] * max(1, len(a) - len(b) + 1)
    binv = pow(b[-1], -1, p)
    while len(a) >= len(b) and _fp_trim(a) != [0]:
        d = len(a) - len(b); c = (a[-1] * binv) % p; q[d] = c
        a = _fp_trim(_fp_sub(a, [0] * d + _fp_scale(b, c, p), p))
        if a == [0]:
            break
    return _fp_trim(q)


def _r_mul(r1: RElt, r2: RElt, f: FpPoly, p: int) -> RElt:
    (A1, B1), (A2, B2) = r1, r2
    A = _fp_add(_fp_mul(A1, A2, p), _fp_mul(_fp_mul(B1, B2, p), f, p), p)
    B = _fp_add(_fp_mul(A1, B2, p), _fp_mul(B1, A2, p), p)
    return (_fp_trim(A), _fp_trim(B))


def _r_sub(r1: RElt, r2: RElt, p: int) -> RElt:
    return (_fp_sub(r1[0], r2[0], p), _fp_sub(r1[1], r2[1], p))


def _r_cube(r: RElt, f: FpPoly, p: int) -> RElt:
    return _r_mul(_r_mul(r, r, f, p), r, f, p)


def _r_sq(r: RElt, f: FpPoly, p: int) -> RElt:
    return _r_mul(r, r, f, p)


def division_polynomial(curve: Curve, m: int) -> FpPoly:
    """The F_p polynomial (ascending coeffs) whose roots are the x-coordinates of
    the m-torsion E[m]\\{O}: psi_m for odd m, psi_m/y for even m. Degree
    (m^2-1)/2 (odd) or (m^2-4)/2 (even).

    j=0 ONLY (a = 0, y^2 = x^3 + b): the base psi_3, psi_4 and the ring f = x^3+b
    are the a=0 specialisations. This is deliberate -- the whole library is the
    j=0 family -- not a general-curve routine."""
    p, b = curve.p, curve.b
    f = [b % p, 0, 0, 1]
    inv2 = pow(2, -1, p)
    psi = {0: ([0], [0]), 1: ([1], [0]), 2: ([0], [2]),
           3: ([0, 12 * b % p, 0, 0, 3 % p], [0]),
           4: ([0], _fp_scale([(-8 * b * b) % p, 0, 0, 20 * b % p, 0, 0, 1], 4, p))}
    for k in range(5, m + 1):
        if k % 2 == 1:
            j = (k - 1) // 2
            psi[k] = _r_sub(_r_mul(psi[j + 2], _r_cube(psi[j], f, p), f, p),
                            _r_mul(psi[j - 1], _r_cube(psi[j + 1], f, p), f, p), p)
        else:
            j = k // 2
            br = _r_sub(_r_mul(psi[j + 2], _r_sq(psi[j - 1], f, p), f, p),
                        _r_mul(psi[j - 2], _r_sq(psi[j + 1], f, p), f, p), p)
            C, D = _r_mul(psi[j], br, f, p)            # C + D y == 2y * psi_k
            A = _fp_scale(D, inv2, p)                  # psi_k = D/2 + (C/f)/2 * y
            B = _fp_scale(_fp_divexact(C, f, p), inv2, p) if _fp_trim(C) != [0] else [0]
            psi[k] = (_fp_trim(A), _fp_trim(B))
    A, B = psi[m]
    return _fp_trim(A if m % 2 == 1 else B)


# --- F_q[X] polynomials, just enough for root-finding (toy scale) ------------
def _fqx_trim(a: FqPoly) -> FqPoly:
    while len(a) > 1 and a[-1].is_zero():
        a = a[:-1]
    return a


def _fqx_mul(a: FqPoly, b: FqPoly) -> FqPoly:
    F = a[0].F
    r = [F.zero()] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if not ai.is_zero():
            for j, bj in enumerate(b):
                r[i + j] = r[i + j] + ai * bj
    return _fqx_trim(r)


def _fqx_mod(a: FqPoly, b: FqPoly) -> FqPoly:
    a = _fqx_trim(a[:]); b = _fqx_trim(b)
    binv = b[-1].inv()
    while len(a) >= len(b) and not (len(a) == 1 and a[0].is_zero()):
        c = a[-1] * binv; d = len(a) - len(b)
        for i in range(len(b)):
            a[d + i] = a[d + i] - c * b[i]
        a = _fqx_trim(a)
        if len(a) < len(b):
            break
    return a


def _fqx_gcd(a: FqPoly, b: FqPoly) -> FqPoly:
    a, b = _fqx_trim(a), _fqx_trim(b)
    while not (len(b) == 1 and b[0].is_zero()):
        a, b = b, _fqx_mod(a, b)
    return a


def _fqx_powmod(base: FqPoly, e: int, mod: FqPoly) -> FqPoly:
    F = mod[0].F
    r = [F.one()]
    base = _fqx_mod(base, mod)
    while e:
        if e & 1:
            r = _fqx_mod(_fqx_mul(r, base), mod)
        base = _fqx_mod(_fqx_mul(base, base), mod); e >>= 1
    return r


def _fqx_sub(a: FqPoly, b: FqPoly) -> FqPoly:
    F = a[0].F
    n = max(len(a), len(b))
    a = a + [F.zero()] * (n - len(a)); b = b + [F.zero()] * (n - len(b))
    return _fqx_trim([a[i] - b[i] for i in range(n)])


def _fqx_divmod(a: FqPoly, b: FqPoly) -> tuple[FqPoly, FqPoly]:
    F = a[0].F
    a = _fqx_trim(a[:]); b = _fqx_trim(b)
    q = [F.zero()] * max(1, len(a) - len(b) + 1)
    binv = b[-1].inv()
    while len(a) >= len(b) and not (len(a) == 1 and a[0].is_zero()):
        c = a[-1] * binv; d = len(a) - len(b); q[d] = c
        for i in range(len(b)):
            a[d + i] = a[d + i] - c * b[i]
        a = _fqx_trim(a)
        if len(a) < len(b):
            break
    return _fqx_trim(q), a


def _fqx_monic(a: FqPoly) -> FqPoly:
    a = _fqx_trim(a); inv = a[-1].inv()
    return [c * inv for c in a]


def _fqx_roots(g: FqPoly, F: Fq) -> list["Fqe"]:
    """All F_q roots of g (toy scale): peel the Fq-rational part via
    gcd(g, X^q - X), then Cantor-Zassenhaus degree-1 splitting."""
    g = _fqx_trim(g[:])
    if len(g) <= 1:
        return []
    g = _fqx_monic(g)
    X = [F.zero(), F.one()]
    h = _fqx_gcd(_fqx_sub(_fqx_powmod(X, F.q, g), X), g)   # prod (X - r), r in Fq
    h = _fqx_trim(h)
    if len(h) <= 1:
        return []
    rng = random.Random(F.q)
    out = []
    stack = [_fqx_monic(h)]
    while stack:
        f = stack.pop()
        if len(f) == 2:                                    # X - r  (monic)
            out.append(F.zero() - f[0]); continue
        while True:
            c = F(_digits(rng.randrange(F.q), F.p, F.n))
            t = _fqx_sub(_fqx_powmod(_fqx_sub([c], [F.zero(), F.one()]),
                                     (F.q - 1) // 2, f), [F.one()])
            d = _fqx_gcd(f, t)
            if 1 < len(d) < len(f):
                stack.append(_fqx_monic(d))
                stack.append(_fqx_monic(_fqx_divmod(f, d)[0]))
                break
    return out


# --- F_p[X] remainder / gcd / X^e mod g (scalable: binary exp) ---------------
def _fp_mod(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    a = _fp_trim(a[:]); b = _fp_trim(b)
    binv = pow(b[-1], -1, p)
    while len(a) >= len(b) and _fp_trim(a) != [0]:
        c = (a[-1] * binv) % p; d = len(a) - len(b)
        a = _fp_trim(_fp_sub(a, [0] * d + _fp_scale(b, c, p), p))
        if a == [0]:
            break
    return a


def _fp_gcd(a: FpPoly, b: FpPoly, p: int) -> FpPoly:
    a, b = _fp_trim(a), _fp_trim(b)
    while b != [0]:
        a, b = b, _fp_mod(a, b, p)
    return a


def _fp_xpow_mod(base: FpPoly, e: int, mod: FpPoly, p: int) -> FpPoly:
    r = [1]
    base = _fp_mod(base, mod, p)
    while e:
        if e & 1:
            r = _fp_mod(_fp_mul(r, base, p), mod, p)
        base = _fp_mod(_fp_mul(base, base, p), mod, p); e >>= 1
    return r


# --- the j=0 curve over Fq (field-agnostic group law) ------------------------
class ExtensionCurve:
    """y^2 = x^3 + b over F_{p^n}, b the base curve's coefficient embedded."""

    def __init__(self, curve: Curve, n: int):
        self.base: Curve = curve
        self.n = n
        self.F = Fq(curve.p, n)
        self.b = self.F.embed(curve.b)

    def is_on(self, P: FqPoint) -> bool:
        if P is None:
            return True
        x, y = P
        return y * y == x * x * x + self.b

    def embed(self, P: Point) -> FqPoint:
        """A base-field point (x,y) as an F_{p^n} point -- the inclusion
        E(F_p) -> E(F_{p^n}), same coordinates."""
        if P is None:
            return None
        return (self.F.embed(P[0]), self.F.embed(P[1]))

    def point_from_x(self, x) -> FqPoint:
        """An E(Fq) point with abscissa x (either sign of y), or None."""
        x = x if isinstance(x, Fqe) else self.F.embed(x)
        rhs = x * x * x + self.b
        y = rhs.sqrt()
        return None if y is None else (x, y)

    def add(self, P: FqPoint, Q: FqPoint) -> FqPoint:
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if y1 == -y2:                              # P + (-P) (incl. y = 0)
                return None
            three = self.F.embed(3); two = self.F.embed(2)   # doubling (y1 = y2 != 0)
            m = (three * x1 * x1) * (two * y1).inv()
        else:
            m = (y2 - y1) * (x2 - x1).inv()
        x3 = m * m - x1 - x2
        y3 = m * (x1 - x3) - y1
        return (x3, y3)

    def order(self) -> int:
        """#E(F_{p^n}) = N(1 - pi^n) -- a theorem, not a scan."""
        return self.base.order_over(self.n)

    def mul(self, k: int, P: FqPoint) -> FqPoint:
        """Scalar multiple over the extension (for checking a realized point's
        order against the known group order; not a dlog)."""
        R, Q, k = None, P, int(k)
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q); k >>= 1
        return R

    def rational_torsion_x_count(self, m: int) -> int:
        """How many of E[m]'s abscissae are F_{p^n}-rational: deg of
        gcd(psi_m, X^{p^n} - X) over F_p[X]. Scalable (F_p[X], small degree,
        binary exponentiation) -- this is the structural quantity that
        group_structure(n) predicts, not a scan. Full E[m] is rational
        (all m^2 points) iff this equals deg(psi_m) iff m | d1(n)."""
        p = self.F.p
        g = division_polynomial(self.base, m)
        if len(g) <= 1:
            return 0
        # X^{p^n} mod g over F_p[X], then gcd with g
        xq = _fp_xpow_mod([0, 1], p ** self.n, g, p)
        R = _fp_gcd(_fp_sub(xq, [0, 1], p), g, p)
        return len(_fp_trim(R)) - 1

    def torsion(self, m: int) -> list[tuple["Fqe", "Fqe"]]:
        """The actual E[m]\\{O} points rational over F_{p^n}, as real coordinates
        (toy scale: finds the F_q roots of psi_m, then lifts each with a sqrt).
        Realizes the torsion that rational_torsion_x_count / group_structure
        predict. Returns a list of (x, y) in F_{p^n}.

        Scalable in log q (SEA-style): cost ~ deg(psi_m)^2 . n . log q field ops,
        so it is bounded by the torsion index m (deg psi_m ~ m^2/2) and the
        extension degree n, NOT by q -- it runs at cryptographic p."""
        if (m * m) // 2 > 50_000 or self.n > 100:
            raise ValueError("torsion m or extension degree n too large "
                             "(deg psi_m ~ m^2/2); this is poly in log q but not in m, n")
        g = [self.F.embed(c) for c in division_polynomial(self.base, m)]
        pts = []
        for xr in _fqx_roots(g, self.F):
            P = self.point_from_x(xr)
            if P is not None:
                pts.append(P)
                xr2, yr = P
                if not yr.is_zero():
                    pts.append((xr2, -yr))
        return pts


def _digits(v: int, p: int, n: int) -> list[int]:
    d = []
    for _ in range(n):
        d.append(v % p); v //= p
    return d
