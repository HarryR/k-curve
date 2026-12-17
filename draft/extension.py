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

from .gauss import GaussFrame, Zi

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
    length n), i.e. f = X^n + sum mod[i] X^i. Use X^2 + 1 for inert Gaussian
    quadratic fields and a seeded SymPy search for other degrees and primes."""
    if n == 1:
        return [0]
    if n == 2 and p % 4 == 3:
        return [1, 0]  # The class of X is the chosen square root of -1.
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

    def _nonsquare(self) -> "Fqe":
        """Deterministically sample a nonsquare in this coefficient model."""
        rng = random.Random(self.q)
        while True:
            candidate = self(_digits(rng.randrange(self.q), self.p, self.n))
            if not candidate.is_square():
                return candidate

    def __repr__(self) -> str:
        return f"Fq(p={self.p}, n={self.n})"


class Fqe:
    __slots__ = ("F", "c")

    def __init__(self, F: Fq, c: tuple[int, ...]):
        self.F, self.c = F, c

    def _require_same_field(self, o: "Fqe") -> None:
        if self.F is not o.F:
            raise ValueError("operands belong to different field instances")

    def __add__(self, o: "Fqe") -> "Fqe":
        self._require_same_field(o)
        p = self.F.p
        return Fqe(self.F, tuple((a + b) % p for a, b in zip(self.c, o.c)))

    def __sub__(self, o: "Fqe") -> "Fqe":
        self._require_same_field(o)
        p = self.F.p
        return Fqe(self.F, tuple((a - b) % p for a, b in zip(self.c, o.c)))

    def __neg__(self) -> "Fqe":
        p = self.F.p
        return Fqe(self.F, tuple((-a) % p for a in self.c))

    def __mul__(self, o: "Fqe") -> "Fqe":
        self._require_same_field(o)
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
        if self.F.q.bit_length() <= 128 or self.is_zero():
            return self ** (self.F.q - 2)
        # Avoid an extension-size exponentiation per affine addition.
        # SymPy takes descending coefficients without leading zeroes.
        from sympy.polys.domains import ZZ
        from sympy.polys.galoistools import gf_gcdex
        f = [1, *reversed(self.F.mod)]
        degree = max(i for i, a in enumerate(self.c) if a)
        a = list(reversed(self.c[:degree + 1]))
        inverse, _, gcd = gf_gcdex(a, f, self.F.p, ZZ)
        if gcd != [1]:
            raise ZeroDivisionError("nonunit in the coefficient model")
        return self.F([int(x) for x in reversed(inverse)])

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
        z = self.F._nonsquare()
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
    """Return psi_m for odd m or psi_m/y for even m, in ascending coefficients.

    For m prime to p its roots are the finite E[m] abscissae, with the
    E[2] abscissae excluded for even m. Degrees are (m^2-1)/2 and
    (m^2-4)/2 respectively.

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
class _J0Curve:
    """Point arithmetic for y^2 = x^3 + b in a specified field."""

    def __init__(self, F: Fq, b: Fqe):
        self.F = F
        self.n = F.n
        self.b = b

    def is_on(self, P: FqPoint) -> bool:
        if P is None:
            return True
        x, y = P
        return y * y == x * x * x + self.b

    def _require_gaussian_field(self) -> None:
        if self.n != 2 or self.F.p % 4 != 3 or self.F.mod != [1, 0]:
            raise ValueError("Gaussian framing requires F_p[I]/(I^2 + 1) with p = 3 mod 4")

    def gauss_frame(self, P: FqPoint) -> Optional[GaussFrame]:
        """Frame a point in the basis (1, I), using None for the identity."""
        self._require_gaussian_field()
        if P is None:
            return None
        if not self.is_on(P):
            raise ValueError("point is not on this extension curve")
        x, y = P
        return GaussFrame.from_fp2(Zi(*x.c), Zi(*y.c), self.F.p)

    def from_gauss_frame(self, frame: Optional[GaussFrame]) -> FqPoint:
        """Decode a Gaussian frame as a point on this curve in the basis (1, I)."""
        self._require_gaussian_field()
        if frame is None:
            return None
        x, y = frame.to_fp2(self.F.p)
        P = (self.F([x.a, x.b]), self.F([y.a, y.b]))
        if not self.is_on(P):
            raise ValueError("frame does not encode a point on this extension curve")
        return P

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

    def mul(self, k: int, P: FqPoint) -> FqPoint:
        """Scalar multiple over the extension (for checking a realized point's
        order against the known group order; not a dlog)."""
        k = int(k)
        if k < 0 and P is not None:
            P = (P[0], -P[1])
        R, Q, k = None, P, abs(k)
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q); k >>= 1
        return R


class ExtensionCurve(_J0Curve):
    """The base curve y^2 = x^3 + b over F_{p^n}."""

    def __init__(self, curve: Curve, n: int, *, field: Optional[Fq] = None):
        F = field if field is not None else Fq(curve.p, n)
        if F.p != curve.p or F.n != n:
            raise ValueError("field does not match the curve characteristic and extension degree")
        super().__init__(F, F.embed(curve.b))
        self.base = curve

    def embed(self, P: Point) -> FqPoint:
        """A base-field point (x,y) as an F_{p^n} point -- the inclusion
        E(F_p) -> E(F_{p^n}), same coordinates."""
        if P is None:
            return None
        return (self.F.embed(P[0]), self.F.embed(P[1]))

    def to_base(self, P: FqPoint) -> Point:
        """Invert embed on points rational over F_p in this field model."""
        if P is None:
            return None
        x, y = P
        if x.F is not self.F or y.F is not self.F:
            raise ValueError("point belongs to a different extension field")
        if any(x.c[1:]) or any(y.c[1:]):
            raise ValueError("point is not rational over the base field")
        xy = (x.c[0], y.c[0])
        if not self.base.on_curve(xy):
            raise ValueError("point is not on the base curve")
        return xy

    def order(self) -> int:
        """#E(F_{p^n}) = N(1 - pi^n) -- a theorem, not a scan."""
        return self.base.order_over(self.n)

    # --- Frobenius eigenline tooling (dlog-free), for ell prime to p split with
    #     DISTINCT eigenvalues: E[ell] = the two Frobenius eigenlines G_{r1}, G_{r2}.
    def frobenius(self, P: FqPoint) -> FqPoint:
        """The p-power Frobenius (x, y) -> (x^p, y^p), p = base characteristic. On
        E(F_{p^n}) it generates Gal(F_{p^n}/F_p); on E[ell] it acts as the integer
        matrix of Frobenius, diagonal on the eigenlines."""
        p = self.base.p
        return None if P is None else (P[0] ** p, P[1] ** p)

    def frobenius_eigenvalues(self, ell: int) -> tuple[int, int]:
        """Solve X^2 - t X + p modulo a prime ell different from p."""
        from sympy.ntheory import isprime, sqrt_mod

        if ell == self.base.p:
            raise ValueError("ell must be prime to the characteristic")
        if not isprime(ell):
            raise ValueError("ell must be prime")
        p, t = self.base.p % ell, self.base.t % ell
        # In characteristic 2, a nonzero constant term rules out two distinct roots.
        delta_root = None if ell == 2 else sqrt_mod((t * t - 4 * p) % ell, ell)
        if not delta_root:
            raise ValueError(f"Frobenius has no two distinct eigenvalues mod {ell}")
        half = (ell + 1) // 2
        r1, r2 = sorted(((t - delta_root) * half % ell, (t + delta_root) * half % ell))
        return r1, r2

    def _require_ell_torsion(self, P: FqPoint, ell: int) -> None:
        if not self.is_on(P) or self.mul(ell, P) is not None:
            raise ValueError("point must belong to E[ell] in this extension")

    def eigenvalue_of(self, P: FqPoint, ell: int) -> int:
        """For a nonzero P in E[ell] on a single Frobenius eigenline, the eigenvalue
        r with Frob(P) = [r]P. (Labels which line P is on; dlog-free.)"""
        if P is None:
            raise ValueError("the identity belongs to both eigenlines")
        roots = self.frobenius_eigenvalues(ell)
        self._require_ell_torsion(P, ell)
        fp = self.frobenius(P)
        for r in roots:
            if fp == self.mul(r, P):
                return r
        raise ValueError("P is not a Frobenius eigenvector mod ell")

    def eigen_component(self, P: FqPoint, ell: int, keep: int) -> FqPoint:
        """The component of P in E[ell] on the `keep` Frobenius eigenline, dlog-free:
        [(keep - drop)^{-1}] (Frob(P) - [drop]P), drop the other eigenvalue. The two
        components sum to P; this routes a mixed point to its line without a dlog."""
        r1, r2 = self.frobenius_eigenvalues(ell)
        if keep not in (r1, r2):
            raise ValueError("keep must be a Frobenius eigenvalue modulo ell")
        self._require_ell_torsion(P, ell)
        drop = r2 if keep == r1 else r1
        return self._project_eigenline(P, ell, keep, drop)

    def eigen_components(self, P: FqPoint, ell: int) -> tuple[FqPoint, FqPoint]:
        """Split a torsion point, in the order returned by frobenius_eigenvalues."""
        r1, r2 = self.frobenius_eigenvalues(ell)
        self._require_ell_torsion(P, ell)
        P1 = self._project_eigenline(P, ell, r1, r2)
        minus_P1 = None if P1 is None else (P1[0], -P1[1])
        return P1, self.add(P, minus_P1)

    def _project_eigenline(self, P: FqPoint, ell: int, keep: int, drop: int) -> FqPoint:
        inv = pow((keep - drop) % ell, -1, ell)
        return self.mul(inv, self.add(self.frobenius(P), self.mul((-drop) % ell, P)))

    def moore_determinant(self, P: FqPoint) -> "Fqe":
        """The Moore determinant D(P) = det[[x, y], [x^p, y^p]] = x y^p - x^p y
        (p = base characteristic). A Frobenius-EQUIVARIANT CM readout: D(Frob P) = D(P)^p
        and, for the CM map psi=[omega]: (x,y)->(beta x, y), D(psi P) = beta . D(P). So the
        CM orbit {P, psiP, psi^2 P} gets distinct values D, beta D, beta^2 D -- it resolves
        ORIENTATION (which no Frobenius-invariant statistic can). Vanishes iff x, y are
        F_p-linearly dependent. See draft/notes/42."""
        if P is None:
            raise ValueError("the identity has no Moore determinant")
        p = self.base.p
        x, y = P
        return x * y ** p - x ** p * y

    def rational_torsion_x_count(self, m: int) -> int:
        """Count roots of the division polynomial in this extension.

        Prime-to-characteristic indices use the curve's norm/GCD count.
        For even m prime to p this excludes the abscissae of E[2].
        Rational abscissae can have ordinates in a larger extension.
        """
        if m < 1:
            raise ValueError("torsion index must be positive")
        if m % self.F.p:
            return self.base.rational_torsion_x_count(m, self.n)
        return self._rational_torsion_x_count_polynomial(m)

    def _rational_torsion_x_count_polynomial(self, m: int) -> int:
        """Count roots by a polynomial GCD, including when the characteristic divides m."""
        p = self.F.p
        g = division_polynomial(self.base, m)
        if len(g) <= 1:
            return 0
        # X^{p^n} mod g over F_p[X], then gcd with g
        xq = _fp_xpow_mod([0, 1], p ** self.n, g, p)
        R = _fp_gcd(_fp_sub(xq, [0, 1], p), g, p)
        return len(_fp_trim(R)) - 1

    def torsion(self, m: int) -> list[tuple["Fqe", "Fqe"]]:
        """Lift division-polynomial roots to points over F_{p^n}.

        The result contains only roots with rational ordinates. For even m
        prime to p, the polynomial also omits the nonzero 2-torsion.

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

    # ---- the Tate pairing (Miller's algorithm) -----------------------------
    def _line(self, A: FqPoint, B: FqPoint, X: FqPoint) -> "Fqe":
        """(line through A,B at X) / (vertical through A+B at X) in F_{p^n}; the
        Miller line-ratio g_{A,B}(X). A vertical line (A = -B or a 2-torsion
        tangent) has no finite A+B, so returns just the vertical value x_X - x_A."""
        F = self.F
        xX, yX = X
        x1, y1 = A
        x2, y2 = B
        if A == B:
            if y1.is_zero():
                return xX - x1
            lam = (F.embed(3) * x1 * x1) * (F.embed(2) * y1).inv()
        elif x1 == x2:
            return xX - x1
        else:
            lam = (y2 - y1) * (x2 - x1).inv()
        x3 = lam * lam - x1 - x2
        return (yX - y1 - lam * (xX - x1)) * (xX - x3).inv()

    def _miller(self, m: int, P: FqPoint, X: FqPoint) -> "Fqe":
        """f_{m,P}(X): the Miller function (divisor m(P) - m(O)) evaluated at X."""
        F = self.F
        f = F.one()
        T = P
        for bit in bin(m)[3:]:
            f = f * f * self._line(T, T, X)
            T = self.add(T, T)
            if bit == '1':
                f = f * self._line(T, P, X)
                T = self.add(T, P)
        return f

    def _random_point(self) -> FqPoint:
        while True:
            x = self.F(tuple(random.randrange(self.F.p) for _ in range(self.n)))
            R = self.point_from_x(x)
            if R is not None:
                return R

    def tate_pairing(self, P: FqPoint, Q: FqPoint, m: Optional[int] = None) -> "Fqe":
        """The reduced Tate pairing t_m(P, Q) in mu_m <= F_{p^n}^*, via Miller's
        algorithm with an auxiliary-point divisor D_Q = (Q+S) - (S) and the final
        exponentiation (p^n - 1)/m. Bilinear, non-degenerate, dlog-free (no scalar).
        m defaults to #E(F_p) = pi-1 norm; requires m | p^n - 1 (i.e. n a multiple of
        the embedding degree ord_m(p), so mu_m <= F_{p^n}). Toy scale (needs F_{p^n})."""
        m = m or self.base.order
        if P is None or Q is None:
            return self.F.one()
        q = self.F.p ** self.n
        if (q - 1) % m != 0:
            raise ValueError(f"mu_{m} not in F_(p^{self.n}): need n a multiple of the "
                             f"embedding degree ord_{m}(p)")
        exp = (q - 1) // m
        for _ in range(32):                       # retry S on a divisor-support collision
            S = self._random_point()
            QS = self.add(Q, S)
            if QS is None:                        # S = -Q: Q+S = O, no finite eval; retry
                continue
            a = self._miller(m, P, QS)
            b = self._miller(m, P, S)
            if a.is_zero() or b.is_zero():
                continue
            return (a * b.inv()) ** exp
        raise RuntimeError("Tate pairing: no collision-free auxiliary point found")

    def weil_pairing(self, P: FqPoint, Q: FqPoint, m: Optional[int] = None) -> "Fqe":
        """The Weil pairing e_m(P, Q) in mu_m, as the antisymmetrised Tate pairing
        t(P,Q)/t(Q,P). Bilinear, ALTERNATING (e(P,P)=1), non-degenerate: e(P,Q)=1
        iff P, Q are linearly dependent in E[m]. This is the symplectic form on the
        2-D space E[m] -- the clean basis for symplectic coordinates."""
        return self.tate_pairing(P, Q, m) * self.tate_pairing(Q, P, m).inv()


def _digits(v: int, p: int, n: int) -> list[int]:
    d = []
    for _ in range(n):
        d.append(v % p); v //= p
    return d
