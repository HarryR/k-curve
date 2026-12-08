"""The scalar field F_ell = Z/#E as a destructuring context.

A point and a scalar both land in the one shared frame (notes 11-12); the scalar
side is the easy one to take apart, because F_ell carries TWO group laws at once
-- additive (Z/ell) and multiplicative (F_ell^*, order ell-1) -- plus their
interaction (the anharmonic / Moebius structure on P^1(F_ell)).

`ScalarField` holds the field-level data every decomposition needs -- the
factorization of ell-1, a multiplicative generator, lambda = glv_lambda, a default
Moebius move -- and the shared primitives (Pohlig-Hellman discrete log, Moebius
iteration). The decompositions themselves are the `destructors` module: each takes
`(ScalarField, x)` for a single element x in Z/ell, so the SAME function maps over a
scalar k and over each of a point's labels (s_x, s_y).
"""
from __future__ import annotations

from functools import cached_property
from math import gcd
from typing import TYPE_CHECKING, Optional

from ..curve import _prime_factors, _roots_of_unity

if TYPE_CHECKING:
    from ..curve import Curve


def _factorize(m: int) -> dict[int, int]:
    """n = prod q^e as {q: e}."""
    out: dict[int, int] = {}
    for q in _prime_factors(m):
        e = 0
        while m % q == 0:
            m //= q
            e += 1
        out[q] = e
    return out


class ScalarField:
    """F_ell = Z/#E, with ell prime. The destructuring context for scalars."""

    # A fixed, generic hyperbolic PSL2 move (trace 3, det 1); its point orbit
    # lengths vary with the point -- the dynamical coordinate. Override per call.
    DEFAULT_MOVE = (2, 1, 1, 1)

    def __init__(self, ell: int, lam: Optional[int] = None,
                 curve: Optional["Curve"] = None):
        self.ell = ell
        self.lam = lam            # glv_lambda (omega mod (pi-1)), if it exists
        self.curve = curve        # for glv_reduce, if available
        self._rootcache: dict[int, list[int]] = {}

    @classmethod
    def from_curve(cls, curve: "Curve") -> "ScalarField":
        lam = curve.glv_lambda() if gcd(curve.pi.b, curve.order) == 1 else None
        return cls(curve.order, lam=lam, curve=curve)

    # ---- multiplicative structure ------------------------------------------
    @cached_property
    def factors(self) -> dict[int, int]:
        """ell - 1 = prod q^e, the order of F_ell^*."""
        return _factorize(self.ell - 1)

    @cached_property
    def generator(self) -> int:
        """The smallest primitive root mod ell."""
        qs = set(self.factors)
        for g in range(2, self.ell):
            if all(pow(g, (self.ell - 1) // q, self.ell) != 1 for q in qs):
                return g
        raise ValueError(f"no primitive root mod {self.ell}")

    def roots_of_unity(self, m: int) -> list[int]:
        """[zeta^0, ..., zeta^(m-1)] for a primitive m-th root mod ell; m | ell-1."""
        roots = self._rootcache.get(m)
        if roots is None:
            roots = self._rootcache[m] = _roots_of_unity(self.ell, m)
        return roots

    def log(self, x: int) -> int:
        """Discrete log of x base `generator` in F_ell^*, via Pohlig-Hellman over
        the factorization of ell-1 (feasible when ell-1 is smooth -- toy sizes and
        structural use). Raises for x == 0."""
        x %= self.ell
        if x == 0:
            raise ValueError("0 has no multiplicative log")
        g, n = self.generator, self.ell - 1
        residues, moduli = [], []
        for q, e in self.factors.items():
            qe = q ** e
            # solve g^(d) = x in the q^e-part: lift digit by digit
            gamma = pow(g, n // q, self.ell)           # a q-th root of unity base
            d_q = 0
            xq = x
            for k in range(e):
                # current partial exponent target in the q-subgroup
                h = pow(xq, n // q ** (k + 1), self.ell)
                # find digit in [0, q): h == gamma^digit
                digit = 0
                acc = 1
                while acc != h:
                    acc = (acc * gamma) % self.ell
                    digit += 1
                    if digit > q:
                        raise ValueError("Pohlig-Hellman failed (non-prime ell?)")
                d_q += digit * q ** k
                xq = (xq * pow(g, (-digit * q ** k) % n, self.ell)) % self.ell
            residues.append(d_q % qe)
            moduli.append(qe)
        return _crt(residues, moduli)

    # ---- Moebius / PSL2(F_ell) structure -----------------------------------
    INF = None  # the point at infinity of P^1(F_ell)

    def moebius(self, move, x):
        """Apply (a,b,c,d) to x in P^1(F_ell); x or result may be INF (= None)."""
        a, b, c, d = move
        ell = self.ell
        if x is self.INF:
            return (a % ell) * pow(c, -1, ell) % ell if c % ell else self.INF
        num = (a * x + b) % ell
        den = (c * x + d) % ell
        if den == 0:
            return self.INF
        return num * pow(den, -1, ell) % ell

    def regime(self, move) -> str:
        """Conjugacy type of a PSL2(F_ell) move by its discriminant tr^2 - 4det:
        a non-residue -> elliptic, 0 -> parabolic, a nonzero residue -> hyperbolic."""
        a, b, c, d = move
        disc = ((a + d) ** 2 - 4 * (a * d - b * c)) % self.ell
        if disc == 0:
            return "parabolic"
        return "hyperbolic" if pow(disc, (self.ell - 1) // 2, self.ell) == 1 else "elliptic"


def _crt(residues, moduli) -> int:
    """Chinese remainder over pairwise-coprime moduli."""
    acc_r, acc_m = 0, 1
    for r, m in zip(residues, moduli):
        g = gcd(acc_m, m)
        assert (r - acc_r) % g == 0
        lcm = acc_m // g * m
        acc_r = (acc_r + acc_m * ((r - acc_r) // g * pow(acc_m // g, -1, m // g) % (m // g))) % lcm
        acc_m = lcm
    return acc_r
