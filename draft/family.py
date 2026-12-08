"""j=0 CM curve FAMILIES: the generative layer above a single `Curve`.

A j=0 pairing/CM family is a set of integer polynomials in a seed z:
    p(z) = F(z)/c        (the field prime)
    t(z)                 (the Frobenius trace; #E(z) = p(z) + 1 - t(z))
    r(z)                 (the large prime-order subgroup; optional)
tied by the CM equation 4p = t^2 + 3 f^2. The Frobenius factors over Z[omega]
as pi_E(z) = a(z) + f(z)*omega with a = (t+f)/2 and N(pi_E) = p -- the polynomial
Eisenstein factorization. A seed u picks a concrete `Curve`, where our per-curve
pi_E is just this polynomial evaluated at u.

What a Family adds over a single Curve: (1) the polynomial parameterization, and
(2) the Z[omega][z] Frobenius factorization. What it does NOT need (and we do not
build) is the FURTHER factorization of p(z) into low-degree NFS *tower* polynomials
-- that is attack-specific and unrelated to representing points. So a Family
integrates a curve family's definition; the tower side is the one piece that
genuinely differs (and only matters for number-field-sieve work).

References:
  BN:   P. S. L. M. Barreto, M. Naehrig. "Pairing-friendly elliptic curves of
        prime order." SAC 2005.
  BLS:  P. S. L. M. Barreto, B. Lynn, M. Scott. "Constructing elliptic curves
        with prescribed embedding degrees." SCN 2002 (Brezing-Weng r = Phi_k).
  j=0 Eisenstein (Z[omega]) factorization of the family prime polynomial and its
  use in building NFS tower polynomials (the "tower side" referenced above):
    G. Botrel. "Twisted Towers: Fully Costed Special Tower NFS Attacks on
    BLS12-381 and BN254." IACR ePrint 2026/2831. https://eprint.iacr.org/2026/2831
"""
from __future__ import annotations

from typing import Optional

from .eisenstein import Eis
from .curve import Curve, j0_order, _sextic_nonresidue

# An ascending-coefficient integer polynomial: coeffs[i] is the x^i coefficient.
Poly = list[int]


def _ev(coeffs: Poly, z: int) -> int:
    """Evaluate an ascending-coefficient integer polynomial at z."""
    return sum(c * z ** i for i, c in enumerate(coeffs))


class Family:
    def __init__(self, name: str, b: int, F: Poly, c: int, t: Poly,
                 r: Optional[Poly] = None, f: Optional[Poly] = None):
        self.name, self.b = name, b
        self.F, self.c, self.t, self.r, self.f = F, c, t, r, f

    def prime(self, u: int) -> int:
        Fu = _ev(self.F, u)
        if Fu % self.c:
            raise ValueError(f"F({u}) not divisible by c={self.c}; invalid seed")
        return Fu // self.c

    def trace(self, u: int) -> int:
        return _ev(self.t, u)

    def subgroup_order(self, u: int) -> Optional[int]:
        return _ev(self.r, u) if self.r is not None else None

    def embedding_degree(self, u: int) -> Optional[int]:
        """The embedding degree k = ord of p modulo r (smallest k with r | p^k-1;
        mu_r lives in F_{p^k}, the pairing target G_T). Because #E = p+1-t = 0
        mod r gives p = t-1 (mod r), k = ord of (t-1) mod r -- which the family
        fixes at the POLYNOMIAL level via r(z) | Phi_k(t(z)-1). (BLS12: r=Phi_12,
        t-1=z; BN: r | Phi_12(6z^2).) A generic j=0 curve has no such tie, so its
        k is ~#E and pairings are uncomputable."""
        p, r = self.prime(u), self.subgroup_order(u)
        if r is None:
            return None
        k, pk = 1, p % r
        while pk != 1:
            pk = pk * p % r
            k += 1
        return k

    def curve(self, u: int) -> Curve:
        """The concrete j=0 curve at seed u, with the SEXTIC TWIST b chosen so the
        actual order equals r = p + 1 - trace(u). The designed b (self.b) is correct
        at the standard seed; at other seeds the right twist is picked by matching the
        closed-form j0_order (O(1) per twist -- no scan). Curve re-derives pi_E."""
        p, r = self.prime(u), self.prime(u) + 1 - self.trace(u)
        g = _sextic_nonresidue(p)
        for i in range(6):                         # the six sextic twists b * g^i
            b = (self.b * pow(g, i, p)) % p
            if j0_order(p, b) == r:
                return Curve(p, b, r)
        raise ValueError(f"{self.name}: no sextic twist of b={self.b} has order {r} at u={u}")

    def pi_poly(self) -> list[Eis]:
        """The Frobenius pi_E(z) as Eis coefficients (ascending powers), a(z)+f(z)w
        with a=(t+f)/2. Needs the f-polynomial (the clean c=1 case)."""
        if self.f is None:
            raise ValueError(f"{self.name}: no f-polynomial (split-c family); "
                             "pi_E is computed per-seed by Curve instead")
        d = max(len(self.t), len(self.f))
        t = self.t + [0] * (d - len(self.t))
        f = self.f + [0] * (d - len(self.f))
        return [Eis((t[i] + f[i]) // 2, f[i]) for i in range(d)]

    def __repr__(self) -> str:
        return f"Family({self.name}, b={self.b}, deg F={len(self.F)-1}, c={self.c})"


# --- standard families (ascending coefficients) -----------------------------
# BN:  p = 36z^4+36z^3+24z^2+6z+1,  t = 6z^2+1,  f = 6z^2+4z+1,
#      r = 36z^4+36z^3+18z^2+6z+1,  b = 3   (Ethereum alt_bn128 / BN254)
BN254 = Family(
    "BN254", 3,
    F=[1, 6, 24, 36, 36], c=1, t=[1, 0, 6],
    r=[1, 6, 18, 36, 36], f=[1, 4, 6])

# BLS12: p = (z^6-2z^5+2z^3+z+1)/3,  t = z+1,  r = z^4-z^2+1,  b = 4
#        (split-3 case: the Eisenstein f = (2z^3-2z^2-z+1)/3 is integral only at
#         valid seeds z = 1 mod 3, so no integer f-polynomial -- Curve handles it.)
BLS12_381 = Family(
    "BLS12-381", 4,
    F=[1, 1, 0, 2, 0, -2, 1], c=3, t=[1, 1],
    r=[1, 0, -1, 0, 1])

STANDARD = {"BN254": BN254, "BLS12-381": BLS12_381}

# canonical seeds
SEEDS = {"BN254": 4965661367192848881,
         "BLS12-381": -0xd201000000010000}
