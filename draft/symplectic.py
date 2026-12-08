"""Symplectic navigation of E[ell] -- the two coordinate systems joined.

E[ell] is a 2-D symplectic F_ell-space with form the Weil pairing (extension.py).
A `TorsionNavigator` fixes a symplectic basis {G, R}: G generates the Lagrangian
E(F_p) (Frobenius eigenvalue 1), R a certified complement over F_{p^k}
(k = ord_ell(p)). It then gives every point of E[ell] two faces:

  * the SYMPLECTIC / dual coordinate (a, b) with P = [a]G + [b]R, read off the Weil
    pairing: e(P,R)=zeta^a, e(P,G)=e(R,G)^b (zeta = e(G,R));
  * for a point of the Lagrangian E(F_p), the FIELD-side `frame` -- its address in
    the Eisenstein CF tree (frame.py), dlog-free.

The structural navigation -- independence, Lagrangian membership, linear-relation
testing, and *finding* a complement/independent point -- is all dlog-free. The
explicit (a, b) decoding needs a discrete log in mu_ell (here a toy table; at scale
this is MOV / the discrete log, note 19). So the navigator CERTIFIES and STRUCTURES
blindly, and only *decodes* the scalar coordinate at toy scale -- the honest split of
notes 14-19, now held in one object.

Toy scale (needs F_{p^k}); pairing-friendly families (BN254/BLS12, family.py) are the
at-size target.
"""
from __future__ import annotations

from typing import Optional

from .curve import Curve
from .extension import ExtensionCurve, FqPoint
from .frame import Frame


def embedding_degree(p: int, ell: int) -> int:
    """k = ord_ell(p): the least k with ell | p^k - 1 (so mu_ell <= F_{p^k})."""
    k, pk = 1, p % ell
    while pk != 1:
        pk = (pk * p) % ell
        k += 1
    return k


def _base_generator(curve: Curve) -> tuple[int, int]:
    try:
        return curve.generator().xy()
    except Exception:
        return curve.all_points()[0]            # toy: first affine point (prime order => generator)


class TorsionNavigator:
    """A symplectic basis {G, R} of E[ell] + the Weil pairing: dlog-free structural
    navigation of E[ell], toy-scale symplectic coordinates, and the field-side frame
    of the Lagrangian E(F_p)."""

    DLOG_CAP = 10 ** 6             # build the mu_ell decode table only below this

    def __init__(self, curve: Curve, m: Optional[int] = None,
                 G: Optional[FqPoint] = None, R: Optional[FqPoint] = None):
        self.curve = curve
        self.ell = m or curve.order
        self.k = embedding_degree(curve.p, self.ell)
        self.EC = ExtensionCurve(curve, self.k)
        self.one = self.EC.F.one()
        self.G = G if G is not None else self.EC.embed(_base_generator(curve))
        self.R = R if R is not None else self._complement()
        self.zeta = self.weil(self.G, self.R)              # a primitive ell-th root
        self._dlog = ({self.zeta ** a: a for a in range(self.ell)}   # mu_ell decode table
                      if self.ell <= self.DLOG_CAP else None)        # None at crypto scale

    # ---- the pairing ------------------------------------------------------- #
    def weil(self, P: FqPoint, Q: FqPoint) -> "object":
        return self.EC.weil_pairing(P, Q, self.ell)

    def _complement(self) -> FqPoint:
        """A certified complement R (independent of G) in E[ell], by COFACTOR
        CLEARING: [#E(F_{p^k}) / ell^v] of a random point lands in the ell-Sylow
        (= E[ell] here), then certify independence with the pairing. Scalable --
        no torsion-polynomial factoring, works at crypto size."""
        ell, N = self.ell, self.EC.order()
        v, M = 0, self.EC.order()
        while M % ell == 0:
            M //= ell
            v += 1
        h = N // ell ** v                                  # prime-to-ell cofactor
        for _ in range(200):
            R = self.EC.mul(h, self.EC._random_point())
            if R is None or self.EC.mul(ell, R) is not None:
                continue                                   # need order dividing ell
            if self.weil(self.G, R) != self.one:           # independent of G
                return R
        raise ValueError("no complement found (check ell prime, k correct)")

    # ---- dlog-free structural navigation ----------------------------------- #
    def independent(self, P: FqPoint, Q: FqPoint) -> bool:
        """{P, Q} spans E[ell]  <=>  e(P,Q) != 1. Blind (no scalar)."""
        return self.weil(P, Q) != self.one

    def in_lagrangian(self, P: FqPoint) -> bool:
        """P lies in E(F_p) = <G>  <=>  b-coordinate 0  <=>  e(P,G) == 1. Blind."""
        return self.weil(P, self.G) == self.one

    def dependent(self, P: FqPoint, Q: FqPoint) -> bool:
        """P, Q on a common line (one is a multiple of the other). Blind."""
        return self.weil(P, Q) == self.one

    # ---- encode (needs scalars) / decode (toy dlog) ------------------------ #
    def point(self, a: int, b: int) -> FqPoint:
        """Encode (a, b) -> [a]G + [b]R. Forward; uses the scalars, no dlog."""
        return self.EC.add(self.EC.mul(a, self.G), self.EC.mul(b, self.R))

    def coords(self, P: FqPoint) -> tuple[int, int]:
        """Decode P -> (a, b) with P = [a]G + [b]R, via the Weil pairing.
        e(P,R)=zeta^a and e(P,G)=zeta^{-b}; the dlog in mu_ell is a TOY table lookup
        (= MOV / the discrete log at scale -- note 19). Raises when ell > DLOG_CAP:
        decoding the coordinate IS the discrete log, infeasible at crypto scale."""
        if self._dlog is None:
            raise ValueError(f"ell={self.ell} > DLOG_CAP: decoding (a,b) is the discrete "
                             "log (MOV); structural navigation stays dlog-free")
        a = self._dlog[self.weil(P, self.R)]
        b = (-self._dlog[self.weil(P, self.G)]) % self.ell
        return a, b

    # ---- the field-side face (dlog-free) ----------------------------------- #
    def frame(self, P: FqPoint) -> Frame:
        """The Eisenstein-CF frame of a LAGRANGIAN point (its field-side address in
        P^1(Z[omega]), dlog-free). Raises if P has a nonzero R-component (then P is
        over F_{p^k}, not a base-field point)."""
        if not self.in_lagrangian(P):
            raise ValueError("point is not in the Lagrangian E(F_p); no base-field frame")
        if P is None:
            raise ValueError("identity has no frame")
        x, y = P
        xy = (x.c[0] % self.curve.p, y.c[0] % self.curve.p)   # lower F_{p^k} -> F_p coords
        return Frame.from_xy(self.curve, xy)

    def __repr__(self) -> str:
        return f"TorsionNavigator(ell={self.ell}, k={self.k}, p={self.curve.p})"
