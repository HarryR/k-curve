"""CMTrace: the XTR trace coordinate and ladder -- a compressed-arithmetic LAYER over
TorsionNavigator (kept off symplectic.py so the navigator core stays minimal).

On a j=0 CM curve with embedding degree k (6 | k; deployment k = 12), fix a nonzero
Q in G2 (the eigenvalue-p Frobenius line). For P in G1, with t = e(P, Q) the Weil
pairing, the CM-orbit trace is

    S(P) = t + t^{p^{k/3}} + t^{p^{2k/3}}  =  Tr_{F_{p^k} / F_{p^{k/3}}}(t)   in F_{p^{k/3}}

(for k = 12: t + t^{p^4} + t^{p^8} = Tr_{F_{p^12}/F_{p^4}}(t) in F_{p^4}). This is the
XTR trace representation of the pairing value (draft/notes/35), with:

  * trace(P)            -- compute S(P) by ONE pairing (orbit-invariant: S(P)=S(psiP)).
  * trace_ladder(S, m)  -- S([m]P) from S alone in O(log m), NO pairings, via the XTR
                           double-and-add on the triple (c_{n-1}, c_n, c_{n+1}) using the
                           step formulas verified in draft/notes/37.
  * orbit_equal(P, P')  -- for P, P' in G1, S(P)==S(P') iff P' in {P, psiP, psi^2 P}
                           (draft/notes/35); orbit_cubic gives X^3 - S X^2 + S^q X - 1.

Everything after the one pairing is arithmetic in F_{p^{k/3}}: a compressed, dlog-free
scalar-multiplication operator on the CM-orbit quotient. See draft/notes/35, 37.
"""
from __future__ import annotations

from typing import Optional

from .extension import Fqe, FqPoint
from .symplectic import TorsionNavigator


class CMTrace:
    """XTR trace coordinate + ladder over a TorsionNavigator (needs 6 | k)."""

    __slots__ = ("nav", "EC", "F", "p", "k", "ell", "q", "_e1", "_e2", "_beta", "Q",
                 "_eta", "_inv3")

    def __init__(self, nav: TorsionNavigator, Q: Optional[FqPoint] = None):
        self.nav = nav
        self.EC = nav.EC
        self.F = self.EC.F
        self.p, self.k, self.ell = nav.curve.p, nav.k, nav.ell
        if self.k % 6:
            raise ValueError(
                f"CMTrace needs 6 | embedding degree k (got k={self.k}): the order-3 "
                "CM-orbit trace lives where 3|k and the XTR conjugation at k/6 "
                "(deployment k=12). toy(7,3) has k=12; toy(13,7) has k=2 (unsupported).")
        p, k = self.p, self.k
        self.q = p ** (k // 6)                       # XTR base: conjugation z -> z^q on F_{p^{k/3}}
        self._e1, self._e2 = p ** (k // 3), p ** (2 * k // 3)   # trace Frobenii (the orbit)
        # [omega] on points, (x,y) -> (beta x, y), for the CM orbit {P, psiP, psi^2 P}
        self._beta = self.F.embed(next(r for r in range(2, p) if (r * r + r + 1) % p == 0))
        # fixed Q in G2 (eigenvalue-p line): phi(R) - R is in G2, nonzero (R is a complement)
        if Q is None:
            R = nav.R
            Q = self.EC.add(self.EC.frobenius(R), self.EC.mul(self.ell - 1, R))
        if Q is None or self.EC.frobenius(Q) != self.EC.mul(p % self.ell, Q):
            raise ValueError("Q is not a nonzero G2 (eigenvalue-p) point")
        self.Q = Q
        # order-3 CM-orbit Fourier (the A_j modes): eta a primitive cube root of 1
        # (p = 1 mod 3 on a split j=0 curve, so eta in F_p), and 1/3 for the inversion.
        self._eta = self.F.embed(next(r for r in range(2, p) if pow(r, 3, p) == 1))
        self._inv3 = self.F.embed(pow(3, p - 2, p))

    # ---- the compressed coordinate (one pairing) --------------------------- #
    def trace(self, P: FqPoint) -> Fqe:
        """S(P) = Tr_{F_{p^k}/F_{p^{k/3}}}(e(P,Q)) -- the CM-orbit trace, one pairing.
        S(O)=3; S is an orbit invariant: S(P)=S(psiP)=S(psi^2 P)."""
        if P is None:
            return self.F.embed(3)
        t = self.nav.weil(P, self.Q)
        return t + t ** self._e1 + t ** self._e2

    def psi(self, P: FqPoint) -> FqPoint:
        """[omega] on points: (x,y) -> (beta x, y). Cycles the CM orbit {P, psiP, psi^2 P}."""
        return None if P is None else (self._beta * P[0], P[1])

    # ---- the ladder: S([m]P) from S alone, O(log m), no pairings ----------- #
    def trace_ladder(self, S: Fqe, m: int) -> Fqe:
        """S([m]P) from S = S(P) in O(log m) F_{p^{k/3}}-operations, no pairing.
        XTR double-and-add on the triple (c_{n-1}, c_n, c_{n+1}); seeds c_0=3, c_1=S,
        c_2 = S^2 - 2 S^q; step formulas from draft/notes/37."""
        m %= self.ell
        three, two, q = self.F.embed(3), self.F.embed(2), self.q
        if m == 0:
            return three
        if m == 1:
            return S
        Sq = S ** q

        def dbl(T):                                  # (c_{n-1},c_n,c_{n+1}) -> n := 2n
            cm, cn, cp = T
            cn_q = cn ** q
            return (cm * cn - Sq * cn_q + cp ** q,   # c_{2n-1}
                    cn * cn - two * cn_q,            # c_{2n}
                    cp * cn - S * cn_q + cm ** q)    # c_{2n+1}

        def dbl1(T):                                 # (c_{n-1},c_n,c_{n+1}) -> n := 2n+1
            cm, cn, cp = T
            return (cn * cn - two * cn ** q,         # c_{2n}
                    cp * cn - S * cn ** q + cm ** q,  # c_{2n+1}
                    cp * cp - two * cp ** q)         # c_{2n+2}

        T = (three, S, S * S - two * Sq)             # T_1 = (c_0, c_1, c_2)
        for bit in bin(m)[3:]:                       # MSB-first, leading 1 consumed (n starts at 1)
            T = dbl1(T) if bit == "1" else dbl(T)
        return T[1]                                  # c_m

    # ---- orbit structure --------------------------------------------------- #
    def orbit_equal(self, P: FqPoint, Pp: FqPoint) -> bool:
        """Compare CM orbits in G1 = E(F_p)[ell], including the identity."""
        for point in (P, Pp):
            xy = self.EC.to_base(point)
            if self.EC.base.mul(self.ell, xy) is not None:
                raise ValueError("orbit equality requires points in G1")
        return self.trace(P) == self.trace(Pp)

    def orbit_cubic(self, S: Fqe) -> tuple[Fqe, Fqe, Fqe, Fqe]:
        """Coefficients (descending) of the orbit cubic X^3 - S X^2 + S^q X - 1, whose
        roots are the three pairing values e(psi^r P, Q) of the CM orbit (draft/notes/35)."""
        one = self.F.embed(1)
        return (one, -S, S ** self.q, -one)

    # ---- oriented modes + aligned addition on the trace quotient ----------- #
    def modes(self, P: FqPoint) -> tuple[Fqe, Fqe, Fqe]:
        """The three CM-orbit Fourier modes (A_0, A_1, A_2) of t = e(P, Q), one pairing:
        A_j = sum_r eta^{-jr} sigma^r(t), sigma(t) = t^{p^{k/3}}. A_0 = trace(P). Unlike
        the trace A_0 alone (an orbit invariant), the pair (A_1, A_2) carries the ORBIT
        ORIENTATION of P -- the datum notes 37/38 found missing; it cannot be recovered
        from the trace alone, only kept from the marked point."""
        if P is None:
            return (self.F.embed(3), self.F.zero(), self.F.zero())
        return self.modes_from_pairing(self.nav.weil(P, self.Q))

    def modes_from_pairing(self, t: Fqe) -> tuple[Fqe, Fqe, Fqe]:
        """Take the three Fourier modes of a pairing value in this field."""
        if t.F is not self.F:
            raise ValueError("pairing value belongs to a different extension field")
        orb = [t, t ** self._e1, t ** self._e2]      # {t, sigma t, sigma^2 t}
        eta = self._eta
        return tuple(sum((eta ** ((-j * r) % 3) * orb[r] for r in range(3)), self.F.zero())
                     for j in range(3))

    def pairing_from_modes(self, modes: tuple[Fqe, Fqe, Fqe]) -> Fqe:
        """Recover the pairing value from its three oriented Fourier modes."""
        a0, a1, a2 = modes
        if any(a.F is not self.F for a in modes):
            raise ValueError("Fourier modes belong to a different extension field")
        return self._inv3 * (a0 + a1 + a2)

    def trace_of_sum(self, mP: tuple[Fqe, Fqe, Fqe], mR: tuple[Fqe, Fqe, Fqe]) -> Fqe:
        """S(P + R) from the oriented modes of P and R, NO new pairing -- the aligned
        product on the trace quotient. By finite-Fourier inversion (verified all 169
        pairs on toy(7,3), draft/notes/55):

            3 * S(P+R) = A_0(P)A_0(R) + A_1(P)A_2(R) + A_2(P)A_1(R),

        since e(P+R, Q) = e(P,Q) e(R,Q). This is the binary-addition counterpart of
        trace_ladder (powering): the ladder needs only S, but ADDITION needs the
        relative alignment supplied by the nontrivial modes. Rotating both inputs by the
        CM action leaves S(P+R) fixed; rotating one changes it (picks a different orbit
        member of P+R). Orientation is never recovered FROM the trace -- only carried.
        (= the j=0 component of modes_of_sum, i.e. (A(P) star A(R))_0.)"""
        return self._inv3 * (mP[0] * mR[0] + mP[1] * mR[2] + mP[2] * mR[1])

    # ---- the full oriented operator: Z/3 convolution of modes ------------- #
    def _star(self, a: tuple[Fqe, Fqe, Fqe], b: tuple[Fqe, Fqe, Fqe]
              ) -> tuple[Fqe, Fqe, Fqe]:
        """Scaled cyclic convolution (a*b)_j = (1/3) sum_i a_i b_{j-i mod 3}. The 3-point
        DFT sends pointwise product to this convolution, so A(tu) = A(t) star A(u); the
        identity is A(O) = (3,0,0)."""
        z = self.F.zero()
        return tuple(self._inv3 * sum((a[i] * b[(j - i) % 3] for i in range(3)), z)
                     for j in range(3))

    def modes_of_sum(self, mP: tuple[Fqe, Fqe, Fqe], mR: tuple[Fqe, Fqe, Fqe]
                     ) -> tuple[Fqe, Fqe, Fqe]:
        """The full oriented triple A(P+R) = A(P) star A(R), no new pairing -- the whole
        Z/3 convolution of which trace_of_sum is the j=0 slice. Keeps orientation, so the
        result can feed further sums/multiples. No compression over t (note 56): inverse
        Fourier recovers t = (A_0+A_1+A_2)/3; this is the tidy operator form, not an
        efficiency win."""
        return self._star(mP, mR)

    def modes_of_multiple(self, mP: tuple[Fqe, Fqe, Fqe], m: int
                          ) -> tuple[Fqe, Fqe, Fqe]:
        """A([m]P) = A(P)^{star m} by binary exponentiation from A(O) = (3,0,0), the full
        oriented triple in O(log m) with NO pairing. Propagates orientation (unlike
        trace_ladder, which carries only A_0 = S). NOT a compression/efficiency win over
        powering t in F_{p^k} (note 56: the modes repackage t); provided for API symmetry
        with trace_ladder and as the oriented counterpart of modes_of_sum."""
        m %= self.ell
        acc = (self.F.embed(3), self.F.zero(), self.F.zero())    # A(O), the star-identity
        base = mP
        while m:
            if m & 1:
                acc = self._star(acc, base)
            base = self._star(base, base)
            m >>= 1
        return acc

    def __repr__(self) -> str:
        return f"CMTrace(k={self.k}, ell={self.ell}, p={self.p})"


def _selftest() -> None:
    """Spec tests on toy(7,3), k=12: ladder vs direct trace([m]P); orbit fibers 1,3,3,3,3."""
    from .curve import Curve
    E = Curve.toy(7, 3)                              # #E = ell = 13, k = 12
    nav = TorsionNavigator(E)
    cm = CMTrace(nav)
    assert cm.k == 12 and cm.ell == 13
    g1 = nav.G

    # (1) ladder S([m]P) from S alone == direct trace([m]P), all m
    S1 = cm.trace(g1)
    for m in range(cm.ell):
        assert cm.trace_ladder(S1, m) == cm.trace(nav.EC.mul(m, g1)), m
    # ladder is point-free and pairing-free after the first: S([m]P) from S1 only
    assert cm.trace_ladder(S1, 2) == S1 * S1 - cm.F.embed(2) * S1 ** cm.q

    # (2) trace is an orbit invariant; orbit-equality fibers are 1,3,3,3,3
    for a in range(1, cm.ell):
        P = nav.EC.mul(a, g1)
        assert cm.orbit_equal(P, cm.psi(P)) and cm.orbit_equal(P, cm.psi(cm.psi(P)))
    assert cm.orbit_equal(None, None)
    assert not cm.orbit_equal(g1, None)
    mixed = nav.EC.add(g1, cm.Q)
    assert cm.trace(mixed) == cm.trace(g1)
    try:
        cm.orbit_equal(g1, mixed)
    except ValueError:
        pass
    else:
        raise AssertionError("orbit equality accepted a point outside G1")
    classes: dict = {}
    for a in range(cm.ell):                          # group a=0..ell-1 by trace value
        key = repr(cm.trace(nav.EC.mul(a, g1) if a else None).c)
        classes.setdefault(key, []).append(a)
    fib = sorted(len(v) for v in classes.values())
    # one orbit {0}=identity (S=3) plus four 3-orbits of G1\0
    assert fib == [1, 3, 3, 3, 3], fib

    # (3) the orbit cubic vanishes on the three pairing values of the orbit
    t = nav.weil(g1, cm.Q); one = cm.F.embed(1)
    c = cm.orbit_cubic(cm.trace(g1))
    for r in (t, t ** cm._e1, t ** cm._e2):
        assert c[0] * r ** 3 + c[1] * r * r + c[2] * r + c[3] == cm.F.zero()

    # (4) oriented modes: A_0 == trace, and aligned addition S(P+R) from modes alone
    for a in range(cm.ell):
        P = nav.EC.mul(a, g1) if a else None
        modes = cm.modes(P)
        assert modes[0] == cm.trace(P)
        pairing = nav.weil(P, cm.Q)
        assert cm.pairing_from_modes(modes) == pairing
        assert cm.modes_from_pairing(pairing) == modes
    for a in range(1, cm.ell):
        for b in range(1, cm.ell):
            P, R = nav.EC.mul(a, g1), nav.EC.mul(b, g1)
            assert cm.trace_of_sum(cm.modes(P), cm.modes(R)) == cm.trace(nav.EC.add(P, R))

    # (5) the full oriented operator: modes_of_sum = A(P) star A(R) = modes(P+R),
    # trace_of_sum is its j=0 slice, and modes_of_multiple = A(P)^{star m} = modes([m]P)
    for a in range(1, cm.ell):
        P = nav.EC.mul(a, g1)
        for b in range(1, cm.ell):
            R = nav.EC.mul(b, g1)
            s = cm.modes_of_sum(cm.modes(P), cm.modes(R))
            assert s == cm.modes(nav.EC.add(P, R) or None)
            assert s[0] == cm.trace_of_sum(cm.modes(P), cm.modes(R))
        for m in range(cm.ell):
            assert cm.modes_of_multiple(cm.modes(P), m) == cm.modes(nav.EC.mul(m, P) if m else None)
    print("CMTrace OK (toy(7,3), k=12): ladder==direct for all m; orbit fibers [1,3,3,3,3]; "
          "orbit cubic roots verified; modes A_0==trace, trace_of_sum==trace(P+R); "
          "modes_of_sum==modes(P+R), modes_of_multiple==modes([m]P)")


if __name__ == "__main__":
    _selftest()
