"""Note 29: the quarter-turn twist J*pi = i*pi, the one genuinely-coupled rank-4
Frobenius -- and the DLP that the forward encoder would be.

Expert resolution of note 28. On E^2 the F_p-automorphism J(P,Q)=(-Q,P) has
J^2 = -1 and commutes with Frobenius pi*I. Twisting by the order-4 datum gives a
surface A/F_p (becomes E^2 over F_{p^4}) whose Frobenius is J*pi = i*pi in the
basis 1,i of O_L = Z[zeta_12] over R = Z[omega].

  * char poly of J*pi = (X^2 + pi^2)(X^2 + pibar^2) = X^4 + (pi^2+pibar^2)X^2 + p^2
    -- all four roots on |X| = sqrt(p); det = p^2 (a genuine surface Frobenius).
  * level-1 fixed points: (P, pi*P) with (1+pi^2)P = 0, source E[1+pi^2];
    #A(F_p) = N_L(1 - i*pi) = N_K(1 + pi^2)  (NOT (#E)^2).
  * tower: J^2 = -1 is scalar, so even n give +-pi^2 (two-copy / square); odd n are
    genuinely coupled; at 4 | n, J^n = 1 and the original two-copy returns.

1 + zeta_12 is excluded as a Frobenius: N(1+zeta_12) = 1 != q^2 (Weil violated).

Run:  python3 draft/notes/29_code/quarter_turn.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                    # noqa: E402
from draft.eisenstein import Eis                           # noqa: E402
from draft.torus import (                                  # noqa: E402
    Torus, Z12, ONE12, ZETA12, _det4, _smith_invariant_factors,
)


def conj(e: Eis) -> Eis:
    """Complex conjugate of a+b*omega: omega-bar = -1-omega, so -> (a-b) - b*omega."""
    return Eis(e.a - e.b, -e.b)


def main() -> None:
    E = Curve.toy(79, 3)
    p, pi = E.p, E.pi
    one = Eis(1, 0)
    print(f"p = {p},  pi = {pi}")

    # J*pi = i*pi on the rank-4 lattice (i = zeta_12^3) ----------------------
    iPi = Z12(0, 0, 0, 1) * Z12.from_omega(pi.a, pi.b)
    M = iPi.mul_matrix()

    # char poly = X^4 + (pi^2 + pibar^2) X^2 + p^2 --------------------------
    pi2, pibar2 = pi * pi, conj(pi) * conj(pi)
    s = pi2 + pibar2
    assert s.b == 0, "pi^2 + pibar^2 must be a rational integer"
    print(f"char poly:  X^4 + {s.a} X^2 + {p * p}")
    assert _det4(M) == p * p                               # det = p^2: a surface Frobenius
    # even-power trace check: tr(M) = 0 (no X^3 term), and the constant is p^2
    assert sum(M[i][i] for i in range(4)) == 0

    # #A(F_p) = N_L(1 - i*pi) = N_K(1 + pi^2),  and it is NOT (#E)^2 ----------
    nL = Torus(iPi).fix_order(1)
    nK = (one + pi2).norm()
    assert nL == nK
    assert nL != E.order ** 2                              # genuinely coupled, not doubled
    print(f"#A(F_p) = N_L(1 - i*pi) = N_K(1 + pi^2) = {nL}   (#E^2 would be {E.order**2})")

    # tower: even n -> scalar +-pi^2 (square/two-copy); odd n coupled; 4|n returns ----
    T = Torus(iPi)
    for n in (1, 2, 3, 4, 8):
        fs = T.fix_structure(n)
        square = all(fs.count(d) % 2 == 0 for d in set(fs))
        assert square == (n % 2 == 0)                      # exactly the even levels are two-copy
        print(f"  n={n}: Fix = {fs}   two-copy(square) = {square}")

    # 1 + zeta_12 cannot be a surface Frobenius: norm 1, not q^2 --------------
    assert (ONE12 + ZETA12).norm() == 1
    print("N(1 + zeta_12) = 1  != q^2  -> excluded as a Frobenius (Weil); toral unit only")

    # --- reviewer: Weil-restriction model B = Res_{F_p^2/F_p} E' ------------
    # E' = quadratic twist of E over F_p^2 (Frobenius -pi^2); B is in the i*pi
    # isogeny class and B(F_p) = E'(F_p^2) by the defining property of Res:
    #   #B(F_p) = #E'(F_p^2) = N(1 - (-pi^2)) = N(1 + pi^2).
    # One elliptic point over F_p^2 <-> one surface point over F_p; no pairing,
    # no additive coordinate extraction.
    twist = E.quarter_turn_twist((4, 1))
    assert twist.b.c == (77, 62)
    assert twist.torus().U == iPi
    assert twist.order() == nL == 6373
    assert tuple(d for d in twist.group_structure() if d != 1) == T.fix_structure(1)
    assert twist.embed_quadratic(twist.d) == twist.u ** 2
    assert twist.u ** (p * p) == -twist.u

    points = []
    for a in range(p):
        point = twist.point_from_x(twist.F([a, 1]))
        if point is not None:
            points.append(point)
        if len(points) == 2:
            break
    assert len(points) == 2
    for point in [None, *points]:
        pair = twist.to_fixed_pair(point)
        assert twist.from_fixed_pair(pair) == point
        assert twist.from_gauss_frame(twist.gauss_frame(point)) == point
        R, S = pair
        split = twist.split_curve
        assert S == split.frobenius(R)
        assert split.frobenius(S) == split.mul(-1, R)
    P, Q = points
    lhs = twist.to_fixed_pair(twist.add(P, Q))
    rhs = tuple(split.add(R, S) for R, S in zip(twist.to_fixed_pair(P), twist.to_fixed_pair(Q)))
    assert lhs == rhs
    print(f"Weil restriction: order {twist.order()}; sampled fixed pairs and frames round-trip")

    # --- reviewer: the period-4 table (point sources up the tower) ----------
    # (J*pi)^n = J^n pi^n, J^4 = 1, J^2 = -1.  Order AND Z[omega]-module structure:
    #   n%4==0: E(F_p^n)^2          (two points, FP=P, FQ=Q)
    #   n%4==2: ker(1+pi^n)^2       (two points, FP=-P, FQ=-Q)
    #   n odd : ker(1+pi^(2n))      (ONE point (P, +-pi^n P), F^2 P = -P)
    def sf(e):                                             # Smith of Z[omega]/(e)
        return tuple(d for d in _smith_invariant_factors(e.mul_matrix()) if d != 1)
    for n in range(1, 7):
        fix = tuple(sorted(T.fix_structure(n)))
        if n % 4 == 0:
            src, tag = tuple(sorted(sf(one - pi ** n) * 2)), "E(F_p^n) x2"
        elif n % 4 == 2:
            src, tag = tuple(sorted(sf(one + pi ** n) * 2)), "ker(1+pi^n) x2"
        else:
            src, tag = tuple(sorted(sf(one + pi ** (2 * n)))), "ker(1+pi^2n) [ONE pt]"
        assert fix == src, (n, fix, src)
        print(f"  n={n} (n%4={n % 4}): Fix={fix}  = {tag}")

    # The costly crossing, unchanged for A/B: a forward additive encoder is a DLP.
    # If Phi: points -> R/delta_n R respects +, then Phi([k]G) = k*Phi(G); recovering
    # k mod ord(G) is linear-congruence solving = the discrete log. C adds a SEPARATE
    # roundtrip (quadratic-twist elliptic point <-> surface point) that is explicit and
    # invertible -- one point at odd levels, two at even -- but does NOT convert a point
    # to an explicit O_L/(1-(i*pi)^n) residue either.
    print("OK: i*pi is the coupled surface Frobenius; point->lattice extraction = DLP")


if __name__ == "__main__":
    main()
