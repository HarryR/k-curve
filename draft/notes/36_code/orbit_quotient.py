r"""Note 36: the CM-orbit quotient is the y-line P^1, and the XTR trace is a second
coordinate on it -- unifying the geometric mu6/Kummer picture (notes 15, 33) with the
XTR trace (note 35).

Curve E: y^2 = x^3 + 3 over F_7 (= Curve.toy(7,3)), #E = ell = 13, k = ord_13(7) = 12.

On a j=0 curve the CM units act on affine coordinates as:
    [-1] : (x,y) -> (x, -y)      fixes x   -> E/<-1>  = x-line P^1  (Kummer)
    [w]  : (x,y) -> (beta x, y)  fixes y   -> E/<w>   = y-line P^1  (the CM orbit quotient)
    mu6 = <-1, w> order 6                  -> E/mu6   = u-line P^1, u = x^3 = y^2 - b
(beta = primitive cube root of unity mod p.)  These are exactly the three CM-unit
quotients behind notes 15/33: x is the Kummer (<-1>) coordinate, y is the <w> coordinate,
u = x^3 = y^2 - b is the mu6 coordinate.

The CM-orbit fingerprint of note 35 lives on the MIDDLE quotient E/<w>:
  * y(P) is a PAIRING-FREE complete fingerprint of the CM orbit {P, wP, w^2 P} (fibers
    3,3,3,3) -- so CM-orbit equality is testable on the curve with no pairing at all.
  * S(P) = Tr_{F_p^12/F_p^4}(e(P,Q)) is a SECOND coordinate on the same P^1, valued in
    F_{p^4}, costing one pairing; it is the cubic Gaussian period of the <p^4>-coset of
    the scalar.
  * [m] commutes with [w], so it DESCENDS to both coordinates: the XTR 3-term recurrence
    on S (note 35), and a rational self-map of the y-line (degree m^2) on y.
  * Both coordinates hide the scalar: the fiber is the 3-point orbit, not the point;
    reading the scalar from y or from S is ECDLP; S->y is pairing inversion at fixed Q.

Run:  python3 draft/notes/36_code/orbit_quotient.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, TorsionNavigator                   # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)
    p, ell, b = E.p, E.order, E.b                           # ell = 13, b = 3, k = 12
    nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)
    g1 = nav.G
    g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); beta = F.embed(z3)
    psi = lambda P: None if P is None else (beta * P[0], P[1])     # [omega]
    neg = lambda P: None if P is None else (P[0], -P[1])           # [-1]
    scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
    lam = scal(psi(g1), g1)
    Q = g2
    zeta = nav.weil(g1, Q)
    S = lambda P: (lambda t: t + t ** lam + t ** (lam * lam % ell))(nav.weil(P, Q))
    pts = {a: EC.mul(a, g1) for a in range(1, ell)}         # G1 \ 0

    # --- the three CM-unit quotients (coordinate fibers on G1 \ 0) ------------
    def fibers(coord):
        vals = {a: coord(pts[a]) for a in range(1, ell)}
        return (sorted(sum(1 for a in range(1, ell) if vals[a] == v) for v in set(vals.values())),
                len(set(vals.values())))
    fx = fibers(lambda P: P[0]); fy = fibers(lambda P: P[1]); fu = fibers(lambda P: P[0] ** 3)
    assert fx == ([2] * 6, 6) and fy == ([3] * 4, 4) and fu == ([6, 6], 2)
    for a in range(1, ell):
        P = pts[a]
        assert neg(P)[0] == P[0] and psi(P)[1] == P[1]      # [-1] fixes x, [w] fixes y
        assert P[0] ** 3 == P[1] * P[1] - F.embed(b)        # u = x^3 = y^2 - b
        assert neg(P)[0] ** 3 == P[0] ** 3 and psi(P)[0] ** 3 == P[0] ** 3   # u is mu6-invariant
    print(f"E/<-1> x-line (Kummer): fibers {fx[0]}, {fx[1]} classes")
    print(f"E/<w>  y-line (CM):      fibers {fy[0]}, {fy[1]} classes  <- XTR trace S lives here")
    print(f"E/mu6  u-line (u=x^3):   fibers {fu[0]}, {fu[1]} classes")

    # --- y is a pairing-free complete CM-orbit fingerprint --------------------
    ys = {a: pts[a][1] for a in range(1, ell)}
    for a in range(1, ell):
        orbit = {(pow(lam, r, ell) * a) % ell for r in range(3)}
        assert {c for c in range(1, ell) if ys[c] == ys[a]} == orbit
    print("y(P)=y(P') <=> P' in {P, wP, w^2 P}: CM-orbit equality on the curve, no pairing")

    # --- S is a second coordinate on the SAME P^1 = the cubic Gaussian period --
    for a in range(1, ell):
        coset = {(pow(lam, r, ell) * a) % ell for r in range(3)}
        period = sum((zeta ** (j % ell) for j in coset), F.zero())
        assert S(pts[a]) == period                          # S(P) = sum_{j in a<lam>} zeta^j
    assert len({S(pts[a]) for a in range(1, ell)}) == (ell - 1) // 3 == 4
    print("S(P) = sum_{j in a<p^4>} zeta^j (cubic Gaussian period): a 2nd coord on the y-line,"
          " in F_{p^4}, one pairing")

    # --- [m] descends to the y-line (commutes with [w]) -----------------------
    for m in range(1, ell):
        for a in range(1, ell):
            Pm, Pmw = EC.mul(m, pts[a]), EC.mul(m, psi(pts[a]))
            assert (Pm is None and Pmw is None) or Pm[1] == Pmw[1]   # y([m]P)=y([m]wP)
    print("[m] descends to the y-line: y([m]P) = y([m]wP) (orbit-well-defined; deg m^2 map)")

    print("OK: E/<w> = y-line P^1 is the CM-orbit quotient; XTR trace S is a 2nd coordinate "
          "on it; x=<-1>/Kummer, y=<w>/CM, u=x^3=y^2-b = mu6 are the three CM-unit quotients")


if __name__ == "__main__":
    main()
