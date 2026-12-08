r"""Note 37: is there an omega-ladder on the CM quotient E/<omega> = y-line?
Doubling descends to y, and the three CM-sums form a cubic in (y(A),y(B)); but a
Montgomery-style differential addition on y is only GENERICALLY defined (order-3
obstruction), whereas the clean O(log m) ladder lives on the XTR trace S.

Curve E: y^2 = x^3 + 3 over F_7 (= Curve.toy(7,3)), #E = ell = 13, k = 12, q = p^2.
psi = [omega] : (x,y) -> (beta x, y), fixes y; the CM orbit of P is {P, psi P, psi^2 P}.

Why y has no clean Montgomery ladder, but S does:
  * Kummer (order 2): {P+Q, P-Q} are the TWO roots of ONE quadratic in x(A),x(B), and
    x(A-B) always picks x(A+B) -- globally single-valued, low degree.
  * CM (order 3): the three sums {y(A + w^k B)} and three differences {y(A - w^k B)}
    live in DIFFERENT cubics, matched only by the orbit index k.  A single y(A-B) pins
    y(A+B) ONLY when the three difference-values are distinct (generic); it collides
    where two coincide.  So the order-2 disambiguation has no faithful order-3 analogue.
  * S_n = Tr(t^n) = t^n + t^{n p^4} + t^{n p^8} is the POWER-SUM sequence of the FIXED
    cubic X^3 - s X^2 + s^q X - 1 (roots t, t^{p^4}, t^{p^8}), so Newton's identities give
    a LINEAR 3-term recurrence, and the triple (S_{n-1}, S_n, S_{n+1}) steps in O(1)
    (the XTR double-and-add).  The efficient ladder on the CM quotient IS XTR, on S.

Run:  python3 draft/notes/37_code/cm_quotient_ladder.py
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, TorsionNavigator                   # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)
    p, ell = E.p, E.order
    q = p * p
    nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)
    g1 = nav.G
    g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); beta = F.embed(z3)
    psi = lambda P: None if P is None else (beta * P[0], P[1])
    scal = lambda T, P: next(t for t in range(ell) if EC.mul(t, P) == T)
    lam = scal(psi(g1), g1)                                 # = p^4 mod ell, order 3
    Q = g2
    pt = {a: EC.mul(a, g1) for a in range(ell)}             # pt[0] = O
    yv = lambda P: None if P is None else P[1]
    S = lambda n: (lambda t: t + t ** lam + t ** (lam * lam % ell))(
        nav.weil(pt[n % ell], Q)) if n % ell else F.embed(3)       # S([n]P); S(O)=3

    # --- (1) doubling descends to y, single-valued (degree-4 map) -------------
    dbl = defaultdict(set)
    for a in range(1, ell):
        if EC.mul(2, pt[a]) is not None:
            dbl[yv(pt[a])].add(yv(EC.mul(2, pt[a])))
    assert all(len(v) == 1 for v in dbl.values())
    print(f"(1) doubling y(P) -> y([2]P) single-valued over {len(dbl)} y-classes (degree-4 map)")

    # --- (2) the three CM-sums form a cubic in (y(A),y(B)) --------------------
    sumc = defaultdict(set)
    for a in range(1, ell):
        for c in range(1, ell):
            ms = frozenset(yv(pt[(a + pow(lam, r, ell) * c) % ell]) for r in range(3))
            sumc[(yv(pt[a]), yv(pt[c]))].add(ms)
    assert all(len(v) == 1 for v in sumc.values())
    print("(2) {y(A + w^k B)} is a function of (y(A),y(B)): the 3 CM-sums form a cubic")

    # --- (3) y-line diff-add: single-valued IFF the 3 differences are distinct -
    da = defaultdict(set); distinct = {}
    for a in range(1, ell):
        for c in range(1, ell):
            Sp, Dm = pt[(a + c) % ell], pt[(a - c) % ell]
            if Sp is None or Dm is None:
                continue
            key = (yv(pt[a]), yv(pt[c]), yv(Dm))
            da[key].add(yv(Sp))
            dv = [yv(pt[(a - pow(lam, k, ell) * c) % ell]) for k in range(3)]
            distinct[key] = distinct.get(key, True) and len({str(x) for x in dv}) == 3
    assert all(len(da[k]) == 1 for k in da if distinct[k])          # distinct => single-valued
    assert all(not distinct[k] for k in da if len(da[k]) > 1)       # collide => non-distinct
    sv = sum(len(v) == 1 for v in da.values())
    print(f"(3) diff-add y(A+B)=F(y(A),y(B),y(A-B)): single-valued {sv}/{len(da)} keys, "
          f"collides ONLY where {{y(A-w^k B)}} repeat -> only GENERICALLY defined, "
          f"order-3-obstructed (no clean Montgomery biquadratic)")

    # --- (4) the clean ladder lives on S: XTR double-and-add on the triple -----
    for n in range(1, ell):
        Sn, Sn1, Snm1, s = S(n), S(n + 1), S(n - 1), S(1)
        assert S(2 * n) == Sn * Sn - F.embed(2) * Sn ** q                      # c_{2n}
        assert S(2 * n + 1) == Sn1 * Sn - s * Sn ** q + Snm1 ** q              # c_{2n+1}
        assert S(2 * n - 1) == Snm1 * Sn - (s ** q) * Sn ** q + Sn1 ** q       # c_{2n-1}
    # ... and it is exactly Newton's identity for the power sums of the fixed cubic
    for n in range(3, 2 * ell):
        assert S(n) == s * S(n - 1) - (s ** q) * S(n - 2) + S(n - 3)           # linear recurrence
    print("(4) XTR ladder on S: c_{2n}=c_n^2-2c_n^q, c_{2n+-1} from the triple, and the")
    print("    linear recurrence S_n = s S_{n-1} - s^q S_{n-2} + S_{n-3} (Newton / power sums)")

    print("CONCLUSION: E/<omega> = y-line has doubling + a cubic for the CM-sums, but only a")
    print("generically-defined, order-3-obstructed differential addition; the clean O(log m)")
    print("ladder on the CM quotient is XTR, on the trace coordinate S (power sums linearize).")


if __name__ == "__main__":
    main()
