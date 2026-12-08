"""Note 33: the Heisenberg / Weil-representation face of E[ell] -- the finite
Fourier transform as the canonical G1<->G2 crossing (prototype on symplectic.py).

Schrodinger model: functions G1 -> F_{p^k} (F_{p^k} already holds mu_ell, k=ord_ell(p)).
Identify G1 with Z/ell via a |-> [a]g1, G2 via d |-> [d]g2, zeta = e(g1,g2) a primitive
ell-th root. Operators on f: {0..ell-1} -> F_{p^k}:
    translation  (T_c f)[x] = f[x+c]           (G1 / position)
    modulation   (M_d f)[x] = zeta^{x d} f[x]   (G2 / momentum, via the pairing)
    Fourier      (W f)[y]   = sum_x zeta^{x y} f[x]
    dilation     (D_l f)[x] = f[l^{-1} x]        (the CM / Cartan action)

Verified (toy(13,7), ell=7, k=2):
  A  e([x]g1,[d]g2) = zeta^{x d}                  (the pairing IS the character)
  B  T_c M_d = zeta^{c d} M_d T_c                 (pairing = Heisenberg commutator)
  C  W T_c = M_{-c} W   and   W M_d = T_d W       (W swaps G1<->G2: the crossing)
  D  W^2 = [ell] . reflection; Gauss sum g=sum zeta^{x^2}, g^2 = (-1)^{(ell-1)/2} ell
                                                   (the Weil-index normalization)
  E  det[omega] = N(omega) = 1 so [omega] in SL_2; it is a dilation D_{t1}, and
     W D_l = D_{l^{-1}} W                          (Fourier-covariance of the CM action)

Run:  python3 draft/notes/33_code/weil_fourier.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, TorsionNavigator                   # noqa: E402


def main() -> None:
    E = Curve.toy(13, 7)
    p, ell = E.p, E.order
    nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
    G, R = nav.G, nav.R
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)

    g1 = G                                                   # G1 eigenvector (Frob = 1)
    g2 = EC.add(phi(R), EC.mul(ell - 1, R))                  # G2 eigenvector (Frob = p)
    zeta = nav.weil(g1, g2)                                  # primitive ell-th root in F_{p^k}
    assert zeta != F.one() and zeta ** ell == F.one()
    Z = [zeta ** (j % ell) for j in range(ell)]              # zeta^j table

    # points [a]g1 and [d]g2, for the character check
    P1 = [EC.mul(a, g1) for a in range(ell)]
    P2 = [EC.mul(d, g2) for d in range(ell)]

    # --- A: the pairing IS the Schrodinger character --------------------------
    for x in range(ell):
        for d in range(ell):
            assert nav.weil(P1[x], P2[d]) == Z[(x * d) % ell]
    print("A  e([x]g1,[d]g2) = zeta^{x d}  (pairing = character)  OK")

    # --- representation operators on f : list of ell elements of F_{p^k} ------
    zero = F.zero()
    def T(c, f): return [f[(x + c) % ell] for x in range(ell)]
    def M(d, f): return [Z[(x * d) % ell] * f[x] for x in range(ell)]
    def W(f):
        out = []
        for y in range(ell):
            s = zero
            for x in range(ell):
                s = s + Z[(x * y) % ell] * f[x]
            out.append(s)
        return out
    def D(l, f):                                             # dilation by l (in (Z/ell)^*)
        linv = pow(l, ell - 2, ell)
        return [f[(linv * x) % ell] for x in range(ell)]

    basis = [[F.embed(1) if i == j else zero for i in range(ell)] for j in range(ell)]

    # --- B: Heisenberg commutation T_c M_d = zeta^{cd} M_d T_c -----------------
    for c in range(ell):
        for d in range(ell):
            for f in basis:
                lhs = T(c, M(d, f))
                rhs = [Z[(c * d) % ell] * v for v in M(d, T(c, f))]
                assert lhs == rhs
    print("B  T_c M_d = zeta^{cd} M_d T_c  (pairing = Heisenberg commutator)  OK")

    # --- C: Fourier swaps translation <-> modulation (the G1<->G2 crossing) ----
    for c in range(ell):
        for f in basis:
            assert W(T(c, f)) == M((-c) % ell, W(f))         # W T_c = M_{-c} W
            assert W(M(c, f)) == T(c, W(f))                  # W M_c = T_c W
    print("C  W T_c = M_{-c} W  and  W M_d = T_d W  (W is the G1<->G2 crossing)  OK")

    # --- D: W^2 = [ell].reflection; Gauss sum g^2 = (-1)^{(ell-1)/2} ell --------
    lell = F.embed(ell % p)
    for f in basis:
        w2 = W(W(f))
        assert w2 == [lell * f[(-z) % ell] for z in range(ell)]
    g = zero
    for x in range(ell):
        g = g + Z[(x * x) % ell]
    sign = -1 if (ell - 1) // 2 % 2 else 1
    assert g * g == F.embed((sign * ell) % p)
    print(f"D  W^2 = [{ell}].reflection;  Gauss sum g^2 = {sign}*{ell}  (Weil index)  OK")

    # --- E: CM action [omega] is a Cartan dilation, Fourier-covariant ----------
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); C3 = F.embed(z3)
    psi = lambda P: None if P is None else (C3 * P[0], P[1])  # [omega]
    scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
    t1, t2 = scal(psi(g1), g1), scal(psi(g2), g2)
    assert (t1 * t2) % ell == 1                               # det[omega] = N(omega) = 1
    for l in range(1, ell):                                   # Fourier-covariance of dilation
        for f in basis:
            assert W(D(l, f)) == D(pow(l, ell - 2, ell), W(f))   # W D_l = D_{l^{-1}} W
    print(f"E  [omega] in SL_2 (t1*t2={t1}*{t2}=1 mod {ell}); dilation D_l, W D_l = D_"
          "{l^-1} W  OK")

    print("OK: W is the canonical G1<->G2 crossing (= note 32's c), normalized by the "
          "Weil index; CM/Cartan ops are Fourier-covariant dilations")


if __name__ == "__main__":
    main()
