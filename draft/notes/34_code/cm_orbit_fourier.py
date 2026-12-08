"""Note 34: CM-orbit Fourier analysis -- the genuine capability the Weil face buys
(expert-resolved follow-up to note 33's open question).

The dilation covariance W D_b = D_{b^-1} W holds for EVERY b in F_ell^* (it is not a
CM fact). What CM contributes is a DISTINGUISHED dilation lambda = image of omega,
of multiplicative order 3, that is applicable to GEOMETRIC POINTS: D_lambda delta_P
= delta_{psi(P)}, psi = [omega]. Over coefficients with a primitive cube root eta
(3 invertible) this gives the three-way CM decomposition
    Pi_j = (1/3) sum_{r=0..2} eta^{-jr} D_lambda^r,   j = 0,1,2,
with  sum_j Pi_j = I  and  W Pi_j = Pi_{-j} W : the Fourier transform FIXES the
invariant part (j=0) and EXCHANGES j=1 <-> j=2 (our torus is NORMALIZED by W, which
acts on it by inversion -- it does not diagonalize W; cf. Gurevich-Hadani, whose
eigenbasis torus CENTRALIZES W).

Capability (verified): exact Fourier analysis of a CM-orbit signal presented by a
geometric point P, with NO scalar label of P. (W Pi_j delta_P)[y] is a weighted sum
of THREE pairing evaluations e(psi^r P, [y]g2). It does NOT decode the coordinate of
P: returning the integer label of the output character is ECDLP by definition.

Run:  python3 draft/notes/34_code/cm_orbit_fourier.py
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
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)
    g1 = nav.G
    g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
    zeta = nav.weil(g1, g2); Z = [zeta ** (j % ell) for j in range(ell)]
    zero = F.zero()
    inv3 = F.embed(pow(3, p - 2, p))
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0)
    eta, C3 = F.embed(z3), F.embed(z3)
    psi = lambda P: None if P is None else (C3 * P[0], P[1])      # [omega]
    scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)

    lam = scal(psi(g1), g1)
    assert pow(lam, 3, ell) == 1 and lam != 1                    # order exactly 3
    print(f"lambda = {lam} (image of omega on G1), multiplicative order 3")

    W = lambda f: [sum((Z[(x * y) % ell] * f[x] for x in range(ell)), zero) for y in range(ell)]
    D = lambda l, f: [f[(pow(l, ell - 2, ell) * x) % ell] for x in range(ell)]

    def Pi(j, f):                                               # CM projector
        acc = [zero] * ell
        for r in range(3):
            c = eta ** ((-j * r) % 3)
            Dr = f
            for _ in range(r):
                Dr = D(lam, Dr)
            acc = [a + c * v for a, v in zip(acc, Dr)]
        return [inv3 * v for v in acc]

    basis = [[F.embed(int(i == k)) for i in range(ell)] for k in range(ell)]

    # --- Pi_j is a resolution of identity, and W exchanges the components -----
    for f in basis:
        assert [sum((Pi(j, f)[x] for j in range(3)), zero) for x in range(ell)] == f
    for j in range(3):
        for f in basis:
            assert W(Pi(j, f)) == Pi((-j) % 3, W(f))
    print("sum_j Pi_j = I;  W Pi_j = Pi_{-j} W  (W fixes j=0, swaps j=1<->2)")

    # component dimensions: invariant 1+(ell-1)/3, each nontrivial (ell-1)/3
    print(f"  dims: j=0 -> {1 + (ell - 1) // 3}, j=1,2 -> {(ell - 1) // 3} each")

    # --- geometric realization: (W Pi_j delta_P)[y] via THREE pairings --------
    a = 3; P = EC.mul(a, g1)
    delta = [F.embed(int(k == a)) for k in range(ell)]
    orbit = [P, psi(P), psi(psi(P))]                            # CM orbit {P, psiP, psi^2P}
    assert [scal(Q, g1) for Q in orbit] == [(lam ** r * a) % ell for r in range(3)]
    for j in range(3):
        exhaustive = W(Pi(j, delta))
        three_pairings = [
            inv3 * sum((eta ** ((-j * r) % 3) * nav.weil(orbit[r], EC.mul(y, g2))
                        for r in range(3)), zero)
            for y in range(ell)
        ]
        assert exhaustive == three_pairings
    print("(W Pi_j delta_P)[y] from 3 pairing calls == exhaustive transform (no scalar a used)")

    # --- succinct transform of a point mass: (W delta_P)[y] = e(P,[y]g2) ------
    assert all(W(delta)[y] == nav.weil(P, EC.mul(y, g2)) for y in range(ell))
    print("(W delta_P)[y] = e(P,[y]g2): transform evaluable at any point by a pairing")

    # --- chirp control (no CM): f=zeta^{A x^2+B x} -> closed form with Gauss sum
    leg = lambda n: 0 if n % ell == 0 else (1 if pow(n % ell, (ell - 1) // 2, ell) == 1 else -1)
    g = sum((Z[(x * x) % ell] for x in range(ell)), zero)       # Gauss sum (Weil index)
    for A, B in [(1, 0), (2, 3), (3, 5)]:
        f = [Z[(A * x * x + B * x) % ell] for x in range(ell)]
        inv4A = pow((4 * A) % ell, ell - 2, ell)
        pred = [F.embed(leg(A) % p) * g * Z[(-(B + y) * (B + y) * inv4A) % ell] for y in range(ell)]
        assert W(f) == pred
    print("chirp f=zeta^{A x^2+B x}: (Wf)(y)=(A/ell) g zeta^{-(B+y)^2/4A}  (positive control)")

    print("OK: CM-orbit Fourier analysis from geometric points (3 pairings), no scalar "
          "labels; it does NOT decode a point's coordinate (that is ECDLP)")


if __name__ == "__main__":
    main()
