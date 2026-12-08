"""Note 26: the Tate pairing as a blind (dlog-free) navigation tool.

E[ell] is a 2-D symplectic F_ell-space. E(F_p) is one Lagrangian (Frobenius
eigenvalue 1); a complementary generator R lives over F_{p^k}, k = ord_ell(p).
The reduced Tate pairing t_ell : E[ell] x E[ell] -> mu_ell (draft ExtensionCurve.
tate_pairing) is dlog-free to compute and gives, with no scalar:

  * basis / independence certification:  t(P,Q) != 1  <=>  {P,Q} spans E[ell];
  * the Lagrangian:  t(G, [c]G) == 1 for all c  (E(F_p) is isotropic);
  * MOV:  t([a]G, R) = t(G,R)^a = zeta^a  -- the dlog deposited in mu_ell;
  * blind relationship tests:  t(P,R)/t(P',R) = zeta^{dlog(P)-dlog(P')}.

The honest boundary (note 19): you can CERTIFY relations and read the dlog as a
root of unity, but RECOVERING the exponent from zeta^a is the discrete log (here a
toy table lookup; a real dlog in mu_ell at scale). So the pairing navigates by
testing, not by solving. Toy scale (needs F_{p^k}); pairing-friendly families
(BN254/BLS12 in draft/family.py) are where this is computable at size (k=12).

Run:  python3 draft/notes/26_code/nav.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import random                                              # noqa: E402
from draft import Curve                                    # noqa: E402
from draft.extension import ExtensionCurve                 # noqa: E402


def main() -> None:
    random.seed(7)
    E = Curve.toy(13, 7)                                   # #E = ell = 7, embedding degree k = 2
    ell = E.order
    EC = ExtensionCurve(E, 2)                              # F_169, where E[7] is rational
    one = EC.F.one()
    t = EC.tate_pairing

    G = EC.embed(E.all_points()[0])                        # a generator of the Lagrangian E(F_p)
    pts = EC.torsion(ell)
    R = next(P for P in pts if t(G, P) != one)             # a complementary generator (independent of G)

    # (1) Lagrangian: every pair inside E(F_p) = <G> pairs trivially
    assert all(t(G, EC.mul(c, G)) == one for c in range(ell))
    # (2) independence certification: {G, R} is a basis of E[ell]
    assert t(G, R) != one
    # (3) bilinearity / MOV: t([a]G, R) = zeta^a
    zeta = t(G, R)
    assert all(t(EC.mul(a, G), R) == zeta ** a for a in range(1, ell))

    # (4) MOV reduction: "read" the scalar a of a blind point [a]G as a root of unity,
    # then invert zeta^a -> a.  The inversion is a dlog in mu_ell (toy: table lookup).
    table = {zeta ** a: a for a in range(ell)}
    secret = random.randrange(1, ell)
    Pa = EC.mul(secret, G)                                 # a "blind" point
    recovered = table[t(Pa, R)]                            # MOV: dlog via the pairing
    assert recovered == secret

    # (5) blind relationship test without any dlog: is P' a small multiple of P?
    P = EC.mul(3, G)
    Pp = EC.mul(6, G)
    ratio = t(Pp, R) * t(P, R).inv()                       # = zeta^{dlog(P')-dlog(P)}
    assert ratio == zeta ** 3                              # certifies P' = [3+..]-relation, blind

    print(f"Tate pairing navigation on #E={ell} (F_{EC.F.p}^{EC.n}):")
    print("  Lagrangian E(F_p), basis certification, bilinearity/MOV, blind ratio test: all OK")
    print(f"  MOV read a blind scalar via the pairing: {secret} == {recovered}")


if __name__ == "__main__":
    main()
