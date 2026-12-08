"""Note 30: the project's curves are exactly the case SerreUniformityQuestion
excludes -- CM, so the mod-ell Galois image is a Cartan, not Full GL_2.

For a j=0 curve with End = Z[omega], E[ell] ~= O_K/ell as an O_K-module and Galois
acts through (O_K/ell)^*, an abelian CARTAN subgroup of GL_2(F_ell):
  * ell split in Q(omega) (ell % 3 == 1): split Cartan, Frobenius = diag(two F_ell
    eigenvalues), |Cartan| = (ell-1)^2;
  * ell inert (ell % 3 == 2): nonsplit Cartan ~= F_{ell^2}^*, |Cartan| = ell^2 - 1.
Either way |image| <= |Cartan| << |GL_2(F_ell)| = (ell^2-1)(ell^2-ell): NOT Full.
The CM scalar [omega] and Frobenius [pi] commute (Frobenius lies in the centraliser
of [omega] = the Cartan). This is why the point<->scalar projection carries only
mu_6 (notes 15-19) and the pairing is character-opaque (note 19): the image is
abelian. SerreUniformity's `WithoutComplexMultiplication` hypothesis is the exact
toggle that turns the image Full -- and j=0 fails it (the extra scalar omega).

Run:  python3 draft/notes/30_code/cm_cartan.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                    # noqa: E402


def legendre(a: int, q: int) -> int:
    a %= q
    return 0 if a == 0 else (1 if pow(a, (q - 1) // 2, q) == 1 else -1)


def main() -> None:
    E = Curve.toy(79, 3)
    p, pi = E.p, E.pi
    tr, Np = pi.trace(), pi.norm()
    print(f"E = toy(79, 3):  p={p}, pi={pi}, tr(pi)={tr}, N(pi)={Np}, #E={E.order}")
    assert Np == p                                         # Frobenius norm = p

    for ell in (5, 7, 11, 13, 97):
        if ell == 3:
            continue                                       # ramified: separate story
        split = legendre(-3, ell) == 1                     # ell splits in Q(omega)
        kind = "split" if split else "inert"
        cartan = (ell - 1) ** 2 if split else ell * ell - 1
        gl2 = (ell * ell - 1) * (ell * ell - ell)
        assert cartan < gl2                                # image can never be Full

        if split:
            # omega mod a prime over ell = root of x^2 + x + 1; Frobenius eigenvalue
            # pi mod that prime = pi.a + pi.b * root.  Two roots -> two eigenvalues.
            eigs = [(pi.a + pi.b * r) % ell for r in range(ell) if (r * r + r + 1) % ell == 0]
            assert len(eigs) == 2
            assert (eigs[0] * eigs[1]) % ell == p % ell    # det = p
            assert (eigs[0] + eigs[1]) % ell == tr % ell   # trace = tr(pi)
            note = f"Frob = diag{tuple(eigs)}  (prod={p % ell}=p, sum={tr % ell}=tr)"
        else:
            # nonsplit: Frobenius has no F_ell eigenvalue; char poly X^2 - tr X + p
            # is irreducible mod ell (acts as mult in F_{ell^2}).
            assert legendre((tr * tr - 4 * p) % ell, ell) != 1
            note = "Frob irreducible mod ell (acts in F_{ell^2}^*)"
        print(f"  ell={ell:3} {kind:6}: |Cartan|={cartan:<6} << |GL2(F_ell)|={gl2:<9}  {note}")

    # the eigenvalue 1 at ell=97=#E is the rational ell-torsion (E(F_p) is prime-order):
    print("note: at ell=97=#E one eigenvalue is 1 -> the rational torsion E(F_p)")
    print("OK: CM => image <= abelian Cartan << GL_2; the Serre-uniformity excluded case")


if __name__ == "__main__":
    main()
