r"""Note 52: the torus frequency domain IS Gal(Q(zeta_12)/Q), and the "missing half"
(note 28) is the Galois DEGENERACY of the Frobenius move. The ARCHIMEDEAN/torus companion
to note 51 (which treats the mod-ell transforms and the dlog = leftover order-ell
frequency). Run: python3 draft/notes/52_code/missing_half_is_galois_degeneracy.py

The rank-4 torus is Z[zeta_12]. Its frequency domain = the 4 archimedean places (the 4
primitive 12th roots), permuted by Gal(Q(zeta_12)/Q) = (Z/12)^* = {1,5,7,11} ~ (Z/2)^2.
The three order-2 subgroups fix the three quadratic subfields -- which are the three threads
of this whole investigation:

    {1,7} fixes Q(sqrt-3) = Q(omega)   CM units mu_6 (frame, note 48); Frobenius angle,
                                       Hecke equidistribution (notes 23-25, 46-47)
    {1,5} fixes Q(sqrt-1) = Q(i)       the i = quarter-turn J / quartic twist / the crossing;
                                       note 28's MISSING HALF, note 29's i*pi
    {1,11} fixes Q(sqrt 3)             the real unit eps = 2+sqrt3; regulator = toral entropy
                                       (note 24) = worst-case CF rate (notes 49/50)

A move U in Z[zeta_12] acts on the torus with the 4 eigenvalues {sigma(U)} over the 4
places. If U lies in a quadratic subfield it is FIXED by that subgroup, so its 4 eigenvalues
collapse to 2 (each doubled) -- a DEGENERATE spectrum whose degeneracy names the subfield.

  * pi in Q(omega): sigma_7-fixed => spectrum doubled => the torus representation is two
    identical blocks = E x E, emitting only counts. THIS DEGENERACY IS THE MISSING HALF
    (note 28). The half pi cannot see is the sigma_7-anti-invariant i-direction.
  * i: sigma_5-fixed, eigenvalues +-i; it SWAPS the two Z[omega] blocks (i.1=i, i.i=-1) --
    the off-diagonal crossing (the Weil-pairing arrow / quarter-turn J, note 29).
  * i*pi: in NO quadratic subfield (sigma_7 sends i->-i) => 4 DISTINCT eigenvalues => the
    quartic twist resolving E x E into a genuine abelian surface (note 29), det = p^2.

So the missing half was never a gap in the data -- it is the Galois degeneracy of pi, lifted
exactly by the i-crossing. Every object studied is one subfield's contribution to Z[zeta_12].
"""
import cmath
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                     # noqa: E402
from draft.torus import Z12                                 # noqa: E402

PLACES = [1, 5, 7, 11]                                      # (Z/12)^* = Gal(Q(zeta12)/Q)


def embeddings(U):
    """The 4 archimedean images sigma_k(U), k in (Z/12)^* -- the torus eigenvalues."""
    return [sum(U.c[j] * cmath.exp(2j * math.pi * (k * j) / 12) for j in range(4))
            for k in PLACES]


def ndistinct(vals):
    return len({(round(v.real, 4), round(v.imag, 4)) for v in vals})


def main() -> None:
    # Gal = (Z/12)^* ~ (Z/2)^2; the three order-2 subgroups fix the three quadratic subfields
    assert PLACES == [1, 5, 7, 11] and all((k * k) % 12 == 1 for k in PLACES)
    subfields = {5: "Q(i)=Q(sqrt-1)  [the i: missing half / crossing / quartic twist]",
                 7: "Q(omega)=Q(sqrt-3) [CM: mu_6 frame, Frobenius angle, Hecke]",
                 11: "Q(sqrt 3)       [eps=2+sqrt3: regulator = toral entropy = CF worst case]"}
    print("Gal(Q(zeta12)/Q) = (Z/12)^* = {1,5,7,11} ~ (Z/2)^2; order-2 subgroups <-> subfields:")
    for s, name in subfields.items():
        print(f"  {{1,{s}}} fixes {name}")

    E = Curve.toy(79, 3); pi, p = E.pi, E.p
    Upi = Z12.from_omega(pi.a, pi.b)                         # the Frobenius / count move
    I = Z12(0, 0, 0, 1)                                     # i = zeta_12^3, the crossing
    iPi = I * Upi                                           # the quartic twist (note 29)

    print(f"\ncurve toy({p},3): pi = {pi}, sqrt(p) = {math.sqrt(p):.3f}")
    for name, U, subfield in (("pi  ", Upi, "Q(omega), sigma_7-fixed"),
                              ("i   ", I, "Q(i), sigma_5-fixed"),
                              ("i*pi", iPi, "no subfield")):
        e = embeddings(U)
        mods = sorted({round(abs(v), 3) for v in e})
        print(f"  {name}: {ndistinct(e)} distinct eigenvalues, |lambda| in {mods}   [{subfield}]")

    # the missing half, pinned:
    assert ndistinct(embeddings(Upi)) == 2                   # pi DOUBLED (sigma_7-fixed) = E x E
    assert ndistinct(embeddings(I)) == 2                     # i DOUBLED (sigma_5-fixed), = +-i
    assert ndistinct(embeddings(iPi)) == 4                   # i*pi resolved (no subfield)
    assert iPi.norm() == p * p                               # det = p^2 (quartic twist, note 29)
    # sigma_7 (fixes omega, sends i -> -i) is the place pi cannot see and that i*pi breaks.
    # PLACES = [1,5,7,11]; index 0 is sigma_1, index 2 is sigma_7:
    assert abs(embeddings(Upi)[0] - embeddings(Upi)[2]) < 1e-9     # sigma_1(pi) = sigma_7(pi): fixed
    assert abs(embeddings(iPi)[0] - embeddings(iPi)[2]) > 1e-6     # sigma_1(i*pi) != sigma_7(i*pi): broken

    print("\nTHE MISSING HALF = the sigma_7-degeneracy of pi (pi in Q(omega) is fixed by {1,7},")
    print("so its 4-dim torus rep is two identical blocks = E x E, note 28). The i-crossing is")
    print("sigma_7-anti-invariant (i -> -i); i*pi breaks the degeneracy into 4 distinct")
    print("eigenvalues = the quartic-twist abelian surface (note 29, det p^2). Nothing was")
    print("lost -- the half pi cannot see is the i-direction, recovered by the quartic twist.")
    print("OK: the torus frequency domain is Gal(Q(zeta12)/Q); the three subfields are the")
    print("three threads (CM/Hecke | i/missing-half | eps/regulator), unified in Z[zeta_12]")


if __name__ == "__main__":
    main()
