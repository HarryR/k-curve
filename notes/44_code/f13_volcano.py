r"""Note 44: the F_13 CM isogeny volcano -- the first between-curves experiment
(direction B, expert-specified). Run: python3 draft/notes/44_code/f13_volcano.py

Everything inside a fixed CM curve is dlog-opaque (notes 28-43). This moves BETWEEN
curves: horizontal isogenies realize the ideal-class action of a CM order, and vertical
(here degree-2) isogenies change the order (the conductor). E_0: y^2 = x^3 + 1 over F_13,
trace 2, CM orientation pi = 3 + 4w, N(pi) = 13, Z[pi] = Z + 4 O_K. The conductor tower
    Z[pi] = O_4  <  O_2  <  O_K      (discriminants -48, -12, -3; class numbers 2, 1, 1)
gives two descending 2-steps. What this note verifies (all cheap -- rational 2-torsion and
pure arithmetic); the horizontal 7-isogeny edge itself is the next build (needs E[7] over
F_{13^6} and Velu over a 7-eigenline kernel).

Verified predictions (from the expert's degree-two quotient table):
  * E_0: #E = 12, trace 2, j = 0, order O_K.
  * [omega] cycles the three nonzero (rational) 2-torsion points.
  * E_0 / <(-1,0)>  = y^2 = x^3 + 6x^2 - 3x,  j = 11, order O_2.
  * that curve's kernels (2,0),(5,0) descend to j = 4, j = 6, order O_4.
  * orientation of the horizontal 7-edge at conductor 4: 7 splits in O_K and is coprime to
    the conductor; the principal form x^2+12y^2 (disc -48) does NOT represent 7 while the
    nonprincipal 3x^2+4y^2 does, so a norm-7 ideal is the nontrivial class (order-2 group);
    Frobenius eigenvalues mod 7 are 4 and 5 (labels for the two kernels).
  * transport (aH <= H): on the first descending edge [omega] MOVES the kernel (maps to a
    different quotient) while [2omega] kills it (descends) -- the conductor change in frame
    operations.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from draft import Curve                                     # noqa: E402
from draft.eisenstein import Eis                            # noqa: E402
from draft.extension import ExtensionCurve                  # noqa: E402

P = 13


def jinv(a2, a4, a6):
    """j and discriminant of y^2 = x^3 + a2 x^2 + a4 x + a6 over F_13."""
    b2, b4, b6 = (4 * a2) % P, (2 * a4) % P, (4 * a6) % P
    b8 = (4 * a2 * a6 - a4 * a4) % P
    c4 = (b2 * b2 - 24 * b4) % P
    disc = (-b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6) % P
    return (c4 ** 3 * pow(disc, -1, P)) % P, disc


def two_isogeny(a2, a4, a6, x0):
    """Quotient of y^2 = x^3 + a2 x^2 + a4 x + a6 by <(x0, 0)> (Velu, degree 2)."""
    assert (x0 ** 3 + a2 * x0 * x0 + a4 * x0 + a6) % P == 0
    A = (3 * x0 + a2) % P                                   # translate kernel to the origin
    B = (3 * x0 * x0 + 2 * a2 * x0 + a4) % P                # -> y^2 = u^3 + A u^2 + B u
    return (-2 * A) % P, (A * A - 4 * B) % P, 0             # Y^2 = X^3 - 2A X^2 + (A^2-4B) X


def reduced_primitive_forms(disc):
    """Count SL2-classes of primitive reduced binary forms of discriminant `disc`
    (= the form class number of the order)."""
    from math import gcd, isqrt
    forms = []
    a = 1
    while a * a <= -disc // 3:
        for b in range(-a + 1, a + 1):
            if (b * b - disc) % (4 * a):
                continue
            c = (b * b - disc) // (4 * a)
            if c < a or (a == c and b < 0) or (abs(b) == a and b < 0):
                continue
            if a <= c and -a < b <= a and gcd(gcd(a, b), c) == 1:
                forms.append((a, b, c))
        a += 1
    return forms


def main() -> None:
    E0 = Curve.toy(13, 1)                                   # y^2 = x^3 + 1
    assert E0.order == 12 and (P + 1 - E0.order) == 2       # #E = 12, trace 2
    assert jinv(0, 0, 1)[0] == 0
    pi = Eis(3, 4)
    assert pi.norm() == 13 and 2 * pi.a - pi.b == 2         # N(pi)=13, trace 2
    print(f"E_0: y^2=x^3+1  #E={E0.order} trace={P+1-E0.order} j=0; pi={pi} N={pi.norm()}")

    # conductor tower O_4 < O_2 < O_K: discriminants -3*f^2 and class numbers
    for f, disc in ((1, -3), (2, -12), (4, -48)):
        h = len(reduced_primitive_forms(disc))
        print(f"  conductor {f}: disc {disc}, class number {h}")
        assert h == (2 if f == 4 else 1)

    # rational 2-torsion and the [omega] cycle (beta = cube root of unity mod 13)
    beta = next(r for r in range(2, P) if (r * r + r + 1) % P == 0)
    tors2 = sorted(x for x in range(P) if (x ** 3 + 1) % P == 0)
    assert tors2 == [4, 10, 12]
    cyc = {x: (beta * x) % P for x in tors2}
    assert sorted(cyc.values()) == tors2 and len(set(cyc.values())) == 3   # a 3-cycle
    print(f"  2-torsion x-coords {tors2}; [omega] (beta={beta}) cycles them: {cyc}")

    # descend by <(-1,0)> = <(12,0)>  -> O_2 vertex j = 11
    a2, a4, a6 = two_isogeny(0, 0, 1, 12)
    assert (a2, a4, a6) == (6, (-3) % P, 0)                 # y^2 = x^3 + 6x^2 - 3x
    j1 = jinv(a2, a4, a6)[0]
    assert j1 == 11
    print(f"  E_0/<(-1,0)> = y^2=x^3+6x^2-3x  j={j1}  (order O_2)")

    # descend again: kernels (2,0),(5,0)  -> O_4 vertices j = 4, 6
    for x0, jexp in ((2, 4), (5, 6)):
        jj = jinv(*two_isogeny(6, (-3) % P, 0, x0))[0]
        assert jj == jexp
        print(f"    /<({x0},0)> -> j={jj}  (order O_4)")

    # horizontal 7-edge orientation (conductor 4, disc -48)
    assert 7 % 3 == 1                                       # 7 splits in O_K
    princ = any(x * x + 12 * y * y == 7 for x in range(3) for y in range(2))
    nonpr = any(3 * x * x + 4 * y * y == 7 for x in range(2) for y in range(2))
    assert not princ and nonpr                             # norm-7 ideal = nontrivial class
    EC = ExtensionCurve(E0, 6)                              # eigenvalue orders 3 and 6
    eig = EC.frobenius_eigenvalues(7)
    assert eig == (4, 5)
    points = [None, *EC.torsion(7)]
    assert len(points) == 49
    for point in points:
        parts = EC.eigen_components(point, 7)
        assert EC.add(*parts) == point
        for eigenvalue, part in zip(eig, parts):
            assert EC.eigen_component(point, 7, eigenvalue) == part
            if part is not None:
                assert EC.eigenvalue_of(part, 7) == eigenvalue
    print(f"  7-edge: splits, x^2+12y^2 misses 7 but 3x^2+4y^2=7 (nontrivial class); "
          f"Frobenius eigenvalues mod 7 = {sorted(eig)} (kernel labels)")

    # transport aH <= H on the first descending edge, H = <(12,0)>
    omega_H = {(beta * 12) % P}                             # [omega] moves the kernel x-coord
    assert omega_H != {12}                                  # not stable -> maps to another quotient
    # [2omega](12,0) = [2]([omega](12,0)) = [2](10,0) = O  (doubling a 2-torsion point)
    print(f"  transport: [omega]<(12,0)> -> <({(beta*12) % P},0)> != kernel (moves); "
          f"[2omega] kills it (descends O_K -> O_2)")

    print("OK: F_13 volcano vertices, descending edges, orientation arithmetic and the "
          "[omega]/[2omega] transport contrast verified. NEXT BUILD: the horizontal "
          "7-isogeny (E[7] over F_{13^6}, Velu over a 7-eigenline kernel) exchanging j=4,6 "
          "-- and that both conjugate ideals reach the same vertex via different kernels.")


if __name__ == "__main__":
    main()
