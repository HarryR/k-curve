"""Compare flat, circular and three-phase projections. Run python3 -Werror -m notes.115_code.normals."""
from argparse import ArgumentParser
from collections import Counter
from math import cos, degrees, sin, sqrt, tau
from cmath import phase

import numpy as np

from draft import CompanionPair, Curve, Eis
from draft.eisenstein import UNITS


def phases(z, modulus):
    """The two turns of z/modulus, with a common Eisenstein orientation."""
    numerator = z*modulus.conj()
    n = modulus.norm()
    return numerator.a % n / n, numerator.b % n / n


def circular(s, t, radius):
    """The usual 3D drawing with major radius 1."""
    u, v = tau*s, tau*t
    r = 1 + radius*cos(v)
    return r*cos(u), r*sin(u), radius*sin(v)


def three_phase(s, t, radius):
    """Flat hexagonal metric on a torus in three orthogonal complex planes."""
    return tuple(radius*f(tau*x) for x in (s, t, s-t) for f in (cos, sin))


def embedding(z):
    return complex(z.a-z.b/2, z.b*sqrt(3)/2)


def check(pair, main=False):
    E, F = pair.curve, pair.companion
    rho = E.annihilator()
    ratio = sqrt(E.p/E.order)
    assert F.annihilator() == -E.pi.conj()
    # Labels j in the companion use the common orientation, i.e. j/pi.
    targets = [phases(Eis(j), E.pi) for j in range(E.p)]
    exact = []
    for k in range(E.order):
        z = Eis(k)
        y, residual = pair.project_address(z)
        expected = pair.transfer_label(k)
        assert E.ev(y) == expected == F.scalar_ev(y.conj())
        assert residual == z % rho
        # Moving the lift one cell in any direction changes only the target period.
        for unit in UNITS:
            assert pair.project_address(z+unit*rho) == (y+unit*E.pi, residual)
        exact.append(expected)

    # Check the geometric interpretation separately, using actual distances
    # to all target samples. This exhaustive search is a test only.
    mapped = {}
    for embed in (circular, three_phase):
        radius = .405*ratio
        sites = np.array([embed(s, t, radius) for s, t in targets])
        nearest = []
        for k in range(E.order):
            projected = embed(*phases(Eis(k), rho), radius)
            d2 = np.sum((sites-projected)**2, axis=1)
            nearest.append(int(d2.argmin()))
            if embed is three_phase:
                assert np.partition(d2, 1)[1] > min(d2) + 1e-12
        mapped[embed] = nearest
    assert mapped[three_phase] == exact
    matches = sum(i == j for i, j in zip(mapped[circular], exact))
    if main:
        assert matches == 61 and mapped[circular][3] == 58 and exact[3] == 3
        assert Counter(Counter(exact).values()) == {1: 61, 2: 18}
    print(f"{E.order} -> {E.p}: circular {matches}/{E.order}, three-phase {E.order}/{E.order}")


def example(pair):
    E = pair.curve
    rho = E.annihilator()
    similarity = embedding(E.pi)/embedding(rho)
    print("scale", abs(similarity), "rotation in degrees", degrees(phase(similarity)))
    H = Eis(6, 3)
    for z in (H, H % rho, Eis(14)):
        y, r = pair.project_address(z)
        print("source", z, "site", y, "label", E.ev(y), "centered residual", r)
        assert E.ev(y) == 36 and r == Eis(-5, -5)
    y, r = pair.project_address(H)
    assert y == Eis(5, 2) and E.ev(H) == 13
    # The scaled point stays in H's cell without the rotation.
    delta = embedding(H)*(abs(similarity)-1)
    assert all(abs(delta) < abs(delta-embedding(u)) for u in UNITS)
    assert (E.pi*H-rho*H).norm() == 27 and r.norm() == 25
    print("squared distances to sites for 13 and 36:", "27/97", "25/97")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    pair = CompanionPair(Curve.j0(79, 3), Curve.j0(97, 5), (1, 43))
    example(pair)
    if not args.example:
        check(pair, main=True)
        for p, b, c in [(97, 5, 3), (31, 3, 7), (67, 2, 13), (97, 10, 5),
                        (109, 11, 29), (139, 2, 2), (661, 23, 5)]:
            E = Curve.j0(p, b)
            F = Curve.j0(E.order, c)
            check(CompanionPair(E, F, next(iter(F.all_points()))))
