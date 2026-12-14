"""Local orientation and global translation. Run python3 -m notes.138_code.translated."""
from math import lcm
from unittest.mock import patch

from draft import Curve, TranslationSpectrum
from draft.k1_phase import FACTORS
from draft.tangent_walk import _order


def check_ring(ring, P):
    E, (X, Y) = ring.curve, ring.mark
    p, beta = E.p, E.beta
    z = ring.samples(P)
    assert ring.recover(z) == P
    if P is None or P in ring.steps:
        assert z.count(None) == int(P is not None)
        return
    x, y = P
    a, b, c = ring.moments(z)
    assert (a*y % p, b*y % p, c*y % p) == (x*x % p, -2*x*X % p, X*X % p)
    assert (b*b-4*a*c) % p == 0
    angle = ring.orientation(z)
    assert angle == -6*x*x*y*X*X*Y*pow(x**3-X**3, -2, p) % p
    # Covariance of the sampled array and the pure orientation mode under -phi.
    rotated = E.phi(P)
    rotated = (rotated[0], -rotated[1] % p)
    after = ring.samples(rotated)
    assert after == tuple(beta*v % p for v in (z[-1], *z[:-1]))
    assert ring.orientation(after) == -beta**2*angle % p
    assert ring.moments(after)[0] == -beta**2*a % p
    assert angle and a
    return a, angle


def rejected(fn, readings):
    try:
        fn(readings)
    except ValueError:
        return
    raise AssertionError("invalid readings accepted")


def check(name):
    E = Curve.named(name)
    p, N = E.p, E.order
    G = E.generator().xy()
    ring = TranslationSpectrum(E, G)
    assert len(set(ring.steps)) == 6
    # Known labels generate fixtures only. The measurement uses affine operations.
    starts = [E.mul(i, G) for i in (2, 5, 19, 73, 257, N//3, 10**30+7)]
    with patch.object(E, "mul", side_effect=AssertionError("unexpected scalar operation")), \
         patch.object(E, "scalar_ev", side_effect=AssertionError("unexpected label")):
        for P in (None, *ring.steps):
            check_ring(ring, P)
        for P in starts:
            points = TranslationSpectrum(E, P).steps
            modes = [check_ring(ring, B) for B in points]
            assert len({m[1] for m in modes}) == 6
            assert len({m[0] for m in modes}) == 6

        # Keep the reference fixed and walk by addition alone.
        P = E.add(G, G)
        readings = []
        for _ in range(66):
            readings.append(check_ring(ring, P))
            P = E.add(P, G)
        counts = []
        for values in zip(*readings):
            ratios = [b*pow(a, -1, p) % p for a, b in zip(values, values[1:])]
            counts.append(len(set(ratios)))
            assert len(set(ratios)) > 1

        rejected(ring.orientation, ring.samples(G))
        rejected(ring.moments, ring.samples(None))
        rejected(ring.recover, (None,)*6)
        z = ring.samples(starts[0])
        rejected(ring.recover, z[:-1])
        # Common translation of all readings preserves the three differences.
        shifted = tuple((v+1) % p for v in z)
        assert ring.moments(shifted) == ring.moments(z)
        rejected(ring.recover, shifted)

    # The exact field spectrum support is stable under both p and the CM units.
    d = _order(p % N, N, FACTORS[name][0])
    size = lcm(6, d)
    assert (N-1) % size == 0
    cosets = (N-1)//size
    assert cosets == {"secp160k1": 1, "secp192k1": 2,
                      "secp224k1": 1, "secp256k1": 2}[name]
    print(name, "42 orientations, 7 exceptions, 66 translates verified.",
          "distinct ratios (M0, F5)", counts, "minimum spectrum (N-1)/", cosets)


if __name__ == "__main__":
    for curve_name in FACTORS:
        check(curve_name)
