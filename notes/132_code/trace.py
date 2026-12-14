"""Relative measurements for Q = [a]G + [b]R. Run python3 -m notes.132_code.trace."""
from math import gcd

from draft import K1Phase
from draft.k1_phase import FACTORS


def affine(E, G, X, a, b):
    """F(X) = [a]G + [b]X, with G fixed."""
    return E.add(E.mul(a, G), E.mul(b, X))


def difference(E, X, Y):
    return E.add(X, E.mul(-1, Y))


def center(E, G, a, b):
    """Unique fixed point in the outer group if b != 1 modulo its order."""
    if (1-b) % E.order == 0:
        raise ValueError("translation has no unique center")
    return E.mul(a*pow(1-b, -1, E.order) % E.order, G)


def check_relative(phase, R, a, b):
    """Use affine points only. No outer scalar for R is supplied."""
    E, G = phase.curve, phase.walk.start
    Q = affine(E, G, R, a, b)
    assert difference(E, Q, E.mul(b, R)) == E.mul(a, G)
    if (1-b) % E.order:
        C = center(E, G, a, b)
        assert affine(E, G, C, a, b) == C
        assert difference(E, Q, C) == E.mul(b, difference(E, R, C))
    else:
        assert difference(E, Q, R) == E.mul(a, G)
    # A reference trace starting at G and a parallel trace starting at R.
    ref, obs = G, R
    for i in range(6):
        assert difference(E, obs, ref) == E.mul(pow(b, i, E.order), difference(E, R, G))
        ref = affine(E, G, ref, a, b)
        obs = affine(E, G, obs, a, b)
    # A common observation schedule X -> [u]X+[v]G, including H and translation.
    for u, v in ((2, 0), (phase.walk.scalar, 0), (1, 1), (phase.walk.scalar, 7)):
        P = affine(E, G, R, v, u)
        Y = affine(E, G, Q, v, u)
        assert difference(E, Y, E.mul(b, P)) == E.mul((u*a+(1-b)*v) % E.order, G)


def check_classes(phase):
    """Controlled inputs with known common ticks. G has tick 1."""
    E, N, p = phase.curve, phase.curve.order, phase.curve.p
    M = phase.modulus
    a, b = 3, 2
    c = a*pow(1-b, -1, M) % M
    C = center(E, phase.walk.start, a, b)
    assert C == E.mul(c % N, phase.walk.start)
    outputs, increments = set(), set()
    for i in range(32):
        r = phase.advance(1, i)
        q = (a+b*r) % M
        assert phase.orbit(r) == 0
        outputs.add(phase.orbit(q))
        assert (q-c) % M == b*(r-c) % M and gcd(r-c, M) == 1
        increments.add((phase.orbit(q-c)-phase.orbit(r-c)) % phase.orbits)
        # Moving only the inner sheet leaves the outer relation unchanged.
        other = (q+N) % M
        assert phase.labels(other)[0] == phase.labels(q)[0]
        assert (other-a-b*r) % M == N and (other-a-b*r) % p != 0
        if i in (0, 1, 31):
            R, Q = (E.mul(t % N, phase.walk.start) for t in (r, q))
            assert Q == affine(E, phase.walk.start, R, a, b)
    assert increments == {phase.orbit(b)}
    if E.name == "secp256k1":
        assert outputs == set(range(6)) and increments == {4}
    print(E.name, "uncentered output classes", len(outputs), "of", phase.orbits,
          "centered increments", sorted(increments))


if __name__ == "__main__":
    for name in FACTORS:
        phase = K1Phase(name)
        R = phase.walk.at(12345).point
        for a, b in ((3, 2), (5, 1), (2, 0), (7, -3)):
            check_relative(phase, R, a, b)
        check_classes(phase)
