"""Global winding checks. Run python3 -Werror -m notes.140_code.winding."""
from math import lcm

from draft import K1Phase, TranslationSpectrum
from draft.k1_phase import FACTORS
from draft.tangent_walk import _order


def compare_visits(phase, rings):
    """Generate two genuine returns. Only the outer point enters the rings."""
    walk = phase.walk
    j = 5
    assert j < walk.point_period and walk.lifts > 1
    steps = (j, j + walk.point_period)
    a, b = (walk.at(i) for i in steps)
    assert (a.visit, b.visit) == (0, 1)
    assert a.point == b.point and a.vector != b.vector
    assert walk.coefficient(a.point, a.vector) != walk.coefficient(b.point, b.vector)

    def observe(point):
        left, right = rings
        z, w = left.samples(point), right.samples(point)
        assert left.recover_pair(z, right, w) == point
        return left.modes(z) + right.modes(w)

    modes = observe(a.point)
    assert len(modes) == 12 and modes == observe(b.point)
    assert modes != observe(phase.curve.add(a.point, walk.start))

    # The common angle is a control computed from the supplied history.
    t, u = (phase.advance(1, i) for i in steps)
    k, alpha = phase.labels(t)
    assert phase.labels(u) == (k, b.coefficient)
    assert alpha == a.coefficient != b.coefficient
    assert phase.angle(t) != phase.angle(u)
    assert phase.from_angle(phase.angle(t)) == t


def check_wrap(E, G):
    """Check the canonical residue on known edges on both sides of the wrap."""
    N, p = E.order, E.p
    minus_G = G[0], -G[1] % p
    labels = {0, 1, N-2, N-1}
    if p < N:
        labels.add(p-1)  # reduction modulo p alone creates no defect
    for k in labels:
        P = E.mul(k, G)
        following = (k+1) % N
        assert E.add(P, G) == E.mul(following, G)
        defect = (following % p - k % p - 1) % p
        assert defect == (-N % p if P == minus_G else 0)
        assert bool(defect) == (k == N-1)
        assert (following - k - 1) % N == 0


def check(name):
    phase = K1Phase(name)
    E, G = phase.curve, phase.walk.start
    p, N = E.p, E.order
    rings = (TranslationSpectrum(E, G), TranslationSpectrum(E, E.add(G, G)))
    compare_visits(phase, rings)
    check_wrap(E, G)

    # Certify the order using the factored N-1 supplied with the curve.
    factors = FACTORS[name][0]
    d = _order(p % N, N, factors)
    assert pow(p, d, N) == 1
    assert all(pow(p, d//q, N) != 1 for q in set(factors) if d % q == 0)
    h = lcm(6, d)
    assert (N-1) % h == 0

    # Each translated x has one double pole. Allow branches at O and all poles.
    marks = {step for ring in rings for step in ring.steps}
    assert len(marks) == 12
    pole_degree = 2*len(marks)
    exceptions = 1 + len(marks)
    edges = N - 1 - 2*exceptions
    degree = -(-edges // (2*pole_degree))
    assert 2*pole_degree*(degree-1) < edges <= 2*pole_degree*degree
    print(name, "12 equal modes, distinct tangent and angle, wrap verified.",
          f"d=(N-1)/{(N-1)//d}, h=(N-1)/{(N-1)//h},",
          f"minimum degree bound has {degree.bit_length()} bits")


if __name__ == "__main__":
    for curve_name in FACTORS:
        check(curve_name)
