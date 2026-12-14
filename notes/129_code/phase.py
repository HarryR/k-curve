"""Check both orientations on all named k1 curves. Run python3 -m notes.129_code.phase."""
from math import gcd, lcm, prod

from draft import Eis, EisensteinCover, K1Phase, W
from draft.k1_phase import FACTORS


# (outer index, inner index, common divisor, doubling increment) for H and conjugate.
EXPECTED = {
    "secp160k1": ((2, 5, 3, 3), (1, 10, 3, 3)),
    "secp192k1": ((1, 1, 6, 3), (1, 2, 3, 0)),
    "secp224k1": ((2, 3, 3, 2), (1, 3, 6, 11)),
    "secp256k1": ((1, 2, 3, 4), (1, 1, 6, 4)),
}


def check_order(x, m, factors, period):
    assert prod(factors) == m-1 and (m-1) % period == 0
    assert pow(x, period, m) == 1
    assert all(pow(x, period//q, m) != 1 for q in set(factors) if period % q == 0)


def six_way(q, tick, conjugate):
    """Independent characterization on secp256k1 using the toolkit roots."""
    E = q.curve
    N, p = E.order, E.p
    k, a = q.labels(tick)

    def cubic(x, modulus, root):
        return (1, root, root*root % modulus).index(pow(x, (modulus-1)//3, modulus))

    u, v = cubic(k, N, E.glv_lambda()), cubic(a, p, E.beta)
    parity = int(pow(a, (p-1)//2, p) != 1)
    if conjugate:
        parity ^= int(pow(k, (N-1)//2, N) != 1)
    return (3*parity + 4*(v-u)) % 6


def check(name, conjugate):
    q = K1Phase(name, conjugate=conjugate)
    E, w = q.curve, q.walk
    N, p = E.order, E.p
    M, T, g = w.point_period, w.tangent_period, w.common
    a, b, shared, double = EXPECTED[name][conjugate]
    assert (M*a, T*b, g) == (N-1, p-1, shared)
    assert w.period == lcm(M, T) and w.lifts*b*g == p-1
    assert q.orbits == a*b*g
    assert q.period.norm() == q.modulus == N*p
    assert q.labels(q.multiplier) == (w.scalar, w.multiplier)
    assert w.scalar**2 % N != 2
    assert q.step**2 == 27*(1+W if not conjugate else -W)
    check_order(w.scalar, N, FACTORS[name][0], M)
    check_order(w.multiplier, p, FACTORS[name][1], T)
    assert q.orbit(q.tick(W)) == 0
    assert q.orbit(-1) == q.orbit(q.tick(q.step.conj())) == q.orbits//2
    assert q.orbit(2) == double
    for i in range(q.orbits):
        # Exhaust the projected signature group. Each orbit has g signatures.
        t = pow(12, i, q.modulus)
        for j in range(g):
            x = q.advance(t, j)
            assert q.orbit(x) == i
            assert q.orbit(2*x) == (i+double) % q.orbits
            if name == "secp256k1":
                assert six_way(q, x, conjugate) == i
    for x in (0, N, p):
        assert q.from_angle(q.angle(x)) == x
        assert q.tick(q.address(x)) == x
        try:
            q.orbit(x)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted a zero component")

    # Only the geometric cross-check chooses a companion model and affine mark.
    # Keep the named outer equation and its standard generator unchanged.
    reference = EisensteinCover.from_pi(E.pi)
    F = reference.pair.companion
    cover = EisensteinCover.from_pi(E.pi, constants=(E.b, F.b),
                                   marks=(w.start, reference.marks[1]))
    for j in (0, 1, -1, M, w.period-1, 10**100+7):
        t = q.advance(1, j)
        z = q.address(t)
        assert q.advance(t, -j) == 1
        assert z == pow(q.step, j % w.period, q.period)
        assert q.labels(t) == cover.labels(z)
        assert q.join(*q.labels(t)) == q.tick(z) == t
        assert cover.phases(z)[0][0]*q.modulus == q.angle(t)
        assert q.from_angle(q.angle(t)) == t
        assert q.orbit(t) == 0
        assert q.orbit(t*12) == 1
        assert q.tick(cover.move(z, linear=q.step, offset=Eis(1))) == (t*q.multiplier+1) % q.modulus
        obs = w.at(j)
        state = (obs.point, obs.coefficient)
        assert q.scale_state(t, w.start, 1) == state
        angle = q.scale_state(q.angle(1), *state)
        assert angle == q.scale_state(q.angle(t), w.start, 1)
        assert q.scale_state(q.from_angle(1), *angle) == state
        assert cover.points(z) == cover.pair.encode(*state)
    assert gcd(w.scalar, N) == gcd(w.multiplier, p) == 1
    print(name, "conjugate" if conjugate else "H", "indices", a, b,
          "gcd", g, "lifts (p-1)/", b*g, "orbits", q.orbits,
          "doubling +", double, "period bits", w.period.bit_length())


if __name__ == "__main__":
    for curve_name in EXPECTED:
        for orientation in (False, True):
            check(curve_name, orientation)
