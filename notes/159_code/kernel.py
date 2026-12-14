"""Run python3 -Werror -m notes.159_code.kernel from the project root."""
from math import gcd, lcm
from draft import Eis, SeededWalk, K1Phase
from draft.norm_one import Rotation
from draft.k1_phase import FACTORS


def check_layer(E, h):
    p, q = E.p, E.order
    M = q*p
    k, a = h.labels(E)
    step = h.with_layer(E, 1)
    flat = h.with_layer(E, 0)
    assert step.same_action(flat, E)
    assert (step.layer(E), flat.layer(E)) == (1, 0)
    D = lcm(p-1, q-1)
    assert gcd(D, M) == 1
    assert flat.power_mod(E, D).b % (M*M) == 0
    assert step.power_mod(E, D).b % (M*M) != 0
    assert step.power_mod(E, M*D).b % (M*M) == 0
    for n in (-3, 0, 1, 5, 101, 1253, 10**75+3):
        u = step.power_mod(E, n)
        assert u.labels(E) == (pow(k, n, q), pow(a, n, p))
        assert u.layer(E) == n % M
        assert u.inverse().layer(E) == -n % M
        assert (u*h).layer(E) == (n+h.layer(E)) % M
        assert u.same_action(step.power_mod(E, n, 1), E)
    # K_1/K_d has order M^(d-1), attained by this direction.
    generator = Rotation.hidden(E, 1)
    for d in (2, 3, 4):
        period = M**(d-1)
        assert generator.power_mod(E, period, d).b % M**d == 0
        for prime in (p, q):
            assert generator.power_mod(E, period//prime, d).b % M**d
    # Simultaneous additive relation on constructed points.
    x, y = 17, 43
    A, B = -7, 13
    relation = (Rotation.hidden(E, x).power_mod(E, A)
                * Rotation.hidden(E, y).power_mod(E, B))
    assert relation.layer(E) == (A*x+B*y) % M
    return step


def toy():
    cover = SeededWalk(3).cover
    E = cover.pair.curve
    q, p = E.order, E.p
    M = q*p
    step = check_layer(E, Rotation.lift(E, 14, 13))
    for n in (5, 101, 1253, 5+1248*M):
        action = step.power_mod(E, n)
        print('step', n, action.labels(E), 'layer', action.layer(E))
    assert step.power_mod(E, 5).same_action(step.power_mod(E, 1253), E)
    assert step.power_mod(E, 5).layer(E) != step.power_mod(E, 1253).layer(E)
    # A signed point pair constructed with the same additive labels.
    for n in (0, 1, M-1, 13*43-7*17):
        u = Rotation.hidden(E, n)
        assert u.labels(E) == (1, 1)
        assert cover.points(Eis(u.layer(E))) == (
            E.mul(n, cover.marks[0]), cover.pair.companion.mul(n, cover.marks[1]))
    A, B = Rotation(67, 79), Rotation(14, 79)
    assert (A*A).same_action(B, E) and A*A != B
    assert (A*A*B.inverse()).layer(E) == 5916
    assert not B.square_roots() and len((A*A).square_roots()) == 2
    assert all(u*u == A*A for u in (A*A).square_roots())
    assert {u.labels(E) for u in (A*A).square_roots()} == {(14, 1), (83, 78)}
    for k in (14, 83):
        for a in (1, 78):
            v = Rotation.lift(E, k, a).with_layer(E, B.layer(E)*pow(2, -1, M))
            assert ((v*v)*B.inverse()).b % M**2 == 0
            assert v*v != B
    counts = [0, 0]
    for k in range(1, q):
        for a in range(1, p):
            u = Rotation.lift(E, k, a)
            v = u*Rotation.hidden(E, k+a)
            assert u.same_action(v, E)
            assert (v.layer(E)-u.layer(E)) % M == k+a
            square = u*u
            assert u in square.square_roots()
            counts[0] += pow(k, (q-1)//2, q) == pow(a, (p-1)//2, p) == 1
            counts[1] += square.same_action(B, E)
    assert counts == [1872, 4]
    print('all 7488 unit actions checked')


if __name__ == '__main__':
    toy()
    for name in FACTORS:
        phase = K1Phase(name)
        check_layer(phase.curve, Rotation.lift(phase.curve, *phase.labels(phase.multiplier)))
        print(name, 'kernel and exponent tests OK')
