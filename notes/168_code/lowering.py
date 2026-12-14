"""Run python3 -Werror -m notes.168_code.lowering from the repository root."""
from draft import (Curve, Eis, EisensteinCover, FormalJet, JetCover, SeededWalk, W)
from draft.k1_phase import FACTORS

H = Eis(6, 3)
O = (None, None)


def reject(f, arg):
    try:
        f(arg)
    except ValueError:
        return
    raise AssertionError("invalid input accepted")


def laws(C):
    J = JetCover(C)
    pi = C.pi
    G, R = C.marks
    X = J.from_address(Eis(1))
    V = J.lift(C.marks)
    assert J.lower(V) == C.marks
    assert J.outer_points(V[0]) == (G, None)
    assert J.inner_points(V[1]) == (None, R)
    reject(J.address, V)
    reject(J.outer.lower, (0,0))
    reject(J.outer.lower, FormalJet(0))
    assert J.act(pi, X) == (V[0], FormalJet(1))
    assert J.act(1-pi, X) == (FormalJet(1), V[1])
    assert J.add(J.act(pi, X), J.act(1-pi, X)) == X
    assert J.add(X, J.act(Eis(-1), V)) == (FormalJet(1), FormalJet(1))
    assert J.add(V, J.act(Eis(-1), V)) == O
    for alpha in (W, 1-W, H, Eis(2), -H, pi, 1-pi, C.reflection, C.period):
        Y = J.act(alpha, X)
        assert Y == J.from_address(alpha)
        assert J.lower(Y) == C.points(alpha)
        assert J.act(alpha, V) == J.lift(C.points(alpha))
        assert J.outer_points(Y[0]) == J.inner_points(Y[1]) == C.points(alpha)
        assert J.address(Y) == alpha % C.period
    for jet, Q, T in zip((J.outer, J.inner), X, J.act(H, X)):
        assert jet.multiple(C.scalar_tick(*C.labels(H)), Q) == T
    assert J.move(X, H, Eis(1)) == J.from_address(H+1)
    assert J.lower(J.move(V, H, Eis(1))) == C.motion(H, Eis(1))(C.marks)
    assert J.add(V, J.lift(C.points(H))) == J.lift(C.points(H+1))
    # Transporting the model with s=1+p/(6b) preserves the kernel coordinate.
    other = JetCover(C, (1,1))
    for jet, Q, Qnew in zip((J.outer, J.inner), X, other.from_address(Eis(1))):
        E = jet.curve
        p = E.p
        s = 1+p*pow(6*E.b, -1, p)
        assert Qnew == (Q[0]*s*s % (p*p), Q[1]*s**3 % (p*p))
        assert jet.multiple(-p*E.order, Q) is None
        assert jet.multiple(E.order, Q) == FormalJet(E.order % p)
        assert jet.multiple(p, Q) == jet.torsion(E.mul(p,jet.lower(Q)))


def exhaust(C):
    J = JetCover(C)
    X = J.from_address(Eis(1))
    V = O
    states = []
    for i in range(C.modulus):
        P, R = J.lower(V)
        assert J.outer_points(V[0]) == J.inner_points(V[1]) == (P, R)
        assert J.outer.join(*J.outer.split(V[0])) == V[0]
        assert J.inner.join(*J.inner.split(V[1])) == V[1]
        assert C.labels(J.address(V)) == (i % J.inner.curve.p, i % J.outer.curve.p)
        states.append(V)
        V = J.add(V, X)
    assert V == O
    assert all(len(set(column)) == C.modulus for column in zip(*states))
    for i, V in enumerate(states):
        assert J.act(H, V) == states[C.scalar_tick(*C.labels(H))*i % C.modulus]
        assert J.act(C.reflection, V) == states[C.scalar_tick(1,-1)*i % C.modulus]
        indices = range(C.modulus) if C.modulus < 100 else (i, -i, 3-i, 17*i+1)
        for j in indices:
            assert J.add(V, states[j % C.modulus]) == states[(i+j) % C.modulus]
    print('states per extension', len(states), 'passed')


if __name__ == '__main__':
    for cover in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        laws(cover)
        exhaust(cover)
    for name in FACTORS:
        E = Curve.named(name)
        cover = EisensteinCover.from_pi(E.pi, constants=(E.b, None))
        J = JetCover(cover)
        base = (E.generator().xy(), cover.marks[1])
        assert J.lower(J.act(H, J.lift(base))) == cover.pair.act(H, base)
        laws(cover)
        print(name, 'both extensions passed')
