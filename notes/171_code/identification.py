"""Run python3 -Werror -m notes.171_code.identification from the repository root."""
from collections import Counter

from draft import Eis, EisensteinCover, JetAlgebra, JetCover, PointAction, SeededWalk, W

H = Eis(6, 3)
O = (None, None)


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("invalid presentation accepted")


def check(C):
    pair, G = C.pair, C.marks
    p, q = pair.curve.p, pair.curve.order
    P = C.points(H)
    f = PointAction(pair, G, P)
    identity = PointAction(pair, G, G)
    assert f.matches(H) and f.matches(H+C.period)
    assert f.add(identity).matches(H+1)
    assert f.then(f.inverse()) == identity
    assert f.inverse().then(f).image == P
    assert f.then(f.rebase(H)).matches(H**2)
    assert f.rebase(Eis(2)).matches(H)
    reject(f.then, f)
    reject(f.add, f.rebase(Eis(2)))
    reject(f.rebase, C.pi)
    reject(PointAction, pair, (None, G[1]), P)
    left = PointAction(pair, G, C.points(C.pi))
    right = PointAction(pair, G, C.points(1-C.pi))
    assert left.add(right) == identity
    reject(left.inverse)
    assert left.sample(1-C.pi)[1] == O
    assert right.sample(C.pi)[1] == O

    # In this finite check all scalar inputs are generated explicitly.
    # The toolkit itself has no point-to-label lookup.
    graph = {}
    images = Counter()
    fixed = C.points(Eis(2))
    g = PointAction(pair, fixed, P)
    assert g.matches(C.join(C.labels(H)[0]*pow(2,-1,q), C.labels(H)[1]*pow(2,-1,p)))
    assert g.sample(Eis(2))[1] == f.sample(Eis(2))[1]
    for i in range(C.modulus):
        z = Eis(i)
        X, Y = f.sample(z)
        assert X not in graph and Y == pair.act(H, X)
        graph[X] = Y
        images[PointAction(pair,G,X).invertible] += 1
        # Changing the mark multiplies both coordinates of the graph by 2.
        assert f.rebase(Eis(2)).sample(z) == f.sample(2*z)
        assert g.sample(z) == (C.points(2*z), C.points(H*z))
    assert len(graph) == C.modulus
    assert images[True] == (p-1)*(q-1)
    assert graph[fixed] == C.points(2*H) != g.image
    # One aligned step for each possible intermediate generator.
    for i in range(C.modulus):
        if i % p and i % q:
            B = C.points(Eis(i))
            step = PointAction(pair,G,B).then(PointAction(pair,B,P))
            assert step == f
    print('states', len(graph), 'units', images[True], 'singular', images[False])

    # A complete jet multiplier supplies evaluation outside the graph chart.
    for level in (1,2):
        J = JetCover(C, level=level)
        A = JetAlgebra(J)
        for z in (H, H+C.period, C.pi, W, Eis(0)):
            X = J.from_address(z)
            arrow = PointAction(pair,G,J.lower(X))
            assert arrow.matches(z)
            for y in (Eis(1), H, 1-W, 1-C.pi):
                Q, R = arrow.sample(y)
                assert A.act_on_points(X,Q) == R
        assert (J.from_address(H) == J.from_address(H+C.period)) == (level == 1)
        assert J.lower(J.from_address(H)) == J.lower(J.from_address(H+C.period))
        assert J.lift(P) != J.from_address(H)
        assert not A.descends(J.lift(P))
    print('P', P, '2G', fixed, '2P', graph[fixed], 'graph and jets passed')


if __name__ == '__main__':
    check(EisensteinCover.from_primes(13,7))
    check(SeededWalk(3).cover)
