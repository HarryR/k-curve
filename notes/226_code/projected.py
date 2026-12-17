"""Run python3 -m notes.226_code.projected from the repository root."""
from collections import Counter
from math import gcd, lcm

from draft import BN254, BLS12_381, Curve, ToyPairing


def direct(p, b):
    E = Curve.j0(p, b)
    return ToyPairing(E, E.order)


def inspect(T, mark=None):
    E, r, k = T.EC, T.r, T.k
    p = E.base.p
    P = E.embed(mark) if mark else T.G1
    Q = T.G2
    t = T.pair(P, Q)
    assert t != E.F.one() and t**r == E.F.one()
    assert T.pair(P, E.frobenius(Q)) == t**p
    assert T.pair(E.frobenius(P), Q) == t
    powers = [E.F.one()]
    for _ in range(1, r):
        powers.append(powers[-1] * t)
    assert len(set(powers)) == r
    traces = {}
    degrees = {1} | {k//m for m in (2, 3) if k % m == 0}
    for d in sorted(degrees):
        step = pow(p, d, r)
        orbit = [pow(step, i, r) for i in range(k//d)]
        assert len(set(orbit)) == k//d and sum(orbit) % r == 0
        # Relative norm is one. Compute the relative trace by conjugate indices.
        values = [sum((powers[a*i % r] for i in orbit), E.F.zero()) for a in range(r)]
        assert all(v**(p**d) == v for v in set(values))
        traces[d] = values
    if k % 6 == 0:
        assert len(set(zip(traces[k//2], traces[k//3]))) == r
    print(p, r, k, 'trace degree: (distinct, fibre-size histogram)',
          {d: (len(set(v)), dict(Counter(Counter(v).values()))) for d,v in traces.items()})
    return t, [v.c[0] for v in traces[1]]


def rectangle():
    left, right = direct(79, 3), direct(97, 5)
    A, B = (50, 5), (1, 43)
    (u, ta), (v, tb) = inspect(left, A), inspect(right, B)
    for n, C, D in [(14,(25,67),(5,79)), (15,(53,53),(75,67)),
                    (29,(21,10),(16,67)), (210,(74,6),(69,13)),
                    (2148,(25,67),(75,67)), (5544,(53,53),(5,79))]:
        assert left.pair(left.EC.embed(C), left.G2) == u**n
        assert right.pair(right.EC.embed(D), right.G2) == v**n
    M = 79*97
    w = (5530*79 + 2134*97) % M
    assert w == 176 == pow(2, 255, M)
    assert lcm(left.k, right.k) == 624//gcd(255, 624) == 208
    assert pow(w, pow(85, -1, 208), M) == 8
    # Independent check with the actual affine y coordinates.
    E, F = left.EC.base, right.EC.base
    a, b = A, B
    labels, phase, joint = {}, {}, set()
    for i in range(624):
        ys = (a[1], b[1])
        labels.setdefault(ys, []).append(i)
        pair = ta[pow(2,i,97)], tb[pow(2,i,79)]
        assert phase.setdefault(i % 3, pair) == pair
        joint.add((ys, pair))
        a, b = E.add(a, a), F.add(b, b)
    assert (a,b) == (A,B) and len(labels) == 208
    assert all(ns == [ns[0], ns[0]+208, ns[0]+416] for ns in labels.values())
    assert {255*i % 624 for i in range(208)} == set(range(0,624,3))
    assert len({255*i % 208 for i in range(208)}) == 208
    assert len(set(phase.values())) == 3 and len(joint) == 624
    assert all(len(set(column)) == 3 for column in zip(*phase.values()))
    print('trace phase', phase, 'joint', len(joint))
    print('Frobenius multiplier', w, 'inverse stride', pow(85,-1,208))


if __name__ == '__main__':
    rectangle()
    for toy in (direct(7,3), direct(13,6), ToyPairing(Curve.toy(43,6),13)):
        inspect(toy)
    for family, seeds in ((BN254, (-1,1)), (BLS12_381, (-2,4))):
        for seed in seeds:
            inspect(ToyPairing.from_family(family, seed))
