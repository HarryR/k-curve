"""Compare clock, cover and point observations on note 193's finite examples."""
from collections import defaultdict
from importlib import import_module
from itertools import product

from draft import Chord, EisensteinCover, Hurwitz, JetCover, SeededWalk

nearest = import_module("notes.193_code.hulls").nearest
volume = import_module("notes.93_code.volume")


def wedge(u, v):
    return (u.conj()*v).b


def geometry(E, J, P):
    points = []
    for _ in range(8):
        points.append(P)
        P = E.add(P, P)
    slopes = tuple(Chord.through(E, P, Q).slope if P else None
                   for P, Q in zip(points, points[1:]))
    h = volume.coords([Hurwitz.from_eis_coords(a, b)
                       for a, b in volume.area.samples(E, points)])
    volumes = tuple(int(volume.volume(volume.signature(h[i:i+4]))) for i in range(5))
    normal = tuple(J.normal(P) if P else None for P in points)
    tangents = tuple(J.tangent(P) for P in points)
    return slopes, volumes, normal, tangents


def experiment(C, reverse=False):
    jets = JetCover(C)
    i, j = (1, 0) if reverse else (0, 1)
    A, B = (jets.outer, jets.inner)
    outer, inner = (A, B)[i], (A, B)[j]
    q, p = outer.curve.order, inner.curve.order

    def join(x, y):
        return C.join(y, x) if reverse else C.join(x, y)

    U, V = join(1, 0), join(0, 1)
    scale = wedge(U, V)
    assert scale
    groups = defaultdict(lambda: defaultdict(set))
    examples = {}
    traces = {}
    mismatch = 0
    areas = defaultdict(set)
    for b in range(p):
        z = join(1, b)
        pair = C.points(z)
        X = jets.from_address(z)[i]
        assert outer.lower(X) == pair[i]
        assert outer.split(jets.lift(pair)[i]) == (pair[i], 0)
        groups['outer'][geometry(outer.curve, outer, pair[i])].add(b)
        names = ('slope', 'volume', 'normal', 'tangent')
        readings = geometry(inner.curve, inner, pair[j])
        traces[b] = readings
        for name, reading in zip(names, readings):
            groups[name][reading].add(b)
        reps = []
        centered = []
        for k in range(8):
            P, digit = outer.split(X)
            assert digit == (2**k*b) % p
            assert P == outer.curve.mul(2**k, pair[i])
            reps.append(nearest((2**k-1)%q, (digit-b)%p, q, p))
            centered.append(join(2**k-1, digit-b))
            X = outer.add(X, X)
        native = tuple(wedge(centered[1], w) for w in centered[2:])
        groups['centered'][native].add(b)
        for path in product(*reps):
            w = [U*x+V*y for x, y in path]
            assert all((a-c) % C.period == 0 for a,c in zip(w, centered))
            signed = tuple(wedge(w[1], r)//scale for r in w[2:])
            a, d = path[1]
            assert tuple(wedge(w[1], r) for r in w[2:]) == tuple(
                scale*(a*y-d*x) for x,y in path[2:])
            mismatch += native != tuple(scale*s for s in signed)
            groups['signed'][signed].add(b)
            areas[b].add(signed)
            if b in (16, p-16):
                examples[b] = signed, native, readings
    for b in range(1,p):
        for index in (0, 3):
            assert traces[p-b][index] == tuple(
                None if v is None else (-v)%q for v in traces[b][index])
        for index in (1, 2):
            assert traces[p-b][index] == traces[b][index]
    print('exact opposites among nonzero pairs', sum(
        areas[p-b] == {tuple(-x for x in row) for row in areas[b]}
        for b in range(1, (p+1)//2)))
    print(q,p,'scale',scale,'centered mismatches / paths',mismatch,
          sum(map(len,groups['signed'].values())))
    assert len(groups['outer']) == 1
    for name, entries in groups.items():
        ambiguous = set().union(*(v for v in entries.values() if len(v)>1))
        print(name, p-len(ambiguous), end='  ')
    print()
    assert all(len(v)==1 for v in groups['signed'].values())
    if q == 97:
        assert examples[16][0] == tuple(-s for s in examples[63][0])
        print(examples)


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13, 7), SeededWalk(3).cover):
        for reverse in (False, True):
            experiment(C, reverse)
