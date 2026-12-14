"""Toy clock geometry only. Run python3 -Werror -m notes.193_code.hulls."""
from collections import defaultdict
from itertools import product
from math import isqrt

from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

from draft import EisensteinCover, PhaseLine, SeededWalk


def norm(a, b):
    return a*a - a*b + b*b


def periods(q, p):
    # Integer embedding with squared length twice the Eisenstein norm.
    basis = Matrix([[q, 0, -q], [0, -p, p]])
    skew = Matrix([[13, 8], [8, 5]]) * basis
    reduced, change = DomainMatrix.from_Matrix(skew).to_dense().lll_transform()
    R, U = reduced.to_Matrix(), change.to_Matrix()
    assert abs(U.det()) == 1 and U * skew == R
    assert abs(R[:, :2].det()) == q*p
    return [int(row.dot(row))//2 for row in (R.row(0), R.row(1))]


def area2(points):
    """Twice the convex hull area in clock tick coordinates."""
    def cross(a, b, c):
        return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

    def chain(seq):
        out = []
        for point in seq:
            while len(out) >= 2 and cross(out[-2], out[-1], point) <= 0:
                out.pop()
            out.append(point)
        return out[:-1]

    ordered = sorted(set(points))
    hull = chain(ordered) + chain(reversed(ordered))
    return abs(sum(cross((0, 0), a, b) for a, b in zip(hull, hull[1:]+hull[:1])))


def nearest(a, b, q, p):
    # 4N >= 3a² and 4N >= 3b². Search every possible minimizer.
    bound = isqrt(4*norm(a, b)//3)
    xs = range(-bound+(a+bound)%q, bound+1, q)
    ys = range(-bound+(b+bound)%p, bound+1, p)
    scores = [(norm(x, y), x, y) for x in xs for y in ys]
    best = min(scores)[0]
    return [(x, y) for n, x, y in scores if n == best]


def experiment(L):
    q, p = L.q, L.p
    print('orders', q, p, 'LLL norms', periods(q, p))
    ticks = range(1, p*q, q)
    steps = [2**i for i in range(12)]
    paths = {t: [(s*t % q, s*t % p) for s in steps] for t in ticks}
    assert len({tuple(x for x, y in path) for path in paths.values()}) == 1
    assert all(L.coordinates(*L.tick(s*t))[1] == 0 for t in ticks for s in steps)
    # A cut changes representatives, keeping the original coordinate origin.
    def cut(path, c):
        return [(x, (y-c)%p+c) for x, y in path]

    areas = [area2(cut(paths[1][:8], c)) for c in range(p)]
    print('tick 1 raw double area range', min(areas), max(areas),
          'distinct', len(set(areas)))
    # Compare a naive length with the true distance from the fixed origin.
    winners = set()
    for c in range(p):
        scores = {t: norm(*cut(paths[t], c)[0]) for t in ticks}
        best = min(scores.values())
        winners.update(t for t in ticks if scores[t] == best)
    distances = {t: norm(*nearest(1, t%p, q, p)[0]) for t in ticks}
    print('raw winners', len(winners), 'intrinsic minimizers',
          [t for t in ticks if distances[t] == min(distances.values())])

    def displacements(path):
        x0, y0 = path[0]
        return [nearest(x-x0, y-y0, q, p) for x, y in path]

    lifted = {t: displacements(path) for t, path in paths.items()}
    assert all(displacements(cut(paths[1], c)) == lifted[1] for c in range(p))
    assert all(displacements([((t+i)%q, (t+i)%p) for i in range(12)]) ==
               displacements([(i%q, i%p) for i in range(12)]) for t in ticks)
    ties = sum(any(len(v)>1 for v in path) for path in lifted.values())
    print('paths with ambiguous nearest displacements', ties)
    # A visit is unique only if no tie choice can mimic a different visit.
    for n in (3, 5, 8, 12):
        histories = defaultdict(set)
        oriented = defaultdict(set)
        for t, path in lifted.items():
            for choice in product(*path[:n]):
                signature = tuple(area2(choice[:k]) for k in range(3, n+1))
                histories[signature].add(t)
                a, b = choice[1]
                oriented[tuple(a*y-b*x for x,y in choice[2:])].add(t)
        unsigned = defaultdict(set)
        for signature, visits in oriented.items():
            unsigned[tuple(map(abs, signature))].update(visits)

        def unique(groups):
            return p - len(set().union(*(v for v in groups.values() if len(v)>1)))

        print(n, 'samples, paired area histories', len(histories),
              'unique visits', unique(histories),
              'largest class', max(map(len, histories.values())),
              'unsigned unique', unique(unsigned), 'signed unique', unique(oriented))
        if n == 8:
            print('tick 1 shares with', sorted(set().union(
                *(v for v in histories.values() if 1 in v)) - {1}))


if __name__ == '__main__':
    assert area2([(0, 0), (0, 2), (3, 0), (1, 1)]) == 6
    for cover in (EisensteinCover.from_primes(13, 7), SeededWalk(3).cover):
        E = cover.pair.curve
        experiment(PhaseLine(E.order, E.p))
        experiment(PhaseLine(E.p, E.order))
