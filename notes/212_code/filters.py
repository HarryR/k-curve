"""Run python3 -Werror -m notes.212_code.filters from the repository root."""
from itertools import product
from sympy import Poly, cyclotomic_poly, symbols
from draft import SeededWalk


def read(E, P, sign):
    if P is None:
        return None
    u = pow(P[0], 3, E.p)
    return u if not sign else (u*u+sign*u+1) % E.p


def stats(values):
    # Pairs (current, next) for a finite set closed under doubling.
    edges = set(values)
    return len({a for a, b in edges}), len(edges)


def check():
    cover = SeededWalk(3).cover
    E, F = cover.pair.curve, cover.pair.companion
    A, B = cover.marks
    curves = (E, F)
    marks = (A, B)
    grids = [[K.mul(i, G) for i in range(K.order)] for K, G in zip(curves, marks)]
    assert all(K.p % 9 != 1 for K in curves)
    for K, grid in zip(curves, grids):
        for P in grid[1:]:
            u = read(K, P, 0)
            assert (read(K, P, 1)-read(K, P, -1)) % K.p == 2*u % K.p
            double = u*(u-8*K.b)**3 * pow(64*(u+K.b)**3, -1, K.p) % K.p
            assert double == read(K, K.add(P, P), 0)

    def observations(P, Q, signs):
        return tuple(read(K, R, s) for K, R, s in zip(curves, (P, Q), signs))

    walk = []
    P, Q = A, B
    for _ in range(624):
        walk.append((P, Q))
        P, Q = E.add(P, P), F.add(Q, Q)
    assert (P, Q) == marks and len(set(walk)) == 624
    for signs, total, marked in [
        ((0, 0), 238, 104), ((1, 1), 224, 104), ((1, -1), 208, 96),
        ((-1, 1), 224, 104), ((-1, -1), 208, 96)
    ]:
        pairs = [(observations(P, Q, signs),
                  observations(E.add(P, P), F.add(Q, Q), signs))
                 for P, Q in product(*grids)]
        row = [observations(P, Q, signs) for P, Q in walk]
        assert stats(pairs) == (total, 238)
        assert stats(zip(row, row[1:]+row[:1])) == (marked, 104)
        print(signs, 'cover', total, 'walk', marked)
    for P, expected in [((57, 39), 4), ((70, 71), 27)]:
        assert E.on_curve(P) and read(E, P, 1) == 70
        assert read(E, E.add(P, P), 1) == expected

    # A finite search over cyclotomic indices whose exponents are multiples of 3.
    x = symbols('x')
    for K, grid, sites in zip(curves, grids, (16, 13)):
        for n in range(9, 181, 9):
            f = Poly(cyclotomic_poly(n, x), x)
            assert all(i % 3 == 0 for i, in f.monoms())
            values = [int(f.eval(P[0])) % K.p if P else None for P in grid]
            current, edges = stats((values[i], values[2*i % K.order])
                                   for i in range(1, K.order))
            assert not (1 < current < sites and current == edges), (K.p, n)


if __name__ == '__main__':
    check()
