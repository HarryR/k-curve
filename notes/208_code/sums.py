"""Run python3 -Werror -m notes.208_code.sums."""
from collections import Counter, defaultdict
from itertools import product

from draft import SeededWalk


def local(E, G):
    r = E.order
    D = 7
    assert pow(D, (r-1)//2, r) == r-1
    inv = pow(D-1, -1, r)
    points = [E.mul(i, G) for i in range(r)]
    assert len(set(points)) == r
    # Cached point operations make the exhaustive toy check small.
    times_D = {X: E.mul(D, X) for X in points}
    times_inv = {X: E.mul(inv, X) for X in points}
    neg = {X: E.mul(-1, X) for X in points}

    def recover(S, T):
        Y = times_inv[E.add(T, neg[S])]
        return E.add(S, neg[Y]), Y

    def split(X, Y):
        return E.add(X, Y), E.add(X, times_D[Y])

    norm = (14**2-D*15**2) % r
    minus, plus = defaultdict(list), defaultdict(list)
    for x, y in product(range(r), repeat=2):
        X, Y = points[x], points[y]
        S, T = split(X, Y)
        assert S == points[(x+y) % r] and T == points[(x+D*y) % r]
        assert recover(S, T) == (X, Y)
        assert ((x+D*y)**2-D*(x+y)**2-(1-D)*(x*x-D*y*y)) % r == 0
        if (x or y) and (15*x-14*y) % r == 0:
            minus[S].append((X, Y))
        if (x*x-D*y*y) % r == norm:
            plus[S].append((X, Y))
    assert len(minus) == r-1 and all(len(row) == 1 for row in minus.values())
    assert sum(map(len, plus.values())) == r+1
    for S, row in plus.items():
        X, Y = row[0]
        _, T = split(X, Y)
        assert set(row) == {(X, Y), recover(S, neg[T])}
    print(r, 'sum and weighted sum', split(points[14], points[15]))
    return {'-': minus, '+': plus}


if __name__ == '__main__':
    C = SeededWalk(3).cover
    left = local(C.pair.curve, C.marks[0])
    right = local(C.pair.companion, C.marks[1])
    expected = {'--': {1: 7488}, '-+': {2: 3840},
                '+-': {1: 156, 2: 3744}, '++': {2: 80, 4: 1920}}
    for signs, counts in expected.items():
        hist = Counter(len(a)*len(b) for a, b in product(
            left[signs[0]].values(), right[signs[1]].values()))
        assert dict(hist) == counts
        print(signs, dict(hist))
