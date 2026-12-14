"""Mixed actions on the toy point rectangle. Run python3 -m notes.207_code.rectangle."""
from itertools import product
from math import lcm

from draft import SeededWalk

D = 7


def apply(E, coeff, column):
    a, b = coeff
    X, Y = column
    return (E.add(E.mul(a, X), E.mul(D*b % E.order, Y)),
            E.add(E.mul(b, X), E.mul(a, Y)))


def local(E, G, c, d):
    r = E.order
    assert pow(D, (r-1)//2, r) == r-1
    points = [E.mul(i, G) for i in range(r)]
    column = (points[c], points[d])
    minus = [(u, 0) for u in range(1, r)]
    plus = [(a, b) for a, b in product(range(r), repeat=2)
            if (a*a-D*b*b) % r == 1]
    assert len(plus) == r+1 and set(minus) & set(plus) == {(1, 0), (r-1, 0)}
    images = {}
    for sign, group in (('-', minus), ('+', plus)):
        images[sign] = {}
        for a, b in group:
            X, Y = apply(E, (a, b), column)
            x, y = (a*c+D*b*d) % r, (b*c+a*d) % r
            assert (X, Y) == (points[x], points[y])
            if sign == '-':
                assert (c*y-d*x) % r == 0
            else:
                assert (x*x-D*y*y) % r == (c*c-D*d*d) % r
            images[sign][a, b] = (X, Y)
        assert len(set(images[sign].values())) == len(group)
    return images


def scale_direction(r):
    # Verify both charts of the set bijection for all nonzero scalar pairs.
    seen = set()
    for c, d in product(range(r), repeat=2):
        if not (c or d):
            continue
        inv = pow(c*c-D*d*d, -1, r)
        x, y = (c*c+D*d*d)*inv % r, 2*c*d*inv % r
        assert (x*x-D*y*y) % r == 1
        scale = c or d
        recovered = ((0, scale) if x == r-1 else
                     (scale, scale*y*pow(1+x, -1, r) % r))
        assert recovered == (c, d)
        seen.add((scale, x, y))
    assert len(seen) == (r-1)*(r+1)


def check():
    cover = SeededWalk(3).cover
    E, F = cover.pair.curve, cover.pair.companion
    A, B = cover.marks
    scale_direction(E.order)
    scale_direction(F.order)
    c, d = 14, 15
    left, right = local(E, A, c, d), local(F, B, c, d)
    orbits = {}
    for s, t in product('-+', repeat=2):
        orbit = set(product(left[s].values(), right[t].values()))
        m, n = len(left[s]), len(right[t])
        assert len(orbit) == m*n
        orbits[s, t] = orbit
        print('q'+s, 'p'+t, 'orbit', m*n, 'exponent', lcm(m, n))
    assert len(orbits['-', '+'] & orbits['+', '-']) == 4

    # Check the column permutation through the two common addresses.
    swapped = cover.swapped()
    X = left['-'][2, 0]
    Y = right['+'][18, 1]
    for P, Q, tick in zip(X, Y, (4781, 5656)):
        z = cover.join(tick, tick)
        assert cover.points(z) == (P, Q)
        assert swapped.points(z.conj()) == (Q, P)
        print(tick, P, Q)


if __name__ == '__main__':
    check()
