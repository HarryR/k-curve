"""Toy scalar-extension actions on two actual point registers. See note 204."""
from math import lcm
from draft import SeededWalk


def check(E, G):
    r = E.order
    D = 7
    assert pow(D, (r-1)//2, r) == r-1
    points = [E.mul(i, G) for i in range(r)]
    # Known labels are used solely to check the directions of this toy orbit.
    start = (points[1], points[2])
    full, directions, unit, projected = set(), set(), set(), set()
    for a in range(r):
        for b in range(r):
            if not (a or b):
                continue
            X, Y = start
            image = (E.add(E.mul(a, X), E.mul(D*b % r, Y)),
                     E.add(E.mul(b, X), E.mul(a, Y)))
            x, y = (a+2*D*b) % r, (b+2*a) % r
            assert image == (points[x], points[y])
            slope = y*pow(x, -1, r) % r if x else None
            full.add(image)
            directions.add(slope)
            if (a*a-D*b*b) % r == 1:
                unit.add(image)
                projected.add(slope)
    sizes = tuple(map(len, (full, directions, unit, projected)))
    assert sizes == (r*r-1, r+1, r+1, (r+1)//2)
    print(r, sizes)


if __name__ == '__main__':
    C = SeededWalk(3).cover
    for E, G in zip((C.pair.curve, C.pair.companion), C.marks):
        check(E, G)
    for p in (78, 80):
        for q in (96, 98):
            print(p, q, 'size', p*q, 'exponent', lcm(p, q))
