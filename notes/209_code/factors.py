"""Run python3 -Werror -m notes.209_code.factors. Both toy scalar fields."""
from math import gcd
from sympy import divisors

from draft import SeededWalk

D = 7


def check(E, G):
    r = E.order
    assert pow(D, (r-1)//2, r) == r-1
    points = [E.mul(k, G) for k in range(r)]
    assert len(set(points)) == r
    sums = [[E.add(X, Y) for Y in points] for X in points]

    def mul(z, w):
        x, y = z
        a, b = w
        return (x*a+D*y*b) % r, (x*b+y*a) % r

    def orbit(g):
        row = [(1, 0)]
        while (next_value := mul(row[-1], g)) != (1, 0):
            row.append(next_value)
        return row

    def reflect(z):
        x, y = z
        a = pow(D-1, -1, r)
        return ((D+1)*x+2*D*y)*a % r, (-2*x-(D+1)*y)*a % r

    rotations = [(a, b) for a in range(r) for b in range(r)
                 if (a*a-D*b*b) % r == 1]
    powers = next(row for g in rotations if len(row := orbit(g)) == r+1)
    assert set(powers) == set(rotations)
    log = {g: i for i, g in enumerate(powers)}
    groups = {m: powers[::(r+1)//m] for m in divisors(r+1)}
    best = 0
    for x in range(r):
        for y in range(r):
            if not (x or y):
                continue
            z = (x, y)
            inv = pow(x*x-D*y*y, -1, r)
            h = mul(reflect(z), (x*inv, -y*inv))
            order = (r+1)//gcd(r+1, log[h])
            for m, group in groups.items():
                row = [mul(z, u) for u in group]
                images = {sums[a][b] for a, b in row}
                assert sum(a for a, b in row) % r == (x if m == 1 else 0)
                assert sum(b for a, b in row) % r == (y if m == 1 else 0)
                assert any((x*b-y*a) % r for a, b in row) == (m > 2)
                if m % order:
                    expected = m
                else:
                    g = gcd(2, m)
                    fixed = g if (m//g) % order == 0 else 0
                    expected = (m+fixed)//2
                assert len(images) == expected
                if z == (14, 15):
                    print(r, 'reflection', h, 'order', order, 'subgroup', m, 'sums', expected)
                    if expected == m:
                        best = max(best, m)
    return best


if __name__ == '__main__':
    cover = SeededWalk(3).cover
    A, B = cover.marks
    assert check(cover.pair.curve, A) == 14
    assert check(cover.pair.companion, B) == 40
