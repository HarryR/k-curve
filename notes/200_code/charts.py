"""Three laws on projective directions. Run python3 -m notes.200_code.charts."""
from itertools import product
from math import prod

from draft.extension import Fq
from draft.norm_one import Rotation


def direction(a, b, r):
    if a % r:
        return b * pow(a, -1, r) % r
    if not b % r:
        raise ValueError("zero has no projective direction")
    return None  # infinity


def pair(t):
    return (0, 1) if t is None else (1, t)


def compose(t, u, D, r):
    a, b = pair(t)
    c, d = pair(u)
    return direction(a*c + D*b*d, a*d + b*c, r)


def cayley(t, D, r):
    a, b = pair(t)
    inv = pow(a*a - D*b*b, -1, r)
    return (a*a + D*b*b)*inv % r, 2*a*b*inv % r


def check(r, root):
    assert (root*root + root + 1) % r == 0
    assert pow(7, (r-1)//2, r) == r-1
    field = Fq(r, 2, [(-7) % r, 0])
    sizes = []
    for D, size in ((0, r), (-3, r-1), (7, r+1)):
        chart = {}
        for t in [*range(r), None]:
            a, b = pair(t)
            if (a*a - D*b*b) % r == 0:
                continue
            x, y = cayley(t, D, r)
            assert (x*x - D*y*y) % r == 1
            assert (None if x == r-1 else direction(1+x, y, r)) == t
            if D == 0:
                assert (x, y) == (1, 2*t % r)
                chart[t] = t
            elif D == -3:
                chart[t] = Rotation(a+b, 2*b).reduce(r, root)
                assert chart[t] == (x + (1+2*root)*y) % r
            else:
                chart[t] = field([x, y])
                assert chart[t]**(r+1) == field.one()
        assert len(chart) == size
        sizes.append(size)
        for t, u in product(chart, repeat=2):
            expected = ((t+u) % r if D == 0 else
                        chart[t]*chart[u] % r if D == -3 else chart[t]*chart[u])
            assert chart[compose(t, u, D, r)] == expected
    # Every nonzero extension element has a direction and a scale.
    for a, b in product(range(r), repeat=2):
        if a == b == 0:
            continue
        t = direction(a, b, r)
        scale = a or b
        z = field([a, b])
        assert z == field.embed(scale)*field(pair(t))
        assert z == chart[t]*z**r
    return sizes


if __name__ == "__main__":
    counts = [prod(column) for column in zip(check(79, 55), check(97, 35))]
    assert counts == [7663, 7488, 7840]
    print("additive, split, nonsplit", counts)
