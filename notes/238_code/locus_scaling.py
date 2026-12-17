"""Scale checks for the curve-only method, with a separate finite-point oracle."""
from collections import defaultdict
from itertools import combinations

from draft import Curve, StarProfile
from .affine_locus import collision_pairs, phase_and_slope_sets


def reference(E):
    squares = defaultdict(list)
    for y in range(E.p):
        squares[y*y % E.p].append(y)
    profiles = defaultdict(list)
    for x in range(E.p):
        for y in squares[(x**3+E.b) % E.p]:
            profiles[StarProfile.point(E, (x, y))].append((x, y))
    assert sum(map(len, profiles.values())) == E.order-1
    return sorted(pair for group in profiles.values() for pair in combinations(group, 2))


if __name__ == '__main__':
    print('p b q ratios slopes cubic_bound pairs')
    # Each equation satisfies the order-six collision test from note 230.
    for p, b in [(349, 18), (1063, 3), (4159, 3), (16447, 3),
                 (65557, 5), (262261, 2)]:
        E = Curve.j0(p, b)
        ratios, slopes = phase_and_slope_sets(E)
        pairs = collision_pairs(p, b)
        assert len(pairs) >= 6
        assert pairs == reference(E)
        print(p, b, E.order, len(ratios), len(slopes), len(ratios)+len(slopes),
              len(pairs))
