"""Independent toy census across every b in six sextic classes, including controls."""
from collections import Counter, defaultdict
from itertools import combinations

from draft import Curve
from .affine_locus import collision_pairs, unit_pair_count


def census(p, b):
    E = Curve.j0(p, b)
    models = sorted({b*pow(t, 6, p) % p for t in range(1, p)})
    # Reuse coordinate lifts across the class. This is a reference census only.
    lifts = [E.lift(x) for x in range(p)]
    norms = [z.norm() for z in lifts]
    squares = defaultdict(list)
    for y in range(1, p):
        squares[y*y % p].append(y)
    cubes = [pow(x, 3, p) for x in range(p)]
    counts, examples = Counter(), {}
    for B in models:
        groups = defaultdict(list)
        for x in range(1, p):
            for y in squares[(cubes[x]+B) % p]:
                # Equal Gram matrices iff equal profiles.
                u, v = lifts[x], lifts[y]
                key = (norms[x], norms[y], u.a*v.a-u.b*v.a+u.b*v.b, u.a*v.b-u.b*v.a)
                groups[key].append((x, y))
        assert sum(map(len, groups.values())) == E.order-1
        pairs = sorted(pair for group in groups.values() for pair in combinations(group, 2))
        unit_pairs = sum(pow(X*pow(x, -1, p), 6, p) == 1 for (x, y), (X, Y) in pairs)
        assert unit_pairs == unit_pair_count(p, B)
        counts[len(pairs)] += 1
        if len(pairs) not in examples:
            assert collision_pairs(p, B) == pairs
            examples[len(pairs)] = B
    print(p, E.order, 'unit pairs', unit_pairs, 'histogram', dict(counts),
          'example b per count', examples)


if __name__ == '__main__':
    for fixture in [(349, 2), (349, 18), (1033, 5), (1063, 3),
                    (4111, 12), (4159, 3)]:
        census(*fixture)
