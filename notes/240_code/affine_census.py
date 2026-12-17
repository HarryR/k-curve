"""Opt-in enumeration for note 240 profile counts, outside routine verification."""
from collections import Counter, defaultdict
from collections.abc import Iterator
from itertools import product
from math import isqrt
from typing import TypeAlias
from unittest import TestCase, main

if __package__:
    from .affine_phase import Point, Profile, recover
else:
    if __name__ == "__main__":
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from affine_phase import Point, Profile, recover

Lift: TypeAlias = tuple[int, int]


def norm(z: Lift) -> int:
    a, c = z
    return a*a - a*c + c*c


def side(p: int, point: Point) -> bool:
    """One bit distinguishing opposite nonzero cubes on the unit locus."""
    return pow(point[0], 3, p) > p//2


# Everything below generates observations or checks them against toy ground truth.
def lifts(p: int, beta: int) -> dict[int, Lift]:
    radius = isqrt(2*p)
    table: dict[int, Lift] = {}
    for z in product(range(-radius, radius+1), repeat=2):
        residue = (z[0] + beta*z[1]) % p
        if residue not in table or norm(z) < norm(table[residue]):
            table[residue] = z
    if len(table) != p or 3*max(map(norm, table.values())) > p:
        raise AssertionError("missing nearest lift")
    return table


def profile(table: dict[int, Lift], point: Point) -> Profile:
    u, v = (table[a] for a in point)
    area = u[0]*v[1]-u[1]*v[0]
    a, b = norm(u), norm(v)
    c = norm((u[0]-v[0], u[1]-v[1]))
    return Profile(a+b-area, a+b+area, b+c-area, c+a-area)


def add(p: int, left: Point, right: Point) -> Point | None:
    x, y = left
    u, v = right
    if x == u and (y+v) % p == 0:
        return None
    slope = (3*x*x*pow(2*y, -1, p) if left == right
             else (v-y)*pow(u-x, -1, p)) % p
    X = (slope*slope-x-u) % p
    return X, (slope*(x-X)-y) % p


def observe(p: int, beta: int, table: dict[int, Lift], point: Point) -> tuple[Profile, int]:
    twice = add(p, point, point)
    if twice is None:
        raise ValueError("doubling returned infinity")
    return profile(table, point), profile(table, twice).slope(p, beta)


def models(p: int) -> dict[int, list[Point]]:
    groups: dict[int, list[Point]] = defaultdict(list)
    for x, y in product(range(p), repeat=2):
        groups[(y*y-x**3) % p].append((x, y))
    return groups


def prime(n: int) -> bool:
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def roots(p: int) -> Iterator[int]:
    return (a for a in range(2, p) if (a*a+a+1) % p == 0)


def sweep(bits: int) -> Counter[str]:
    stats: Counter[str] = Counter()
    for p in range(1 << (bits-1), 1 << bits):
        if p % 3 != 1 or not prime(p):
            continue
        beta = next(roots(p))
        table = lifts(p, beta)
        for b, points in models(p).items():
            if not b or len(points) <= 2 or not prime(len(points)+1):
                continue
            stats["models"] += 1
            stats["points"] += len(points)
            fibres: dict[Profile, list[Point]] = defaultdict(list)
            for point in points:
                h, t2 = observe(p, beta, table, point)
                t = h.slope(p, beta)
                if recover(p, b, t, t2) != point:
                    raise AssertionError((p, b, point))
                fibres[h].append(point)
            for group in fibres.values():
                if len(group) > 1:
                    stats["shared_profiles"] += 1
                    stats["shared_points"] += len(group)
                    if any((x**6+3*b*b) % p for x, _ in group):
                        stats["off_unit_locus"] += 1
                        if len(set(side(p, pt) for pt in group)) < len(group):
                            stats["bit_fails"] += 1
                    elif len(set(side(p, pt) for pt in group)) != len(group):
                        raise AssertionError(("unit locus", p, b, group))
    return stats


class PhaseTests(TestCase):
    def test_generated_curves(self) -> None:
        stats = sweep(8)
        self.assertEqual(stats["shared_profiles"], 666)
        self.assertEqual(stats["off_unit_locus"], 60)
        self.assertEqual(stats["bit_fails"], 30)
        print("Eight-bit exhaustive sweep", dict(stats))

    def test_note_229(self) -> None:
        # Regression data from the published profile collision.
        p, b = 79, 3
        beta = max(roots(p))
        table = lifts(p, beta)
        for point, expected in [((25, 67), 48), ((57, 39), 13)]:
            h, t2 = observe(p, beta, table, point)
            self.assertEqual(h, (30, 14, 55, 39))
            self.assertEqual(t2, expected)
            self.assertEqual(recover(p, b, h.slope(p, beta), t2), point)

    def test_aligned_chords(self) -> None:
        # Published F_79 example from notes 83 and 229. Both root choices
        # must give the same slopes, even though the profiles are oriented.
        p, b = 79, 3
        points = models(p)[b]
        for beta in roots(p):
            table = lifts(p, beta)
            readings = {P: observe(p, beta, table, P) for P in points}
            before: dict[tuple[Profile, Profile, int], set[Point | None]] = defaultdict(set)
            for P, Q in product(points, repeat=2):
                hp, t2 = readings[P]
                hq, _ = readings[Q]
                ratio = Q[0]*pow(P[0], -1, p) % p
                before[hp, hq, ratio].add(add(p, P, Q))
                first = recover(p, b, hp.slope(p, beta), t2)
                xq = first[0]*ratio % p
                second = xq, hq.slope(p, beta)*xq % p
                self.assertEqual((first, second), (P, Q))
                self.assertEqual(add(p, first, second), add(p, P, Q))
            self.assertEqual(Counter(map(len, before.values())), {1: 9150, 2: 30})
            self.assertEqual(len(set(readings.values())), len(points))

    def test_even_order_exception(self) -> None:
        # Generate an actual failure of two slopes outside the theorem.
        for p in range(128, 256):
            if not prime(p) or p % 3 != 1:
                continue
            b = 8
            hits: list[Point] = []
            for x, y in models(p)[b]:
                if not x or (y-3*x) % p:
                    continue
                twice = add(p, (x, y), (x, y))
                if twice and twice[0] and (twice[1]-2*twice[0]) % p == 0:
                    hits.append((x, y))
            if len(hits) > 1:
                with self.assertRaises(ValueError):
                    recover(p, b, 3, 2)
                print("Even-order slope collision", p, b, hits)
                return
        self.fail("expected a two-slope collision")


if __name__ == "__main__":
    main()
