"""Run python3 -Werror -m notes.114_code.normalize [--example]."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from importlib import import_module

import numpy as np

from draft import CarryFrame, CompanionPair, Curve, Eis, PairMotion, TangentWalk
from draft.eisenstein import ONE, UNITS, ZERO

measure = import_module("notes.113_code.measure")
R, S = (50, 5), (1, 43)


def local_rows(f, sums):
    d = sums.diagonal()
    return np.stack((f, f[d], f[d[d]]), axis=1).tolist()


def check_frames(E, R, expected):
    """Compare the local algorithm to the independent row averages of note 113."""
    pts, actions, sums = measure.instance(E, R)
    functions = measure.admissible(E, actions, sums)
    assert len(functions) == expected
    rho = E.annihilator()
    n, p = E.order, E.p
    limbs = np.zeros((p, 2), dtype=np.int64)
    allowed = np.zeros(p, dtype=bool)
    for u in (ZERO, *UNITS):
        allowed[E.ev(u)] = True
        t = rho*u
        limbs[E.ev(u)] = t.a, t.b
    target = measure.reference(E, pts)
    centered = {P: Eis(k) % rho for k, P in enumerate(measure.volume.area.cycle(E, R))}
    counts = Counter()

    # Different tables often contain the same triples. The caches are test-only.
    @lru_cache(None)
    def frame(triple):
        return CarryFrame(E, triple)

    @lru_cache(None)
    def verify(reference, triple):
        chart = frame(reference)
        z = chart.lift(triple)
        return z, z % rho, chart.center(triple)

    @lru_cache(None)
    def marked(factor, P):
        return (factor*centered[P]) % rho

    fixed = 0
    for f in functions:
        defects = measure.defects(f, sums, p)
        assert allowed[defects].all()
        totals = limbs[defects].sum(axis=1)
        assert not (totals % n).any()
        actual = totals // n
        triples = local_rows(f, sums)
        reference = tuple(triples[1])
        chart = frame(reference)
        counts[chart.factor] += 1
        unchanged = True
        for P, triple, (a, b), label in zip(pts, triples, actual, target):
            z, reduced, adjusted = verify(reference, tuple(triple))
            assert (z.a, z.b) == (a, b)
            assert reduced == marked(chart.factor, P)
            assert adjusted == centered[P] and E.ev(adjusted) == label
            unchanged &= z == adjusted
        assert unchanged == np.array_equal(f, target)
        fixed += unchanged
    assert fixed == 1
    if n == 97:
        assert counts == {ONE: 174, Eis(2): 3, Eis(2, 1): 1}
    if n == 103:
        # Both measured fits from note 113 pass the seven-value test.
        _, raw = measure.candidates(E, pts, sums)
        X = measure.project(E, actions, raw)
        _, hits = measure.in_span(X, functions, p)
        i = pts.index((2, 42))
        examples = set()
        for f in functions[hits]:
            rows = local_rows(f, sums)
            triple = tuple(rows[i])
            chart = frame(tuple(rows[1]))
            assert chart.lift(triple) == Eis(-6, -1)
            assert chart.center(triple) == Eis(3, -3)
            assert chart.label(triple) == 92
            examples.add((tuple(rows[1]), triple))
        assert examples == {((1, 2, 65), (56, 51, 40)), ((1, 2, 4), (56, 51, 4))}
    print(f"order {n}: verified {n*len(functions):,} addresses, factors {dict(counts)}")


def example():
    E, F = Curve.toy(79, 3), Curve.toy(97, 5)
    pair = CompanionPair(E, F, S)
    pts, actions, sums = measure.instance(E, R)
    functions = measure.admissible(E, actions, sums)
    costs = measure.crossing_counts(E, functions, sums)
    best, second = functions[costs.argsort()[:2]]
    assert tuple(sorted(costs)[:2]) == (3924, 3960)
    walk = TangentWalk(E, R)
    P = walk.at(1).point
    i = pts.index(P)
    assert set(np.flatnonzero(best != second)) == set(actions[:, i])
    rows = local_rows(second, sums)
    frame = CarryFrame(E, tuple(rows[1]))
    readings = tuple(rows[i])
    assert readings == (13, 49, 19)
    assert frame.lift(readings) == Eis(6, 3)
    assert frame.center(readings) == Eis(-5, -5)
    assert frame.label(readings) == best[i] == 36
    print("R, 2R, 4R", rows[1])
    j = i
    for value in readings:
        print(pts[j], "reading", value, "centered", best[j])
        j = sums[j, j]
    print("address", frame.lift(readings), "->", frame.center(readings))
    print("cost change", int(costs.min())-3960)

    # A different admissible frame with the same initial field value.
    j = pts.index((1, 2))
    rows = next(row for row in (local_rows(f, sums) for f in functions)
                if row[1] == [1, 3, 7] and row[j] == [5, 11, 45])
    frame2 = CarryFrame(E, tuple(rows[1]))
    readings2 = tuple(rows[j])
    assert frame2.factor == Eis(2)
    assert frame2.lift(readings2) % E.annihilator() == Eis(-2, 3)
    assert frame2.center(readings2) == Eis(3)
    print("second anchor", frame2.anchor, "factor", frame2.factor,
          "at", pts[j], frame2.lift(readings2), "->", frame2.center(readings2))

    start = pair.encode(R, 1)
    H = PairMotion(pair, Eis(6, 3))
    T, D = PairMotion(pair, offset=start), PairMotion(pair, Eis(2))
    B = H.power(98)
    loop = (T*B).power(3)*(T*D).power(-3)
    destination = pair.encode(P, 36)
    assert loop.power(11)(H(start)) == H.power(193)(start) == destination
    assert walk.at(193).slot == 12
    assert walk.at(3).point == E.add(P, P) and walk.at(3).coefficient == 64
    print("same destination after two point returns or eleven loops:", destination)

    # Test the actual marked orbit against all centered partners.
    hits = Counter()
    for step in range(walk.period):
        v = walk.at(step)
        if v.coefficient == best[pts.index(v.point)]:
            hits[v.point] += 1
    assert len(hits) == 18 and set(hits.values()) == {1}
    assert E.add(R, R) not in hits
    print("centered partners reachable within this H orbit:", len(hits), "of 96")


def check_invalid():
    E = Curve.toy(79, 3)
    chart = CarryFrame(E, (1, 2, 4))
    assert chart.center((0, 0, 0)) == ZERO
    for invalid in (lambda: CarryFrame(E, (0, 0, 0)),
                    lambda: chart.lift((1, 76, 0)),
                    lambda: chart.lift((1, 1, 1))):
        try:
            invalid()
        except ValueError:
            continue
        raise AssertionError("invalid readings accepted")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    example()
    if not args.example:
        check_invalid()
        for p, b, mark, size in [(79, 3, R, 178), (97, 5, S, 78), (67, 2, (2, 12), 53),
                                 (31, 3, (1, 2), 15), (97, 10, (1, 37), 234),
                                 (109, 11, (1, 11), 658), (139, 2, (3, 53), 3273)]:
            check_frames(Curve.toy(p, b), mark, size)
