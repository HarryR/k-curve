"""Compare recovered translations with complete fibers. Run python3 -m notes.90_code.relative."""
from collections import Counter, defaultdict
from itertools import product

from draft import ChordChart, ChordFrame, ChordMotion, Curve, Motion, W
from draft.point_relations import neg


def check_slopes(E, Q):
    chart = ChordChart.at(E, Q)
    fibers = defaultdict(set)
    for P in [None, *E.all_points()]:
        fibers[ChordFrame(E, P, Q).state().slope].add(P)
    counts = Counter()
    for m, n in product([None, *range(E.p)], repeat=2):
        expected = {E.add(R, neg(E, P)) for P in fibers[m] for R in fibers[n]}
        actual = ChordMotion.translations(chart, m, n)
        assert len(actual) == len(expected) and {g.offset for g in actual} == expected
        counts[len(actual)] += 1
    print(f"p={E.p}, Q={Q}, number of translations -> slope pairs:", dict(sorted(counts.items())))


def check_large():
    E = Curve.named("secp256k1")
    Q = E.generator()
    P = Q.glv()
    C = ChordChart.at(E, Q.xy())
    for unit in (W, -W, 1):
        g = Motion(E, unit, E.mul(17, Q.xy()))
        recovered = Motion.from_correspondences((P, g(P)), (Q, g(Q)))
        assert recovered == g
        for point in (P.xy(), Q.xy(), None):
            before = ChordFrame(E, point, C.Q).state()
            after = ChordFrame(E, g(point), C.Q).state()
            assert g.in_chart(C).on_state(before) == after
            assert ChordMotion.between(C, before, after).offset == g.displacement(point)
    print("secp256k1 mixed motions passed")


if __name__ == "__main__":
    check_slopes(Curve.toy(79, 3), (25, 67))
    check_slopes(Curve.toy(7, 1), (0, 1))
    check_large()
