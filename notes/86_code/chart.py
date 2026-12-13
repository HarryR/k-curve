"""Exhaustive toy checks for the centered chord chart. Run python3 -m notes.86_code.chart."""
from collections import defaultdict

from draft import ChordChart, ChordFrame, Curve, Hurwitz
from draft.cell import SIGMA, TAU
from draft.chord_frame import ADVANCE
from draft.point_relations import neg


def check_point(chart, P):
    E, Q, H = chart.curve, chart.Q, chart.H
    frame = ChordFrame(E, P, Q)
    state = frame.state()
    U = E.add(P, H)
    assert chart.centered(state) == U and chart.state(U) == state
    assert chart.centered(frame.apply(SIGMA*TAU).state()) == neg(E, U)
    node = chart.topograph(state.slope)
    if U is None:
        assert node is None
    else:
        assert node.to_point(U[1]).xy() == U
    previous = ChordFrame(E, E.add(P, neg(E, Q)), Q).state().slope
    following = frame.apply(ADVANCE).state()
    assert chart.next_slope(previous, state.slope) == following.slope
    assert chart.next_slope(following.slope, state.slope) == previous
    assert chart.centered(following) == E.add(U, Q)
    if Q[1]:
        assert chart.from_slopes(previous, state.slope) == U
        assert chart.from_slopes(following.slope, state.slope) == neg(E, U)


def check_curve(E):
    points = [None, *E.all_points()]
    halves = defaultdict(list)
    for H in points:
        halves[E.add(H, H)].append(H)
    count = missing = 0
    for Q in points[1:]:
        if not halves[Q]:
            try:
                ChordChart.at(E, Q)
            except ValueError as e:
                assert "no rational half" in str(e)
                missing += 1
                continue
            raise AssertionError("accepted a nondivisible anchor")
        assert ChordChart.at(E, Q).H == min(halves[Q])
        for H in halves[Q]:
            chart = ChordChart(E, Q, H)
            lift = chart.lattice_action()
            possible = E.p % 4 == 3 or pow(2*H[1], (E.p-1)//2, E.p) == 1
            assert (lift is not None) == possible
            for x in [None, *range(E.p)]:
                assert chart.to_x(chart.to_slope(x)) == x
                assert chart.to_slope(chart.to_x(x)) == x
                if lift is not None:
                    pair = (1, 0) if x is None else (x, 1)
                    q = Hurwitz.from_eis_coords(*map(E.lift, pair))
                    u, v = map(E.ev, lift(q).eis_coords())
                    assert u or v
                    assert (u*pow(v, -1, E.p) % E.p if v else None) == chart.to_slope(x)
            for P in points:
                check_point(chart, P)
                count += 1
    print(f"p={E.p}, B={E.b}: {count} oriented cases, {missing} anchors without a half")


if __name__ == "__main__":
    for p, B in [(7, 1), (7, 3), (13, 7), (19, 1), (31, 1), (79, 3)]:
        check_curve(Curve.toy(p, B))
    E = Curve.toy(97, 3)
    assert ChordChart(E, (0, 87), (0, 10)).lattice_action() is None
    E = Curve.named("secp256k1")
    Q = E.generator().xy()
    chart = ChordChart.at(E, Q)
    for P in (None, Q, neg(E, Q), chart.H, neg(E, chart.H), E.mul(123, Q)):
        check_point(chart, P)
    print("secp256k1: six marked points passed")
