"""Reproduce Note 87. Run python3 -m notes.87_code.folds from the project root."""
from collections import Counter
from itertools import permutations, product

from draft import ChordChart, ChordFrame, Curve, Eis, Frame, Hurwitz, Move
from draft.cell import SIGMA, TAU
from draft.eisenstein import ONE, ZERO


def reflect(f):
    """Predict the canonical frame of (u,-v) without rerunning lattice descent."""
    w = [-a for a in f.word]
    scale = f.delta * f.s
    if len(w) > 1 and w[1].norm() == 4:
        r = Eis(2) / f.word[1]
        w[0] -= r
        w[1] = -w[1]
        if len(w) > 2:
            w[2] -= r
        scale = -scale
    return Frame(f.curve, w, scale)


def check_reflection(f):
    g = reflect(f)
    assert g == f.negate() and reflect(g) == f
    a, b, c, d = f.fold()
    assert a*d-b*c == f.delta == g.delta
    assert g.vector == (f.vector[0], -f.vector[1])
    q = Hurwitz.from_eis_coords(*f.vector)
    assert q.metrics()[::-1] == Hurwitz.from_eis_coords(*g.vector).metrics()
    return len(f.word) > 1 and f.word[1].norm() == 4


def column(E, x):
    return Frame.from_vector(None, ONE, ZERO) if x is None else Frame.from_vector(None, E.lift(x), ONE)


def compare_chart(chart):
    E = chart.curve
    action = chart.lattice_action()
    if action is None:
        return
    M = action.as_move()
    stats = Counter()
    for X in [None, *range(E.p)]:
        src = column(E, X)
        dst = action.frame(src)
        canonical = column(E, chart.to_slope(X))
        A, B, C = [Move.from_matrix(f.fold_matrix()) for f in (src, dst, canonical)]
        # B is the fold after exact transport. C is the fold after field reduction.
        exact = B.inverse()*M*A
        reduced = C.inverse()*M*A
        assert exact.c == ZERO and exact.a*src.s == dst.s
        assert E.ev(reduced.c) == 0 and E.ev(reduced.a) != 0
        assert (dst.word == canonical.word) == (reduced.c == ZERO)
        assert action.navigator(src.navigator()).node() == dst
        stats['columns'] += 1
        stats['same word'] += int(dst.word == canonical.word)
        stats['same parity'] += int(dst.delta == canonical.delta)
    print('chart', E.p, chart.Q, dict(stats))


def walk():
    E, Q = Curve.toy(79, 3), (25, 67)
    chart = ChordChart.at(E, Q)
    compare_chart(chart)
    orbit = list(ChordFrame(E, (22, 12), Q).walk(96))
    frames = []
    ties = 0
    shells = []
    for i, f in enumerate(orbit):
        state = f.state()
        U = chart.centered(state)
        opposite = f.apply(SIGMA*TAU)
        assert opposite == orbit[(24-i) % 97]
        assert chart.topograph(state.slope) == chart.topograph(opposite.state().slope)
        if U is None:
            frames.append(None)
            shells.append(None)
            continue
        frame = Frame.from_xy(E, U)
        ties += check_reflection(frame)
        assert reflect(frame) == Frame.from_xy(E, chart.centered(opposite.state()))
        frames.append(frame)
        shells.append(Hurwitz.from_eis_coords(*frame.vector).metrics())

    def edge(i, j):
        u, v = frames[i].vector
        x, y = frames[j].vector
        return u*y-v*x

    stats = Counter()
    for label, pairs in [('walk', ((i, (i+1)%97) for i in range(97))),
                         ('all', permutations(range(97), 2))]:
        for i, j in pairs:
            f, g = frames[i], frames[j]
            if f is None or g is None:
                continue
            stats[label, 'pairs'] += 1
            stats[label, 'first digit'] += int(f.word[:1] == g.word[:1])
            stats[label, 'fold det'] += int(f.delta == g.delta)
            stats[label, 'scale norm'] += int(f.s.norm() == g.s.norm())
            stats[label, 'same ideals'] += int((f.s % g.s) == ZERO and (g.s % f.s) == ZERO)
            stats[label, 'same h-'] += int(shells[i].minus == shells[j].minus)
            if label == 'walk':
                r, s = (24-j)%97, (24-i)%97
                assert edge(i,j) == edge(r,s)
                assert f.move_to(g).det() == f.delta*g.delta
    print('centered ties', ties, 'of', len(frames)-1)
    for label in ('walk', 'all'):
        print(label, {k:v for (name,k),v in stats.items() if name == label})
    separated = Counter()
    for i, f in enumerate(orbit):
        if f.state().slope is None or f.state().branch or f.P == f.third:
            continue
        j = (24-i) % 97
        separated['pairs'] += 1
        separated['word'] += int(frames[i].word != frames[j].word)
        separated['scale'] += int(frames[i].s != frames[j].s)
        separated['metrics'] += int(shells[i] != shells[j])
    print('centered branch separation', dict(separated))


if __name__ == '__main__':
    walk()
    ties = 0
    for a,b,c,d in product(range(-3,4), repeat=4):
        if any((a,b,c,d)):
            ties += check_reflection(Frame.from_vector(None, Eis(a,b), Eis(c,d)))
    print('box ties', ties, 'of 2400')
    E = Curve.named('secp256k1')
    P = E.generator().xy()
    chart = ChordChart.at(E, P)
    for f in ChordFrame(E, P, P).walk(15):
        check_reflection(Frame.from_xy(E, chart.centered(f.state())))
    print('16 large centered frames passed')
