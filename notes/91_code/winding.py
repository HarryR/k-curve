"""Four winding experiments on the marked 97-cycle. Run python3 -m notes.91_code.winding."""
from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import pairwise
from math import gcd
import csv
import sys

from draft import ChordChart, ChordFrame, Curve, Eis, Frame, Hurwitz, Motion, Move, Zi
from draft.cell import SIGMA, TAU
from draft.chord_frame import ADVANCE
from draft.gauss import lift_fp2
from draft.point_relations import neg

E = Curve.toy(79, 3)
Q = (25, 67)
N = E.order
C = ChordChart.at(E, Q)
START = E.add((22, 12), C.H)
FLIP = SIGMA * TAU


def walk(start, step, n):
    path = [start]
    for _ in range(n):
        path.append(E.add(path[-1], step))
    return path


def experiment_one():
    # Use the integer action only as a control. Start the observed orbit
    # separately from the first chord, then use the signed pair operations.
    f = ChordFrame(E, (22, 12), Q)
    index = -12
    assert f.P == E.add(E.mul(index, Q), neg(E, C.H))
    seen = Counter()
    for i in range(2*N+1):
        s = f.state()
        U = C.centered(s)
        assert U == E.mul(index, Q)
        assert f.apply(FLIP).state() == C.state(E.mul(-index, Q))
        assert f.apply(FLIP).state().slope == s.slope
        if i < N:
            seen[s.slope] += 1
        if i in (0, 12, 24, 97, 194):
            print("step", i, "lift", index, "center", U, "state", s)
        index += 1
        f = f.apply(ADVANCE)
    assert FLIP*ADVANCE*FLIP == ADVANCE.inverse()
    assert Counter(seen.values()) == {2: 48, 1: 1}


@dataclass(frozen=True)
class Reading:
    xy: tuple
    q: Hurwitz
    fold: Move
    depth: int
    slope: int | None
    bit: int


@cache
def read(U):
    # O is always a tagged point (None). Zero coordinates and the identity
    # fold are observation conventions at O, not affine coordinates of O.
    xy = U or (0, 0)
    q = Hurwitz.from_eis_coords(*map(E.lift, xy))
    f = Frame.from_xy(E, U)
    s = C.state(U)
    return Reading(xy, q, Move.from_matrix(f.fold_matrix()), len(f.address()), s.slope, s.branch)


@cache
def edge(U, V):
    f, g = read(U), read(V)
    x, y = f.xy
    a, b = g.xy
    # Three sections for the same observed coordinate change.
    kx, ky = E.lift_carry(x, a-x), E.lift_carry(y, b-y)
    bal = lambda v: lift_fp2(v, E.p)
    k = (bal(Zi(x,y)) + bal(Zi(a-x,b-y)) - bal(Zi(a,b))) / E.p
    # The Hurwitz carry can also be computed without division by pi.
    delta = Hurwitz.from_eis_coords(E.lift(a-x), E.lift(b-y))
    h = Hurwitz.from_eis_coords(kx, ky)
    assert f.q + delta - g.q == Hurwitz.from_eis_coords(E.pi, Eis(0))*h
    # A genuinely different edge measurement: twice the imaginary part
    # of the Hamilton product, antisymmetric under traversal reversal.
    prod = f.q.conj()*g.q
    area = prod - prod.conj()
    return (kx, ky, k, h, area, g.depth-f.depth, g.bit-f.bit,
            int(g.bit != f.bit), f.fold.inverse()*g.fold)


def measure(path):
    """Only observed centered points enter the accumulator, never step labels."""
    x, y, gaussian, h, area = Eis(0), Eis(0), Zi(0), Hurwitz(), Hurwitz()
    depth = bit = toggles = 0
    fold = Move.identity()
    for U, V in pairwise(path):
        dx, dy, dg, dh, da, dl, db, flips, relative = edge(U,V)
        x, y, gaussian = x+dx, y+dy, gaussian+dg
        h, area = h+dh, area+da
        depth, bit, toggles = depth+dl, bit+db, toggles+flips
        fold = fold*relative
    assert h.eis_coords() == (x,y)
    assert fold == read(path[0]).fold.inverse()*read(path[-1]).fold
    assert depth == read(path[-1]).depth-read(path[0]).depth
    assert bit == read(path[-1]).bit-read(path[0]).bit
    return x, y, gaussian, h, area, depth, bit, toggles


def experiment_two(path):
    names = ("kx", "ky", "Gaussian", "Hurwitz", "area", "depth", "bit", "toggles")
    for i, name in enumerate(names):
        vals = [edge(U,V)[i] for U,V in pairwise(path)]
        print(name, "nonzero edges", sum(value != type(value)(0) for value in vals))
    print("totals", measure(path))
    # Replace y by y/(x^2+1), which is regular at O with value zero.
    # -1 is nonsquare in F_79, so all affine points are covered too.
    def regular(U):
        if U is None:
            return 0
        x,y = U
        return y*pow(x*x+1, -1, E.p) % E.p
    print("alternative ordinate carry",
          sum((E.lift_carry(regular(U), regular(V)-regular(U)) for U,V in pairwise(path)), Eis(0)))


def winding(path):
    """Calibrated on one circuit. Valid only for closed nearest-neighbor paths."""
    if path[0] != path[-1]:
        raise ValueError("open path")
    steps = {Q, neg(E,Q), None}
    if any(E.add(V, neg(E,U)) not in steps for U,V in pairwise(path)):
        raise ValueError("skipped edge")
    y = measure(path)[1]
    return -y.a-y.b


def experiment_three(path):
    partial = path[:18]
    cases = [(path,1), (path[::-1],-1), (path + path[1:],2),
             (path + path[-2::-1],0), (partial + partial[-2::-1],0)]
    ref = measure(path)
    for points, turns in cases:
        result = measure(points)
        assert winding(points) == turns
        assert result[:3] == tuple(t*turns for t in ref[:3])
        assert result[3:5] == tuple(Hurwitz(2*turns)*t for t in ref[3:5])
        assert result[5:7] == (0,0)
        print("closed", len(points)-1, "winding", turns, "ky", result[1],
              "Gaussian", result[2], "toggles", result[-1])
    # Two full turns observed every other step have the same start and finish.
    sparse = (path + path[1:])[::2]
    print("two turns, stride 2, raw totals", measure(sparse))
    try:
        winding(sparse)
    except ValueError as error:
        assert str(error) == "skipped edge"
    else:
        raise AssertionError("sparse observations treated as nearest neighbors")

    # Backtracking in the middle of a loop, then continuing across the seam.
    detour = path[:18] + path[16:5:-1] + path[7:]
    assert winding(detour) == 1 and measure(detour)[:5] == ref[:5]


def stride_census():
    """Keep the same centered coordinate system, vary the sampled step."""
    totals = []
    for step in walk(None, Q, N-1)[1:]:
        path = walk(None, step, N)
        assert len(set(path)) == N
        x, y, g, _, area, *_ = measure(path)
        assert x == Eis(0) and g.a == 0
        totals.append((y, g, area))
    for (y,g,area), (yr,gr,ar) in zip(totals, reversed(totals)):
        assert (y,g,area) == (-yr,-gr,-ar)
    print("distinct ky, Gaussian, area totals",
          *(len({row[i] for row in totals}) for i in range(3)))
    print("zero totals", *(sum(row[i] == zero for row in totals)
                            for i,zero in enumerate((Eis(0), Zi(0), Hurwitz()))))
    print("steps sharing Q's ky", [j for j,(y,_,_) in enumerate(totals,1) if y == totals[0][0]])
    directions = set()
    for _, _, area in totals:
        v = (area.i2, area.j2, area.k2)
        divisor = gcd(*v)
        assert divisor
        directions.add(tuple(x // divisor for x in v))
    print("distinct oriented area directions", len(directions))


def relative(first, second):
    return [Motion.between(x,y,curve=E).offset for x,y in zip(first,second,strict=True)]


def experiment_four():
    # Both paths travel for 17 steps. Then the first waits for the second.
    first = walk(START, Q, 17)
    first += [first[-1]]*N
    second = walk(START, Q, 17+N)
    diff = relative(first, second)
    assert first[-1] == second[-1] and winding(diff) == 1
    assert winding(relative(second, first)) == -1
    # Translate both observers by a different point at each sample.
    drift = walk(Q, E.mul(7,Q), len(diff)-1)
    shifted = [[E.add(u,t) for u,t in zip(xs,drift)] for xs in (first,second)]
    assert relative(*shifted) == diff
    print("relative winding", winding(diff), "endpoints", diff[0], diff[-1])
    # Open paths have a boundary contribution depending on the starting point.
    totals = Counter()
    for U in walk(None,Q,N-1):
        short, long = walk(U,Q,17), walk(U,Q,17+N)
        assert short[-1] == long[-1]
        y1, y2 = measure(short)[1], measure(long)[1]
        assert y2-y1 == Eis(2,-3)
        totals[y1] += 1
    print("open 17-step ky over all origins", totals)


def export(path, filename):
    with open(filename, 'w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['step','center','slope','bit','edge_kx','edge_ky','edge_gaussian',
                         'cumulative_ky','cumulative_gaussian','cumulative_area','depth_change','toggles'])
        for i, U in enumerate(path):
            obs = read(U)
            d = edge(path[i-1],U) if i else ('','','')
            t = measure(path[:i+1])
            writer.writerow([i,U or 'O',obs.slope,obs.bit,*d[:3],t[1],t[2],t[4],t[5],t[7]])


if __name__ == '__main__':
    path = walk(START,Q,N)
    experiment_one()
    experiment_two(path)
    experiment_three(path)
    stride_census()
    experiment_four()
    if len(sys.argv) == 2:
        export(path,sys.argv[1])
