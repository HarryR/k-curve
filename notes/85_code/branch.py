"""Run python3 -m notes.85_code.branch to compare opposite traversals."""
from collections import Counter

from draft import ChordFrame, Curve
from draft.cell import SIGMA, TAU
from draft.chord_frame import ADVANCE

FLIP = SIGMA * TAU


def features(f):
    area = f.profile.initial.area
    p = f.curve.p
    return {
        "area sign": (area > 0) - (area < 0),
        "area": area,
        "metrics": f.profile.initial,
        "profile": f.profile,
        "word parity": len(f.frame.word) % 2,
        "word": f.frame.word,
        "scale norm": f.frame.s.norm(),
        "scale": f.frame.s,
        "quadratic character": pow(f.P[0] - f.third[0], (p-1)//2, p),
    }


def compare(E, anchors):
    """Count each split finite line once. Equal readings cannot select a root."""
    p = E.p
    hits = Counter()
    points = [None, *E.all_points()]
    for Q in anchors:
        a, b = Q
        for P in points:
            f = ChordFrame(E, P, Q)
            g = f.apply(FLIP)
            assert g.triple == (f.third, Q, P)
            assert g.apply(FLIP) == f
            state = f.state()
            if P == f.third:
                hits["fixed"] += 1
                continue
            assert g.state().branch == 1-state.branch
            if state.branch:
                continue
            m = state.slope
            # The next slope from the opposite traversal is the previous slope.
            prev = ChordFrame(E, E.add(P, E.mul(-1, Q)), Q).state().slope
            assert g.apply(ADVANCE).state().slope == prev
            nxt = f.apply(ADVANCE).state().slope
            assert (prev != nxt) == (b != 0)
            if m is None:
                hits["vertical"] += 1
                continue
            hits["finite pairs"] += 1
            hits["previous slope"] += int(prev != nxt)
            u, v = features(f), features(g)
            for k in u:
                hits[k] += int(u[k] != v[k])
            assert (u["quadratic character"] != v["quadratic character"]) == (p % 4 == 3)
            s, t = (m*m-3*a) % p, (3*a*a-2*b*m) % p
            assert (P[0]-f.third[0])**2 % p == (s*s-4*t) % p
            if t:
                assert (prev+nxt+2*m+2*b*s*pow(t, -1, p)) % p == 0
                hits["finite recurrence"] += 1
    return hits


if __name__ == "__main__":
    assert FLIP * ADVANCE * FLIP == ADVANCE.inverse()
    for p, b, anchor in [(79, 3, (25, 67)), (79, 3, None), (7, 1, None), (13, 7, None)]:
        E = Curve.toy(p, b)
        anchors = E.all_points() if anchor is None else [anchor]
        print(p, b, anchor or "all affine anchors", dict(compare(E, anchors)))
