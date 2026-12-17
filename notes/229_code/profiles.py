"""Run python3 -Werror -m notes.229_code.profiles."""
from collections import Counter, defaultdict
from draft import Curve, StarProfile, ToyPairing


def check(p,b,r,mark=None):
    base = Curve.j0(p,b)
    T = ToyPairing(base,r)
    E = T.EC
    P = mark or E.to_base(T.G1)
    t = T.pair(E.embed(P), T.G2)
    profiles = defaultdict(list)
    traces = {}
    degrees = [d for d in range(1,T.k+1) if T.k % d == 0] if p == 7 else [1]
    readings = {d:set() for d in degrees}
    paired = {}
    point, z = P, t
    for _ in range(1,r):
        profile = StarProfile.point(base,point)
        profiles[profile].append(point)
        paired[point] = z
        value, tr = z, E.F.zero()
        orbit = []
        for _ in range(T.k):
            orbit.append(value)
            tr += value
            value = value**p
        assert tr**p == tr
        for d in degrees:
            readings[d].add((profile, sum(orbit[::d], E.F.zero())))
        traces[point] = tr.c[0]
        point, z = base.add(point,P), z*t
    assert point is None and z == E.F.one() and len(traces) == r-1
    for profile, points in profiles.items():
        assert set(profile.points(base)).intersection(traces) == set(points)
        if len(points)>1 and p in (79,7):
            print(profile, [(pt,traces[pt]) for pt in points])
        for pt in points:
            if len(points)>1:
                assert T.pair(E.embed(pt),T.G2) == paired[pt]
    joint = Counter((StarProfile.point(base,pt),tr) for pt,tr in traces.items())
    sizes = {d:len(v) for d,v in readings.items()}
    print(sizes)
    assert len(joint) == sizes[1] == (6 if p==7 else r-1)
    print(p, 'profiles', Counter(map(len,profiles.values())), 'joint',Counter(joint.values()))


if __name__ == '__main__':
    check(79,3,97,(50,5))
    check(97,5,79,(1,43))
    for args in [(7,3,13),(13,6,7),(19,3,13),(37,4,13),(43,6,13),(103,21,97),(727,319,241)]:
        check(*args)
