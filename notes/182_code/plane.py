"""Run python3 -Werror -m notes.182_code.plane from the project root."""
from collections import Counter
from itertools import product,permutations

from draft import (ScalarPlane, exceptional_anchors, separating_anchor,
                   SeededWalk, EisensteinCover, Curve)
from draft.eisenstein import UNITS
from draft.k1_phase import FACTORS


def classify(n,d):
    plane = ScalarPlane(n,d)
    counts = Counter()
    for a,b,c,f in product(range(n),repeat=4):
        M = ((a,b),(c,f))
        offset = (2,3)
        result = plane.descend(M,offset)
        images = {}
        for s,e in product(range(n),repeat=2):
            t = plane.project((s,e))
            y = plane.project((a*s+b*e+2,c*s+f*e+3))
            if images.setdefault(t,y) != y:
                break
        else:
            assert result is not None
            assert all(y == (result[0]*t+result[1])%n for t,y in images.items())
            counts['all'] += 1
            counts['invertible'] += bool((a*f-b*c)%n)
            continue
        assert result is None
    assert counts == {'all':n**3,'invertible':n*(n-1)**2}
    print('linear parts',n,counts)


def pairs(values):
    return sum(m*(m-1)//2 for m in Counter(values).values())


def check(E,G,full):
    n = E.order
    units = [E.scalar_ev(u) for u in UNITS[1:]]
    bad = {(v-1)*(w-u)*pow((u-v)*(1-w),-1,n)%n
           for u,v,w in permutations(units,3)}
    assert bad == {r.numerator*pow(r.denominator,-1,n)%n for r in exceptional_anchors()}
    r = separating_anchor(n)
    assert (r is None) == (len(bad)==n-2)
    if n>19:
        assert r == 5 and r not in bad
    if not full:
        return
    pts = [E.mul(i,G) for i in range(n)]
    for name,expected in (('x',0),('y',1),('x3',10)):
        values = [None if P is None else
                  {'x':P[0],'y':P[1],'x3':pow(P[0],3,E.p)}[name] for P in pts]
        def readings(shifts):
            return [tuple(values[(i+j)%n] for j in shifts) for i in range(n)]
        assert pairs(readings([0,1])) == expected
        if name == 'x3':
            assert {j for j in range(2,n) if pairs(readings([0,1,j]))} == bad
            if r is not None:
                plane = ScalarPlane(n,3)
                labels = readings([0,1,r])
                histogram = Counter(labels[plane.project(x)] for x in product(range(n),repeat=2))
                assert len(histogram) == n and set(histogram.values()) == {n}
                print(n,'x³ ambiguous pairs', [pairs(readings(a)) for a in
                      ([0],[0,1],[0,1,2],[0,1,r])], 'plane fibre', n)


if __name__ == '__main__':
    classify(7,3)
    assert len(exceptional_anchors()) == 15
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            check(E,G,True)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            check(E,G,False)
        print(name,'both anchor criteria passed')
