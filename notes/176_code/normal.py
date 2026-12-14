"""Run python3 -Werror -m notes.176_code.normal from the project root."""
from collections import defaultdict
from itertools import product
from math import inf

from draft import Curve, Eis, EisensteinCover, JetCover, SeededWalk, W, motion_normal, walk_separation
from draft.eisenstein import ZERO, ONE
from draft.k1_phase import FACTORS
from draft.motion_normal import local_normal

H = Eis(6,3)


def exhaustive(m, h):
    n = m**h
    units = [i for i in range(n) if i % m]
    maps, walks = defaultdict(set), defaultdict(set)
    for a,b in product(range(n), repeat=2):
        f = local_normal(m,h,a,b)
        maps[f.linear,f.offset].add((a,b))
        for x in range(n):
            assert f.undo(f.apply(x)) == x
            assert f.apply(a*x+b) == (f.linear*f.apply(x)+f.offset) % n
            w = local_normal(m,h,a,b,start=x)
            # Compare via two increments. Exhaust all initial conditions.
            v = ((a-1)*x+b) % n
            walks[w.linear,w.offset].add((v,a*v % n))
            assert w.apply(x) == 0
            assert w.apply(a*x+b) == w.offset
            assert w.apply(a*(a*x+b)+b) == (w.linear+1)*w.offset % n
    for (a,b), group in maps.items():
        assert group == {(a,(u*b+(1-a)*c) % n) for u in units for c in range(n)}
    for (a,v), group in walks.items():
        assert group == {(u*v % n,u*a*v % n) for u in units}
    assert len(maps) == len(walks) == sum(m**i for i in range(h+1))
    print(n, 'maps',n*n,'pointed walks',n**3,'classes of each',len(maps))


def keys(C,a,b,h,start=None):
    return tuple(f.key for f in motion_normal(C,a,b,level=h,start=start))


def compare(C):
    L = C.period
    assert walk_separation(C,(1+L,ZERO,ONE),(ONE,L,ONE)) == (3,3)
    assert walk_separation(C,(1+L,ZERO,ZERO),(ONE,L,ZERO)) == (2,2)
    assert walk_separation(C,(ONE,ZERO,ZERO),(H,ZERO,ZERO)) == (inf,inf)
    cases = [(H,ONE,ONE),(C.pi,ONE,W),(1+L,ZERO,ONE),(ONE,L,ONE),
             (ONE,ZERO,ZERO),(ONE,C.pi,ONE),(ONE,C.rho,ONE)]
    for h in (1,2,3,4):
        signatures = [keys(C,a,b,h,x) for a,b,x in cases]
        for i,j in product(range(len(cases)),repeat=2):
            levels = walk_separation(C,cases[i],cases[j])
            assert tuple(k != t for k,t in zip(signatures[i],signatures[j])) == tuple(r <= h for r in levels)
        f = keys(C,1+L,ZERO,h)
        g = keys(C,ONE,L,h)
        assert (f == g) == (h == 1)
        assert (keys(C,1+L,ZERO,h,ONE) == keys(C,ONE,L,h,ONE)) == (h <= 2)
        assert keys(C,H,ONE,h) == keys(C,H,ZERO,h)
        assert keys(C,1+L,ONE,h) != keys(C,1+L,ZERO,h)
        assert keys(C,1+L,L,h) == f
        for a,b in ((H,ONE), (1+L,ONE), (1+L**2,L), (C.pi,ONE), (ZERO,W)):
            u,c,x = 1-W,H,W
            new_b = u*b+(1-a)*c
            for start in (None,x):
                z = None if start is None else u*start+c
                old = motion_normal(C,a,b,level=h,start=start)
                new = motion_normal(C,a,new_b,level=h,start=z)
                for left,right in zip(old,new):
                    v,t = left.frame_to(right)
                    assert (v*left.undo(0)+t) % left.modulus == right.undo(0)
                    assert (v*left.undo(1)+t) % left.modulus == right.undo(1)
    for m in (C.pair.curve.order,C.pair.curve.p):
        for h in (2,3,4):
            # Every lift of 1+m has increased order at the next level.
            for t in (0,1,m-1):
                y = 1+m+t*m**h
                assert pow(y,m**(h-1),m**h) == 1
                assert pow(y,m**(h-1),m**(h+1)) != 1
                assert pow(y,m**h,m**(h+1)) == 1


def actual(C):
    L = C.period
    for h in (1,2):
        J = JetCover(C,level=h)
        X = Y = J.from_address(ONE)
        for _ in range(8):
            assert X == Y
            X = J.move(X,1+L,ZERO)
            Y = J.move(Y,ONE,L)
        assert (J.move((None,None),1+L,ZERO) == J.move((None,None),ONE,L)) == (h == 1)
        for a,b in ((H,ONE),(1+L,L),(1+L**2,L),(C.pi,ONE)):
            forms = motion_normal(C,a,b,level=h)
            def frame(X):
                return tuple(f.apply(x) for f,x in zip(forms,J.labels(J.address(X))))
            X = J.from_address(W)
            for _ in range(5):
                Y = J.move(X,a,b)
                assert frame(Y) == tuple((f.linear*x+f.offset)%f.modulus
                                         for f,x in zip(forms,frame(X)))
                X = Y
    print(C.modulus,'actual jet checks passed')


if __name__ == '__main__':
    for m,h in ((7,1),(13,1),(7,2)):
        exhaustive(m,h)
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        compare(C)
        actual(C)
    C = SeededWalk(3).cover
    a = H**1248
    assert walk_separation(C,(a,ZERO,ONE),(ONE,a-1,ONE)) == (3,3)
    for h,expected in enumerate((((0,0),(0,0)), ((1,97),(1,79)),
                                 ((8537,97),(2529,79))), 1):
        forms = motion_normal(C,a,level=h,start=ONE)
        assert tuple((f.linear,f.offset) for f in forms) == expected
    for name in FACTORS:
        compare(EisensteinCover.from_pi(Curve.named(name).pi))
        print(name, 'symbolic checks passed')
