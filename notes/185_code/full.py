"""Run python3 -Werror -m notes.185_code.full from the project root."""
from itertools import product

from draft import (Curve, EisensteinCover, FullWittPlane, JetCover, PlaneLift,
                   PlaneWitt, ScalarPlane, SeededWalk)
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS

SHEAR = ((4,-9),(1,-2))  # (t,e) -> (t,t+e) when d=3


def model(A, slope=None):
    return FullWittPlane(PlaneWitt(ScalarPlane(A.prime,3),A),slope)


def matrices():
    A = next(s for s in FrobeniusPhase.paired(EisensteinCover.from_primes(13,7).pair.curve,2)
             if s.prime == 7)
    F = model(A)
    n = A.prime
    single = full = naive = 0
    for a,b,c,f in product(range(n),repeat=4):
        M = ((a,b),(c,f))
        B = (3,4)
        L,D = F.lift_map(M,B)
        assert F.reduce(D) == B
        assert tuple(map(F.reduce,L)) == M
        expected = F.base.plane.descend(M,B)
        result = F.descend(L,D)
        assert (result is None) == (expected is None)
        if expected is not None:
            assert result == tuple(map(A.teich,expected))
        assert (F.project(F.apply((F.slope,1),L)) == 0) == (result is not None)
        single += F.base.additive_descent_lifts(M)
        full += result is not None
        naive += F.descend(tuple(tuple(map(A.teich,row)) for row in M)) is not None
    assert (single,full) == (n*n,n**3)
    print('order 7: one tail',single,'full',full,'entrywise',naive)


def laws(F,X,Y):
    n,m = F.base.plane.n,F.modulus
    T = F.base.side.teich
    U,E = F.adapted(X)
    assert F.raw((U,E)) == X
    assert F.base.plane.project(F.reduce(X)) == U%n
    assert F.project(F.add(X,Y)) == (U+F.project(Y))%m
    forget = F.forget_visible_tail
    assert forget(F.add(X,Y)) == F.base.add(forget(X),forget(Y))
    s,e = F.reduce(X)
    t = U%n
    k,l = (X[0]-T(s))//n,(X[1]-T(e))//n
    gap = F.base.defect((s,e))+k-T(3)*l-(F.slope-T(3))//n*E
    assert (U-T(t))//n % (m//n) == gap%(m//n)
    assert F.project(F.lift((s,e),adapted=True)) == T(t)
    M,B = F.lift_map(SHEAR)
    assert F.adapted(F.apply(X,M,B)) == (U,(U+E)%m)
    assert F.apply(F.add(X,Y),M) == F.add(F.apply(X,M),F.apply(Y,M))
    assert F.apply(X,M) == F.add(X,F.raw((0,U)))
    assert F.descend(M,B) == (1,0)


def readings(F):
    n,m = F.base.plane.n,F.modulus
    X = F.raw((7,n+1))
    for j in range(F.base.side.depth+1):
        other = FullWittPlane(PlaneWitt(ScalarPlane(n,3+n**j),F.base.side),F.slope+n**j)
        u,v = F.project(X),other.project(X)
        modulus = m//(n**j)
        assert F.compare_projections(other,u,v) == (X[1]%modulus,modulus)
        if j:
            assert F.compare_projections(other,u,v+1) is None
            # A change of basis preserving both adapted coordinates gives
            # identical visible values, a different experiment.
            assert other.project(other.raw(F.adapted(X))) == u
    if n == 97 and m == n*n:
        G = FullWittPlane(F.base,F.slope+n)
        assert G.project(X) == m-90
        assert F.compare_projections(G,7,m-90) == (1,97)


def jet_pair(C,F):
    # Two independent registers, each retaining one full adapted coordinate.
    L = PlaneLift(JetCover(C,level=2),F.base.plane)
    J = L.jets
    def registers(X):
        U,E = F.adapted(X)
        return L.retain(U,U), L.retain(E,E)
    X = F.lift((10,1))
    Y = F.lift((2,2))
    A,B = registers(X)
    assert tuple(L.read(Z)[1] for Z in (A,B)) == F.adapted(X)
    assert registers(F.apply(X,*F.lift_map(SHEAR))) == (A,J.add(A,B))
    assert registers(F.add(X,Y)) == tuple(J.add(a,b) for a,b in zip((A,B),registers(Y)))


def run(C,full):
    previous = {}
    for h in (2,3,4):
        for A in FrobeniusPhase.paired(C.pair.curve,h):
            n = A.prime
            F = model(A)
            readings(F)
            if h == 2:
                jet_pair(C,F)
            if full and h == 2:
                for s,e in product(range(n),repeat=2):
                    laws(F,(s+n*e,e+n*s),(e,s))
            for plane in (F,model(A,3)):
                laws(plane,plane.lift((10,1)),plane.raw((n+7,2*n+3)))
            M,B = F.lift_map(SHEAR,(1,2))
            if h > 2:
                old,oldM,oldB = previous[n]
                assert tuple(tuple(x%old.modulus for x in row) for row in M) == oldM
                assert tuple(x%old.modulus for x in B) == oldB
            previous[n] = F,M,B
            if n == 97 and h == 2:
                L,_ = F.lift_map(SHEAR)
                naive = tuple(tuple(map(A.teich,row)) for row in SHEAR)
                assert F.descend(naive) is None
                assert F.project(F.apply((F.slope,1),naive)) == 3104
                assert L == ((2041,6587),(1,7370))
                X = F.raw((1,0))
                for _ in range(n):
                    X = F.apply(X,L)
                assert F.adapted(X) == (1,97)
                assert F.reduce(X) == (1,0)
                assert F.digits(F.adapted(X)) == ((1,0),(0,1))
                print('97 shear steps:',F.adapted(X),'naive drift',3104)
    print(C.modulus.bit_length(),'bit product passed')


if __name__ == '__main__':
    matrices()
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        run(C,True)
    for name in FACTORS:
        run(EisensteinCover.from_pi(Curve.named(name).pi),False)
