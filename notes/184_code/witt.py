"""Run python3 -Werror -m notes.184_code.witt from the project root."""
from itertools import product

from draft import (Curve, EisensteinCover, JetCover, PlaneLift, PlaneWitt,
                   ScalarPlane, SeededWalk)
from draft.eisenstein import UNITS
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.witt_carry import WittCarry, ghost_sum, witt_digits


def check(M,x,y):
    n,H = M.plane.n,M.modulus
    T,C,D,B = M.side.teich,M.carry,M.defect,M.section_shift
    d = M.plane.d
    s,e = x
    r,f = y
    t,u = map(M.plane.project,(x,y))
    z = (s+r,e+f)
    assert D(x) == -C(t,d*e)%H
    assert (D(x)+D(y)-D(z))%H == (C(s,r)-T(d)*C(e,f)-C(t,u))%H
    assert C(e,f) == ((e%n+f%n)//n+B(e)+B(f)-B(e+f))%H
    assert C(e,f) == (M.side.frobenius-1)//n*WittCarry(M.side).coefficient(e,f)%H
    assert witt_digits(n,M.side.depth-1,C(e,f)) == ghost_sum(n,M.side.depth,e,f)[1:]
    X,Y,Z = (*x,2%H),(*y,3%H),(1,1,1)
    assert M.add(M.add(X,Y),Z) == M.add(X,M.add(Y,Z))
    a,b = M.join(X)
    assert M.split(a,b) == X
    assert M.join(M.add(X,Y)) == ((a+u)%n,(b+M.join(Y)[1])%M.side.modulus)


def actions(M):
    n,H = M.plane.n,M.modulus
    X,Y = (10%n,1,0),(2,2,1)
    for a in (1,3,n-1):
        for ratio in (0,-1,M.side.root,M.side.root**2):
            assert M.carry(a,ratio*a) == 0
    for unit in UNITS:
        r = M.side.evaluate(unit)
        assert r == M.side.teich(r)
        assert M.act(r,X) == (10*r%n,r%n,0)
        assert M.act(r,M.add(X,Y)) == M.add(M.act(r,X),M.act(r,Y))
        assert M.carry(r,2*r) == r*M.carry(1,2)%H
        assert M.defect((10*r,r)) == r*M.defect((10,1))%H
    # A change of numerical lift by n has a visible effect on the tail.
    assert M.act(1+n,X) == (X[0],1,1)
    assert M.act(-1,X) == ((-10)%n,n-1,0)
    for m in (2,3,1+n):
        s,e,k = M.act(m,Y)
        assert k == (m*Y[2]+(m-M.side.teich(m))//n*M.side.teich(Y[1]))%H


def jets(C,M):
    L = PlaneLift(JetCover(C,level=2),M.plane)
    J = L.jets
    n = M.plane.n
    def encode(X):
        return L.retain(*M.join(X))
    X,Y = (10%n,1,0),(2,2,0)
    assert J.add(encode(X),encode(Y)) == encode(M.add(X,Y))
    for unit in UNITS:
        assert J.act(unit,encode(X)) == encode(M.act(M.side.evaluate(unit),X))
    if n in (79,97):
        S = encode((7,0,0))
        step = encode((3,1,0))
        for _ in range(n):
            S = J.add(S,step)
        assert S == encode((7,0,1))
    assert L.read(encode(M.add(X,Y)))[1] == (1+M.side.teich(2))%(n*n)


def run(C,full):
    for h in (2,4):
        for A in FrobeniusPhase.paired(C.pair.curve,h):
            n = A.prime
            M = PlaneWitt(ScalarPlane(n,3),A)
            actions(M)
            if h == 2:
                jets(C,M)
            for a,b in (product(range(n),repeat=2) if full else [(1,2),(n-1,1),(13,19)]):
                check(M,((7+3*a)%n,a),((2*b+1)%n,b))
            if full:
                X = (7%n,0,0)
                step = (3,1,0)
                for _ in range(n):
                    X = M.add(X,step)
                assert X == (7%n,0,1)
                assert sum(M.carry(i,1) for i in range(n))%M.modulus == 1
                assert sum(M.carry(i,3) for i in range(n))%M.modulus == A.teich(3)%M.modulus
                if n == 97 and h == 2:
                    assert [M.defect((7+3*i,i)) for i in range(3)] == [0,86,44]
                    assert M.carry(1,2) == 93
                    assert [i for i in range(n) if M.carry(i,1)==0] == [0,35,61,96]
                    print('97: closed loop',X,'projection gaps 0, 86, 44')
    print(C.modulus.bit_length(),'bit product passed')


def zeros():
    for depth in (2,3,4,8):
        for A in FrobeniusPhase.paired(SeededWalk(3).cover.pair.curve,depth):
            n = A.prime
            M = PlaneWitt(ScalarPlane(n,3),A)
            found = {i for i in range(n) if M.carry(i,1)==0}
            expected = {0,n-1,A.root%n,A.root**2%n}
            if n == 79 and depth == 2:
                expected.update([11,32,36,42,46,67])
            assert found == expected
            print(n,depth,sorted(found))


def matrices():
    C = EisensteinCover.from_primes(13,7)
    A = next(s for s in FrobeniusPhase.paired(C.pair.curve,2) if s.prime == 7)
    M = PlaneWitt(ScalarPlane(7,3),A)
    n = M.plane.n
    possible = {k%n for k in range(n*n) if n*k%(n*n) == 0}
    count = 0
    for a,b,c,f in product(range(n),repeat=4):
        matrix = ((a,b),(c,f))
        lifts = M.additive_descent_lifts(matrix)
        assert lifts == (M.plane.descend(matrix) is not None and c in possible)
        count += lifts
    assert count == n*n
    print(count,'descending linear parts admit additive lifts')


if __name__ == '__main__':
    matrices()
    zeros()
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        run(C,True)
    for name in FACTORS:
        run(EisensteinCover.from_pi(Curve.named(name).pi),False)
