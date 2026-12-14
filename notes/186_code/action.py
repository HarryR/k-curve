"""Run python3 -Werror -m notes.186_code.action from the project root."""
from itertools import product
from math import gcd

from draft import (Curve, EisensteinCover, FullWittPlane, JetCover, PlaneLift,
                   PlaneWitt, ScalarPlane, SeededWalk, WittAction)
from draft.eisenstein import UNITS
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS


def model(A):
    return FullWittPlane(PlaneWitt(ScalarPlane(A.prime,3),A))


def laws(F,M):
    m = F.modulus
    I = WittAction(F)
    L = WittAction.shear(F,3)
    (a,b),(c,d) = M.matrix
    X = (7,13)
    assert M*M.inverse() == I == M.inverse()*M
    assert M**-3 == M.inverse()*M.inverse()*M.inverse()
    assert (L*M)(X) == L(M(X))
    assert F.adapted(M.apply_raw(F.raw(X))) == M(X)
    x,y = M(X)
    r,s = M.transport_row((2,3))
    assert (r*x+s*y)%m == (2*7+3*13)%m
    C = M*L*M.inverse()
    assert C.matrix[0][1] == -3*b*b*pow(M.determinant,-1,m)%m
    assert C((b,d)) == (b,d)
    assert C.determinant == 1
    assert M**2 == WittAction(F,(((a+d)*a-M.determinant,(a+d)*b),
                                ((a+d)*c,(a+d)*d-M.determinant)))
    assert M.hidden_modulus % (M**11).hidden_modulus == 0
    assert M.descends == (M.hidden_modulus == 1)


def exhaustive(F):
    # All base matrices, each tested via its integer representative at depth 2.
    n = F.base.plane.n
    counts = [0,0,0]
    for a,b,c,d in product(range(n),repeat=4):
        try:
            M = WittAction(F,((a,b),(c,d)))
        except ValueError:
            assert (a*d-b*c)%n == 0
            continue
        counts[0] += 1
        counts[1] += M.determinant%n == 1
        counts[2] += M.descends
        laws(F,M)
    assert counts == [(n*n-1)*(n*n-n),n*(n*n-1),n*(n-1)**2]
    print('base GL, SL, descending',counts)
    # Independently count full trace classes for a fixed first coordinate.
    m = F.modulus
    for b in range(m):
        M = WittAction(F,((1,b),(1,1+b)))
        traces = set()
        for e in range(m):
            X = (2,e)
            trace = []
            for _ in range(7):
                trace.append(X[0])
                X = M(X)
            traces.add(tuple(trace))
        assert len(traces) == M.hidden_modulus


def test(F):
    m = F.modulus
    n = F.base.plane.n
    I,L = WittAction(F),WittAction.shear(F)
    J = WittAction(F,((0,-1),(1,0)))
    R = WittAction(F,((0,-1),(1,-1)))
    assert R**3 == I and J**2 == WittAction(F,((-1,0),(0,-1)))
    assert J*L*J.inverse() == WittAction(F,((1,-1),(0,1)))
    assert R*L*R.inverse() == WittAction(F,((2,-1),(1,0)))
    for unit in UNITS:
        z = F.base.side.evaluate(unit)
        Z = WittAction(F,((z,0),(0,z)))
        assert Z*L == L*Z and R*Z == Z*R
    # Independent point actions on the two registers cannot mix them.
    for k in range(F.base.side.depth+1):
        b = n**k
        A = WittAction(F,((1,b),(0,1)))
        assert A.hidden_modulus == m//gcd(m,b)
        assert (A*L*A.inverse()).hidden_modulus == m//gcd(m,b*b)
        laws(F,A)
    # Under the same active matrix distinct states separate only if the
    # difference survives multiplication by its upper-right coefficient.
    X,Y = (7,1),(7,1+m//n)
    assert J(X)[0] != J(Y)[0]
    for Z in (X,Y):
        r,s = J.transport_row()
        x,y = J(Z)
        assert (r*x+s*y)%m == 7
    assert (L*J)(X) != (J*L)(X)
    for M in (L,J,R,R*L,J*L,WittAction(F,((2,3),(4,5)))):
        laws(F,M)
    assert L**m == I and L**(m//n) != I


def registers(C,F):
    L = PlaneLift(JetCover(C,level=2),F.base.plane)
    J = L.jets
    def encode(x):
        return L.retain(x,x)
    M = WittAction(F,((0,-1),(1,-1)))
    # Rotate two independently retained registers, then check all digits.
    x,y = 7,13
    X,Y = encode(x),encode(y)
    minus = J.act(-UNITS[0],Y)
    assert (minus,J.add(X,minus)) == tuple(map(encode,M((x,y))))


if __name__ == '__main__':
    small = EisensteinCover.from_primes(13,7)
    exhaustive(model(next(A for A in FrobeniusPhase.paired(small.pair.curve,2) if A.prime==7)))
    for C in (small,SeededWalk(3).cover,
              *(EisensteinCover.from_pi(Curve.named(name).pi) for name in FACTORS)):
        for h in (2,3,4):
            for A in FrobeniusPhase.paired(C.pair.curve,h):
                F = model(A)
                test(F)
                if h == 2:
                    registers(C,F)
                if A.prime == 97:
                    L = WittAction.shear(F)
                    M = WittAction(F,((1,97),(0,1)))
                    print(h,M.hidden_modulus,(M*L*M.inverse()).hidden_modulus)
        print(C.modulus.bit_length(),'bit product passed')
