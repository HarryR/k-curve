"""Run python3 -Werror -m notes.161_code.carry from the project root."""
from importlib import import_module
from itertools import permutations, product
from random import Random

from draft import Eis, W, EisensteinCover, ExtensionCurve, K1Phase, SeededWalk
from draft.k1_phase import FACTORS
from draft.lift_carry import LiftCarry

cm = import_module("notes.160_code.calibration").cm
H = Eis(6, 3)


def witness(X, rng):
    m = X.base.order
    cofactor, rem = divmod(X.order(), m*m)
    assert not rem and cofactor % m
    for _ in range(100):
        V = X.point_from_x(X.F([rng.randrange(X.base.p) for _ in range(m)]))
        Q = X.mul(cofactor, V)
        if X.mul(m, Q) is not None:
            return Q
    raise AssertionError("missing primitive lift")


def actual(E):
    A = LiftCarry(E)
    m = E.order
    X = ExtensionCurve(E, m)
    Q = witness(X, Random(161))
    G = X.to_base(X.add(X.frobenius(Q), X.mul(-1, Q)))
    points = [E.mul(i, G) for i in range(m)]
    S = [A.normalize(X, P, X.mul(i, Q)) for i, P in enumerate(points)]
    assert A.normalize(X, G, X.frobenius(Q)) == S[1]
    assert A.normalize(X, None, X.embed(G)) is None
    for i, P in enumerate(points):
        assert S[i] == X.mul(A.teich(i), S[1])
        assert X.add(X.frobenius(S[i]), X.mul(-1, S[i])) == X.embed(P)
        for alpha in (Eis(2), -W, 1-W, H, E.pi, E.pi-1, Eis(m)):
            v = E.scalar_ev(alpha)
            assert cm(X, alpha, S[i]) == X.add(S[i*v % m], X.embed(E.mul(A.defect(alpha), P)))
    sections = [[X.mul(A.teich(i), V) for i in range(m)]
                for V in (Q, S[1], X.frobenius(S[1]))]
    carries = {}
    for i, j in product(range(m), repeat=2):
        t = (i+j) % m
        C = A.carry(G, i, j)
        for section in sections:
            assert X.add(section[i], section[j]) == X.add(section[t], X.embed(C))
        carries[i, j] = C
    for i, j, k in product(range(m), repeat=3):
        assert E.add(carries[i,j], carries[(i+j)%m,k]) == E.add(carries[j,k], carries[i,(j+k)%m])
        assert carries[k*i%m,k*j%m] == E.mul(k, carries[i,j])
    total = None
    for i in range(m):
        total = E.add(total, carries[i,1])
    assert X.embed(total) == X.mul(m, Q) and total is not None
    print(m, 'G', G, 'cycle', total, 'C(G,2G)', carries[1,2], 'as multiple', A.coefficient(1,2))


def symbolic(E):
    A = LiftCarry(E)
    m = E.order
    assert A.defect(W) == A.coefficient(1, E.glv_lambda()) == 0
    assert A.defect(E.pi) == 1
    assert A.coefficient(1, 1) == A.defect(Eis(2))
    for a, b in product((Eis(2), W, 1-W, H, E.pi-1, Eis(-1)), repeat=2):
        x, y = E.scalar_ev(a), E.scalar_ev(b)
        assert A.defect(a+b) == (A.defect(a)+A.defect(b)+A.coefficient(x,y)) % m
        assert A.defect(a*b) == (x*A.defect(b)+y*A.defect(a)) % m
    if m < 100:
        print(m, 'doubling, tau, H, H^2 defects', [A.defect(a) for a in (Eis(2),1-W,H,H**2)])
        print('zero ratios', [r for r in range(m) if A.coefficient(1,r)==0])


def triangles(pair):
    for E, command, expected in ((pair.curve, H**2, (2, 76)),
                                 (pair.companion, H.conj()**2, (11, 0))):
        A = LiftCarry(E)
        m, w = E.order, E.glv_lambda()
        r = E.scalar_ev(command)
        assert (r, A.coefficient(1, r)) == expected
        zeros = {k for k in range(m) if A.coefficient(1, k) == 0}
        extra = zeros - {0, m-1, w, w*w % m}
        orbit = {b*pow(a, -1, m) % m for a,b,c in permutations((1, 11, -12))}
        assert extra == (orbit if m == 79 else set())
        print(m, 'paired H^2 triangle', expected, 'extra zeros', sorted(extra))


if __name__ == '__main__':
    pair = EisensteinCover.from_primes(13, 7).pair
    for E in (pair.curve, pair.companion):
        actual(E)
        symbolic(E)
    pair = SeededWalk(3).cover.pair
    triangles(pair)
    for E in (pair.curve, pair.companion):
        symbolic(E)
    for name in FACTORS:
        symbolic(K1Phase(name).curve)
        print(name, 'symbolic checks passed')
