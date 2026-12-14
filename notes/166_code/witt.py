"""Run python3 -Werror -m notes.166_code.witt from the repository root."""
from itertools import product

from draft import Eis, K1Phase, SeededWalk, W
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.lift_carry import LiftCarry
from draft.witt_carry import WittCarry, ghost_sum, witt_digits


def check(A, a, b):
    K = WittCarry(A)
    m, d, n, T = A.prime, A.depth, A.modulus, A.teich
    h, D = K.modulus, A.frobenius-1
    u = D//m
    digits = ghost_sum(m, d, a, b)
    x = T(a)+T(b)
    assert digits == witt_digits(m, d, x)
    assert sum(m**i*T(t) for i,t in enumerate(digits)) % n == x % n
    c = K.coefficient(a, b)
    assert (T(a+b)+D*c-x) % n == 0
    assert witt_digits(m, d-1, c*u) == digits[1:]
    assert c % m == digits[1]*pow(u, -1, m) % m
    if d >= 3:
        u0, u1 = witt_digits(m, 2, u)
        c0, c1 = witt_digits(m, 2, c)
        assert digits[2] == (u0*c1+u1*c0) % m
    if (a+b) % m:
        j = A.phase(x)
        assert K.from_phase(a+b, j) == c
        assert (c-(a+b)*j) % m == 0
        if d >= 3:
            assert (c-T(a+b)*(j+D*(j*(j-1)//2))) % (m*m) == 0
    else:
        assert c == 0 and digits == (0,)*d
    # Associativity on a third input, including the lower-digit correction.
    C = K.coefficient
    z = 1-a*b
    assert (c+C(a+b,z)-C(a,b+z)-C(b,z)) % h == 0
    if d >= 3:
        def second(x, y):
            x0,x1 = witt_digits(m, 2, x)
            y0,y1 = witt_digits(m, 2, y)
            return (x1+y1+ghost_sum(m, 2, x0, y0)[1]) % m
        assert second(c, C(a+b,z)) == second(C(a,b+z), C(b,z))
    return c


def transport(A, a, b):
    m, n, T = A.prime, A.modulus, A.teich
    K = WittCarry(A)
    c = K.coefficient(a,b)
    for alpha in (W, 1-W, Eis(2), Eis(6,3), Eis(m)):
        x = A.evaluate(alpha)
        scaled = K.coefficient(x*a, x*b)
        assert scaled == T(x)*c % K.modulus
        assert K.digits(x*a, x*b) == tuple(x*t % m for t in K.digits(a,b))
        if x % m:
            assert x*c % K.modulus == scaled*pow(A.frobenius, A.phase(x), K.modulus) % K.modulus
        assert (x*(T(a)+T(b)-T(a+b))-(A.frobenius-1)*x*c) % n == 0


def toy():
    pair = SeededWalk(3).cover.pair
    for A, E in zip(FrobeniusPhase.paired(pair.curve, 4), (pair.curve, pair.companion)):
        m = A.prime
        L = LiftCarry(E)
        for a,b in product(range(m), repeat=2):
            c = check(A, a, b)
            assert c % m == L.coefficient(a,b)
        for b in range(m):
            transport(A, 1, b)
        t = A.evaluate(Eis(6,3)**2) % m
        print(m, 'pairs', m*m, 'ratio', t, 'Witt sum', ghost_sum(m,4,1,t),
              'calibrated digits', WittCarry(A).digits(1,t),
              'phase mod m²', A.triangle(t) % (m*m))
        assert WittCarry(A).digits(1,t) == ((76,1,73) if m == 97 else (0,69,8))
        if m == 97:
            K = WittCarry(A)
            assert [K.digits(*p)[:2] for p in ((1,1),(2,2),(1,2),(1,3))] == [
                (32,15), (64,30), (76,1), (20,58)]
            assert ghost_sum(m, 2, 32, 64) == (96,66)
            assert ghost_sum(m, 2, 76, 20) == (96,52)
        for d in (2,3,5):
            side = FrobeniusPhase.paired(pair.curve, d)[int(m == 79)]
            for a,b in ((0,0), (1,t), (1,-1), (-2,3), (m+1, 2-m)):
                check(side, a, b)
                transport(side, a, b)


if __name__ == '__main__':
    toy()
    for name in FACTORS:
        E = K1Phase(name).curve
        for A in FrobeniusPhase.paired(E, 4):
            for a,b in ((1,2), (1,11), (1,-1), (0,0), (-3,7), (1,A.root),
                        (A.root, A.evaluate(Eis(6,3)**2))):
                check(A, a, b)
                transport(A, a, b)
        print(name, 'both sides passed')
