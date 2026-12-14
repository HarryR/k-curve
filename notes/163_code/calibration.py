"""Run python3 -Werror -m notes.163_code.calibration from the repository root."""
from importlib import import_module
from draft import Eis, EisensteinCover, K1Phase, SeededWalk, W
from draft.cm_lift import CMLift
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.zero_carry import gap

H = Eis(6, 3)
TAU = 1-W


def check(E, depth, toy=False):
    lift = CMLift(E)
    L = lift.period
    for i, A in enumerate(FrobeniusPhase.paired(E, depth)):
        m, n = A.prime, A.modulus
        f = A.frobenius
        u = (f-1)//m % m
        J = lambda a: A.phase(A.evaluate(a))
        assert J(1+L) % (m*m) == 1+m*u
        assert J(W) == 0 and J(H) == 3*J(TAU) % (n//m)
        for a in (Eis(2), TAU, H, H.conj(), 1+L, H**2):
            x, j = A.evaluate(a), J(a)
            assert A.teich(x)*pow(f, j, n) % n == x
            assert j % m == lift.split(a)[1][i]
            assert ((pow(x, m-1, m*m)-1)//m + u*j) % m == 0
            assert J(a*H) == (j+J(H)) % (n//m)
            assert J(a*(1+L**2)) % (m*m) == (j+m*u) % (m*m)
        for r in (range(m-1) if toy else (0, 1, 2, 11, A.root, A.evaluate(H**2))):
            j = A.triangle(r)
            assert A.teich(1+r)*(pow(f, j, n)-1) % n == gap(m, r, depth)
            assert (j*u*(1+r)-gap(m, r)//m) % m == 0
        if toy:
            r = A.evaluate(H**2) % m
            x = A.evaluate(H**2)
            assert (1+r)*(A.phase(1+x)-A.triangle(r)) % m == r*A.phase(x) % m
            assert (A.triangle(r), A.phase(1+x)) == ((381, 7922), (5135, 2492))[i]
            print('m, u, J(H), J(1+L), J(H*(1+L²)), r, triangle J',
                  m, u, J(H), J(1+L), J(H*(1+L**2)), r, A.triangle(r))
            options = {J(H*(1+k*L**2)) % (m*m) for k in range(m)}
            assert options == set(range(J(H) % m, m*m, m))


def harmonics():
    P = import_module('notes.157_code.prime_harmonics').Phases()
    E = P.E
    L = CMLift(E).period
    sides = FrobeniusPhase.paired(E)
    for z in (TAU, H, Eis(5)):
        other = z*(1+128*L**2)
        assert P.read(z) == P.read(other)
        for A in sides:
            x, y = map(A.evaluate, (z, other))
            assert x % A.prime**2 == y % A.prime**2
            assert A.phase(x) != A.phase(y)
    # CRT forces both principal exponents to zero while keeping the row
    # and fixing the local norm to 1 modulo 128.
    from sympy.ntheory.modular import crt
    a, b = sides
    rows = set()
    for i in range(32):
        x = a.teich(pow(a.evaluate(TAU), i, a.prime))
        z = Eis(int(crt([a.modulus, b.modulus, 128], [x, 1, 1])[0]))
        assert a.phase(a.evaluate(z)) == b.phase(b.evaluate(z)) == 0
        rows.add(P.read(z))
    assert rows == {(i, 0, i) for i in range(32)}
    print('32 distinct rows with both principal phases zero')


def grid(p, q):
    C = EisensteinCover.from_primes(p, q)
    E, P = C.pair.curve, C.marks[0]
    A = FrobeniusPhase.paired(E)[0]
    R = (q-1)//192
    w = pow(A.evaluate(TAU), R*pow(R, -1, 192), q)*A.root**2 % q
    assert pow(w, 32, q) == q-1
    # Compare full 32-sample inputs to the DFT at signed return.
    assert E.mul(pow(2, 3*R, q), P) == P
    assert E.mul(pow(w, 64, q), P) == P
    for step, period in ((2, 3*R), (w, 64)):
        before = [E.mul(pow(w, i, q), P) for i in range(32)]
        after = [E.mul(pow(step, period, q), V) for V in before]
        assert before == after
        j = A.phase(pow(step, period, A.modulus))
        assert j == period*A.phase(step) % (q*q) and j % q != 0
        print('q, step, period, return phase', q, step, period, j)


if __name__ == '__main__':
    check(SeededWalk(3).cover.pair.curve, 3, True)
    for name in FACTORS:
        check(K1Phase(name).curve, 4)
        print(name, 'depth four passed')
    harmonics()
    grid(2099263, 2096449)
    grid(2528527, 2527297)
