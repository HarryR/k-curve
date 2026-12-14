"""Run python3 -Werror -m notes.164_code.identities from the repository root."""
from collections import defaultdict
from sympy import primerange, sqrt_mod

from draft import K1Phase, SeededWalk
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.zero_carry import gap


def identities(A, r):
    m, n = A.prime, A.modulus
    h, w = n//m, A.root % m
    T, phase = A.teich, A.triangle

    def B(x):
        return gap(m, x, A.depth)

    def C(a, b):
        return (T(a)+T(b)-T(a+b)) % n

    def check_gap(t, value):
        assert B(t) == value % n
        if t % m != m-1:
            assert phase(t) == A.phase(T(1+t)+value)

    check_gap(-1-r, B(r))
    check_gap(r+1, B(1)+T(2)*B(r*pow(2, -1, m))-B(r))
    check_gap(2*r, B(r)+C(1+r, r)-T(r)*B(1))
    check_gap(w*r, B(r)+C(1+r, (w-1)*r)-C(r, (w-1)*r))
    if r % m:
        inv = pow(r, -1, m)
        a, b, c = A.triple(r)
        assert A.triple(inv) == (a, c, b)
    if (r*r-1) % m:
        assert (phase(r)+phase(-r)-phase(-r*r)) % h == 0
    if (r**3+1) % m:
        modes = A.modes(r)
        assert modes[0] == phase(r**3)
        assert A.modes(w*r) == tuple(x*pow(A.root, k, h) % h
                                      for k, x in enumerate(modes))
        if r % m:
            assert A.modes(inv) == (modes[0], modes[2], modes[1])
        for i, x in enumerate(A.triple(r)):
            assert sum(y*pow(A.root, i*k, h) for k, y in enumerate(modes)) % h == 3*x % h


def classes(m, d, w):
    """Compare relative units directly. Equality is equivalent to equal phases."""
    n = m**d
    T = [pow(r, n//m, n) for r in range(m)]
    U = [(1+x)*pow(y, -1, n) % n for x, y in zip(T, T[1:])] + [None]
    groups = defaultdict(list)
    for r in range(m):
        groups[U[r], U[w*r % m], U[w*w*r % m]].append(r)
    return groups


def survey():
    for d in (2, 3, 4):
        failures = []
        tested = 0
        for m in primerange(7, 2001):
            if m % 3 != 1:
                continue
            tested += 1
            w = (int(sqrt_mod(-3, m))-1)*pow(2, -1, m) % m
            groups = classes(m, d, w)
            if len(groups) < m:
                failures.append(m)
            if m == 73:
                assert w == 8
                assert ([5, 42] in groups.values()) == (d < 4)
                if d == 3:
                    lookup = {r: key for key, values in groups.items() for r in values}
                    print('73 collision', lookup[5], 'translations', lookup[6], lookup[43])
                    assert lookup[6] != lookup[43] and lookup[10] != lookup[11]
        print('depth', d, 'primes', tested, 'with collisions', len(failures), failures[:4])


def toy():
    E = SeededWalk(3).cover.pair.curve
    for d in (2, 3, 4):
        for A in FrobeniusPhase.paired(E, d):
            m = A.prime
            for r in range(m):
                identities(A, r)
            groups = classes(m, d, A.root % m)
            assert len(groups) == len({A.triple(r) for r in range(m)})
            print(m, d, 'distinct triples', len(groups))
            if d == 3 and m == 79:
                for r in (11, 36):
                    print(r, 'triple', A.triple(r), 'modes', A.modes(r),
                          'shift', A.triangle(r+1), 'double', A.triangle(2*r))


if __name__ == '__main__':
    toy()
    survey()
    for name in FACTORS:
        for A in FrobeniusPhase.paired(K1Phase(name).curve, 4):
            for r in (0, 1, -1, 2, -2, 11, 36, A.root, -A.root, -A.root**2):
                identities(A, r % A.prime)
        print(name, 'both sides passed')
