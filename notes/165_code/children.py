"""Run python3 -Werror -m notes.165_code.children from the repository root."""
from sympy import primerange, sqrt_mod

from draft import K1Phase, SeededWalk
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.zero_carry import child_split, gap, ratio_from_gap_unit


def check(A, r):
    m, n, T = A.prime, A.modulus, A.teich
    s, d = child_split(m, r, A.depth)
    assert child_split(m, -1-r, A.depth) == (s, -d % n)
    assert (s+d)*pow(2, -1, n) % n == gap(m, 2*r, A.depth)
    assert (s-d)*pow(2, -1, n) % n == gap(m, 2*r+1, A.depth)
    if (2*r+1) % m == 0:
        assert d == 0
    else:
        # Either ordering of the two summands gives the same relative unit.
        t = r*pow(1+r, -1, m) % m if (r+1) % m else 0
        j = A.triangle(t)-A.phase(2)
        assert 2*T(2*r+1)*(pow(A.frobenius, j, n)-1) % n == d
    b = gap(m, r, A.depth)
    if b:
        u = pow(A.frobenius, A.triangle(r), n)
        assert ratio_from_gap_unit(m, A.depth, b, u) == r % m
        # The reflected unit supplies the same normalization without B.
        reflected = pow(A.frobenius, A.triangle(-1-r), n)
        a, c = 1-u, reflected-1
        while a % m == 0:
            assert c % m == 0
            a //= m
            c //= m
        assert a*pow(c, -1, m) % m == r*pow(1+r, -1, m) % m
    if (r*r+r+1) % m == 0:
        # (1+2r)^2 = -3 in the residue field.
        delta = 1+2*T(r)
        h = n//m
        j = A.phase(3)*pow(2, -1, h)-A.phase(2)
        assert 2*delta*(pow(A.frobenius, -A.phase(2), n)
                        -pow(A.frobenius, -j-A.phase(2), n)) % n == d


def survey(m, depth):
    w = (int(sqrt_mod(-3, m))-1)*pow(2, -1, m) % m
    n = m**depth
    T = [pow(r, n//m, n) for r in range(m)]
    B = [(1+T[r]-T[(r+1) % m]) % n for r in range(m)]
    U = [(1+x)*pow(y, -1, n) % n for x, y in zip(T, T[1:])] + [None]
    seen = [{} for _ in range(3)]
    failures = [False]*3
    for r in range(1, m):
        a, b, c = U[r], U[w*r % m], U[w*w*r % m]
        if None in (a, b, c):
            continue
        delta = (B[2*r % m]-B[(2*r+1) % m]) % n
        # M1-M2 = (W^2-W)(A(wr)-A(w^2 r)), with unit prefactor.
        keys = ((a,b,c), (B[r], b*pow(c, -1, n) % n), (B[r],a,b,c))
        for i, key in enumerate(keys):
            if seen[i].setdefault(key, delta) != delta:
                failures[i] = True
        if B[r]:
            assert ratio_from_gap_unit(m, depth, B[r], a) == r
    return failures


if __name__ == '__main__':
    E = SeededWalk(3).cover.pair.curve
    for d in (2, 3, 4):
        for A in FrobeniusPhase.paired(E, d):
            for r in range(A.prime):
                check(A, r)
        bad = [[], [], []]
        for m in primerange(7, 2001):
            if m % 3 == 1:
                for hits, failed in zip(bad, survey(m, d)):
                    if failed:
                        hits.append(m)
        print('depth', d, 'failures by key', list(map(len, bad)), 'last key', bad[-1])
    for m, roots in ((79, (11, 67)), (1093, (1, 151, 941))):
        for r in roots:
            print(m, r, 'parent, left, right, difference in units of m',
                  [gap(m, x)//m for x in (r, 2*r, 2*r+1)], child_split(m, r)[1]//m)
    assert pow(2, 1092, 1093**2) == 1 and pow(151, 2, 1093) == 941
    assert all(gap(1093, r) == 0 for r in (1, 151, 941))
    assert len({child_split(1093, r)[1] for r in (1, 151, 941)}) == 3
    for name in FACTORS:
        for A in FrobeniusPhase.paired(K1Phase(name).curve, 4):
            for r in (0, -1, 1, 11, 36, A.prime//2, A.root, A.root**2):
                check(A, r)
        print(name, 'both sides passed')
