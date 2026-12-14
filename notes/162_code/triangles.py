"""Run python3 -Werror -m notes.162_code.triangles from the repository root."""
from collections import Counter
from sympy import primerange, sqrt_mod

from draft import Eis, K1Phase, SeededWalk
from draft.k1_phase import FACTORS
from draft.lift_carry import LiftCarry
from draft.zero_carry import gap, kind, orbit

H2 = Eis(6, 3)**2


def roots(m):
    for d in sqrt_mod(-3, m, all_roots=True):
        yield (int(d)-1)*pow(2, -1, m) % m


def census(bound):
    counts = {1: Counter(), 2: Counter()}
    deeper, repeated = [], []
    for m in primerange(5, bound+1):
        # Share adjacent modular powers across the full row.
        powers = [pow(i, m, m*m) for i in range(m)] + [0]
        zeros = {i for i in range(m) if (1+powers[i]-powers[i+1]) % (m*m) == 0}
        forced = {0, m-1, *roots(m)}
        assert forced <= zeros
        assert all(gap(m, r, 3) == 0 for r in forced)
        extra = zeros - forced
        assert (1 in extra) == (pow(2, m-1, m*m) == 1)
        n = 0
        while extra:
            r = min(extra)
            group = orbit(m, r)
            assert group <= extra
            extra -= group
            if kind(m, r) == 'repeated':
                assert len(group) == 3
                repeated.append(m)
            else:
                assert kind(m, r) == 'generic' and len(group) == 6
                n += 1
            statuses = {gap(m, t, 3) == 0 for t in group}
            assert len(statuses) == 1
            if True in statuses:
                deeper.append((m, r))
        counts[m % 3][n] += 1
    print('generic orbit counts', counts, 'repeated', repeated, 'depth 3 extras', deeper)


def probe(bound):
    tested, hits = 0, []
    for m in primerange(5, bound+1):
        if m % 3 != 1:
            continue
        for w in roots(m):
            tested += 1
            r = (H2.a+H2.b*w) % m
            if kind(m, r) not in ('degenerate', 'cubic') and gap(m, r) == 0:
                hits.append((m, w, r, gap(m, r, 3)//(m*m)))
    print('orientations tested', tested, 'extra hits', hits)


def controls():
    pair = SeededWalk(3).cover.pair
    for E in (pair.curve, pair.companion):
        m = E.order
        A = LiftCarry(E)
        for r in range(m):
            assert (A.coefficient(1, r) == 0) == (gap(m, r) == 0)
    assert (H2-11).norm() == 7*79
    assert orbit(79, 11) == {11, 32, 36, 42, 46, 67}
    assert gap(79, 11, 3) == 18*79**2 and gap(79, 16) != 0
    assert gap(59, 11) == 0 and kind(59, 11) == 'generic'
    for m in (59, 79, 97):
        def fermat(a):
            return (pow(a, m-1, m*m)-1)//m
        print(m, 'Q(11), Q(12)', fermat(11), fermat(12), 'gap/m', gap(m, 11)//m)
        assert gap(m, 11)//m == (11*fermat(11)-12*fermat(12)) % m
    for name in FACTORS:
        E = K1Phase(name).curve
        for m, w in ((E.order, E.glv_lambda()), (E.p, E.beta)):
            assert gap(m, w, 3) == 0
            for v in (w, w*w % m):
                assert gap(m, H2.a+H2.b*v) != 0
        print(name, 'both primes and orientations checked')


if __name__ == '__main__':
    controls()
    probe(100000)
    census(4000)
