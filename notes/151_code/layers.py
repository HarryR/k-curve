"""Run python3 -Werror -m notes.151_code.layers from the repository root."""
from math import gcd
from sympy import factorint
from draft import Fq, SeededWalk, EisensteinCover, K1Phase
from draft.k1_phase import FACTORS


def shifts(E, M):
    """Known multipliers only. Read the exponent mod M, not a whole discrete log."""
    q, l = E.order, E.glv_lambda()
    h = (6+3*l) % q
    r = (q-1)//M
    lookup = {pow(h, i*r, q): i for i in range(M)}
    assert len(lookup) == M
    return [lookup[pow(a, r, q)] for a in (-1, l, 2, 1-l)]


def aligned_root(E, M):
    """Construct an M-th root in the minimal field. Align the CM rotation."""
    F = Fq(E.p, 2 if M == 96 else 4)
    assert (F.q-1) % M == 0
    for i in range(1, 100):
        z = F([i, 1])**((F.q-1)//M)
        if z**(M//2) == F.one() or z**(M//3) == F.one():
            continue
        if z**64 != F.embed(E.beta):
            z = z**-1
        assert z**64 == F.embed(E.beta) and z**M == F.one()
        return z
    raise AssertionError('no primitive root among test seeds')


def layers(M):
    m = 6
    while m <= M:
        yield m
        m *= 2


def structure(E, M, factors):
    p, q = E.p, E.order
    assert (q-1) % M == 0 and gcd((q-1)//M, 6) == 1
    h = (6 + 3*E.glv_lambda()) % q
    assert pow(h, q-1, q) == 1 and all(pow(h, (q-1)//r, q) != 1 for r in factors)
    sign, cm, double, tau = shifts(E, M)
    assert sign == M//2 and cm == 64
    assert (cm + 3*tau) % M == 1
    def order(a):
        n = q-1
        for r in set(factors):
            while n % r == 0 and pow(a, n//r, q) == 1:
                n //= r
        assert pow(a, n, q) == 1
        return n

    orders = tuple(order(a) for a in (1-E.glv_lambda(), 2, 2*E.glv_lambda()))
    print('orders of tau, 2, 2*lambda:', orders)
    if q == 97:
        assert orders == (32, 48, 16)
    elif q == 594241:
        assert orders == (198080, 148560, 49520)
    else:
        R = (q-1)//M
        assert M == 192 and orders == (q-1, 3*R, R)
        assert tau == 43 and double == 128
        e = R*pow(R, -1, M)
        assert order(pow(h, e, q)) == M
        assert pow(2*E.glv_lambda(), e, q) == 1
        assert pow(1-E.glv_lambda(), e, q) == pow(h, tau*e, q)
        assert pow(2, e, q)*E.glv_lambda() % q == 1
        assert pow(h, (q-1)//2, q) == q-1
    z = aligned_root(E, M)
    assert z**(p*p) == (-z if M == 192 else z)
    print('q =', q, 'phase order, degree, negation, CM, double, tau')
    previous = None
    for m in layers(M):
        w = z**(M//m)
        if previous is not None:
            assert w**2 == previous
            assert w**(m//2) == -z.F.one()
        previous = w
        deg = next(d for d in (1, 2, 4) if pow(p, d, m) == 1)
        assert w**(p**deg) == w
        assert (sign % m != 0) == (m == M)
        if m < M:
            assert pow(h, m*((q-1)//m), q) == 1
            assert pow(h, m*((q-1)//(2*m)), q) == q-1
        print(m, deg, sign % m, cm % m, double % m, tau % m)
    return z


def readings(P, p):
    x, y = P
    return (x, x*x % p, y, -2*y*pow(x, -2, p) % p, x*y % p)


def advance(E, P):
    Q = E.add(E.add(P, P), E.phi(P))
    return E.add(Q, E.add(Q, Q))


def buckets(E, P, M):
    """One pass over the six-unit quotient. Group equal weights before summing."""
    bins = [[0]*5 for _ in range(M)]
    for i in range((E.order-1)//6):
        row = bins[i % M]
        for j, value in enumerate(readings(P, E.p)):
            row[j] += value
        P = advance(E, P)
    return bins, P


def weighted(bins, z, m, col):
    """Sum over a sixth of the group, valid for a compatible observable."""
    M = len(bins)
    return sum((z**((-i*(M//m)) % M)*z.F.embed(row[col])
                for i, row in enumerate(bins)), z.F.zero())


def experiment(cover, M):
    E, G = cover.pair.curve, cover.marks[0]
    p, q = E.p, E.order
    z = structure(E, M, factorint(q-1))
    bins, end = buckets(E, G, M)
    L = (q-1)//6
    assert end == E.mul(pow(6+3*E.glv_lambda(), L, q), G)
    names = ['x', 'x^2', 'y', 'd', 'xy']
    valid = {}
    for m in layers(M):
        w = z**(M//m)
        valid[m] = {}
        for col, (a, b) in enumerate(zip(readings(G, p), readings(end, p))):
            # Six translates of the partial sum form a geometric progression.
            ratio = z.F.embed(b*pow(a, -1, p)) * w**-L
            assert ratio**6 == z.F.one()
            if ratio != z.F.one():
                assert sum((ratio**i for i in range(6)), z.F.zero()).is_zero()
                continue
            value = weighted(bins, z, m, col)
            if not value.is_zero():
                valid[m][col] = value
        print('nonzero full sums', m, [names[i] for i in valid[m]])
        assert set(valid[m]) == ({3, 4} if m == M else {0 if (M//m)%3 == 1 else 1})
    # Direct affine queries. No scalar labels are used by buckets or weighted.
    for n in (range(M) if M == 96 else (1, 97, 192)):
        P = E.mul(pow(6+3*E.glv_lambda(), n, q), G)
        data, _ = buckets(E, P, M)
        prev = None
        for m, refs in valid.items():
            for col, base in refs.items():
                phase = weighted(data, z, m, col)*base.inv()
                assert phase == z**(n*(M//m))
                if prev is not None:
                    assert phase**2 == prev
            prev = phase
    if M == 96:
        # Full independent scalar sum, including the modes that cancel.
        for m in layers(M):
            w = z**(M//m)
            full = [z.F.zero() for _ in names]
            P = G
            for i in range(q-1):
                for j, v in enumerate(readings(P, p)):
                    full[j] = full[j] + w**-i*z.F.embed(v)
                P = advance(E, P)
            for j, total in enumerate(full):
                assert total == z.F.embed(6)*valid[m].get(j, z.F.zero())


if __name__ == '__main__':
    experiment(SeededWalk(3).cover, 96)
    experiment(EisensteinCover.from_primes(593071, 594241), 192)
    model = K1Phase('secp256k1')
    structure(model.curve, 192, FACTORS['secp256k1'][0])
