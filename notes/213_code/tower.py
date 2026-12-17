"""Run python3 -Werror -m notes.213_code.tower. Only public coordinate data."""
from math import gcd, prod

from draft import Curve, EisensteinCover
from draft.curve import CURVES


def phi9(x, p):
    u = pow(x, 3, p)
    return (u*u+u+1) % p


def tower(value, p, factors):
    """For each prime, return (projection, exact cyclotomic index) by level."""
    value %= p
    if not value:
        raise ValueError("zero is outside the multiplicative group")
    n = p-1
    assert prod(l**e for l, e in factors.items()) == n
    rows = {}
    for l, e in factors.items():
        levels = []
        prev, order = 1, 1
        for i in range(1, e+1):
            w = pow(value, n//l**i, p)
            assert pow(w, l, p) == prev
            if w != 1:
                order *= l
                assert pow(w, order, p) == 1 and pow(w, order//l, p) != 1
            levels.append((w, order))
            prev = w
        rows[l] = levels
    return rows


def index(value, E):
    levels = tower(value, E.p, E.order_factors.p_minus)
    order = prod(row[-1][1] for row in levels.values())
    assert pow(value, order, E.p) == 1
    assert all(pow(value, order//l, E.p) != 1
               for l in levels if order % l == 0)
    return (E.p-1)//order


def check(name):
    C = EisensteinCover.named(name)
    E, F = C.pair.curve, C.pair.companion
    p = E.p
    G, B = C.marks
    H = E.mul((E.order+1)//2, G)
    x = H[0]
    assert E.add(H, H) == G
    for K, P in ((E, H), (E, G), (F, B)):
        v = phi9(P[0], K.p)
        assert all(phi9(P[0]*K.beta**i, K.p) == v for i in range(3))
        if v:
            assert index(v, K) >= 1
    f = E.order_factors.p_minus
    assert f[7] == 1
    exponent = (p-1)//7
    valid = hits = 0
    exact = []
    for byte in range(256):
        u = (x & ~255) + byte
        if u >= p or pow(u**3+E.b, (p-1)//2, p) != 1:
            continue
        valid += 1
        v = phi9(u, p)
        if pow(v, exponent, p) == 1:
            hits += 1
            if index(v, E) == 7:
                exact.append(f'{byte:02x}')
    results = index(x, E), index(phi9(x, p), E), index(phi9(G[0], p), E)
    print(name, 'indices x(H), Phi9(H), Phi9(G)', results,
          'valid, seventh powers, exact index 7', valid, hits, exact)
    return results, valid, hits, len(exact)


if __name__ == '__main__':
    curves = [Curve.named(name) for name in CURVES]
    assert [gcd(*(n+s for n in ns)) for ns in
            ([E.p for E in curves], [E.order for E in curves])
            for s in (-1, 1)] == [42, 2, 6, 2]
    expected = {
        'secp160k1': ((1, 7, 6), 136, 22, 6),
        'secp192k1': ((6, 1, 2), 126, 21, 7),
        'secp224k1': ((12, 2, 1), 119, 16, 6),
        'secp256k1': ((2, 7, 7), 119, 23, 6),
    }
    for name in CURVES:
        assert check(name) == expected[name]
    # Five levels with two initial trivial readings in the group of order 96.
    assert [order for _, order in tower(5**4, 97, {2: 5, 3: 1})[2]] == [1, 1, 2, 4, 8]
