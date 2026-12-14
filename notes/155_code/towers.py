"""Run python3 -Werror -m notes.155_code.towers. Add --search to regenerate higher seeds."""
from argparse import ArgumentParser
from math import gcd
from sympy import isprime, n_order

from draft import Eis, EisensteinCover, K1Phase
from draft.eisenstein import UNITS
from draft.curve import eisenstein_prime


def v2(x):
    if not x:
        raise ValueError("zero has no finite valuation")
    return (x & -x).bit_length()-1


def valuation(z):
    return v2(gcd(z.a, z.b))


def lift(z, bits, p, q):
    """One simultaneous norm lift. z is a solution modulo 2**bits."""
    m = 1 << bits
    assert bits >= 1 and z.b % 2
    assert (z.norm()-p) % m == ((z-1).norm()-q) % m == 0
    # The two rows of the derivative modulo 2 are (1,a) and (1,a+1).
    dp, dq = ((p-z.norm())//m) % 2, ((q-(z-1).norm())//m) % 2
    db = dp ^ dq
    da = (dp-z.a*db) % 2
    return z+Eis(m*da, m*db)


def seed_tower(E):
    # Reproduce the true pair, and independently continue the q=1 branch.
    z = limit = Eis(E.pi.a % 2, 1)
    for n in range(1, 257):
        z = lift(z, n, E.p, E.order)
        limit = lift(limit, n, E.p, 1)
        m = 2 << n
        assert z == Eis(E.pi.a % m, E.pi.b % m)
        assert limit.norm() % m == E.p % m and (limit-1).norm() % m == 1
        assert (z == limit) == (n+1 <= 6)
        if n in (5, 6, 7, 11):
            print('mod', m, z, limit)
    # Test all four next-bit pairs on both conjugate branches.
    for a in range(32):
        for b in range(1, 32, 2):
            z = Eis(a, b)
            for i in range(4):
                w = z + Eis(32*(i % 2), 32*(i//2))
                assert lift(z, 5, w.norm(), (w-1).norm()) == w


def extension_towers(E):
    F = EisensteinCover.from_pi(E.pi).pair.companion
    assert F.pi == (1-E.pi).conj()
    for C, start in ((E, 1), (F, 2)):
        assert valuation(C.pi**3-1) == start and valuation(C.pi**3+1) == 1
        for n in range(1, 100):
            expected = start+v2(n) if n % 3 == 0 else 0
            d1, d2 = C.group_structure(n)
            assert v2(d1) == v2(d2) == expected
    # Reduce before squaring to check high extension degrees without large fields.
    for r, level in [(E.p, 1), (E.order, 6)]:
        x = r
        for j in range(65):
            n = level if not j else (4 if r == E.p else 6)+j
            assert (x-1) % (2 << n) == 1 << n
            x = x*x % (1 << 80)


def matched(pi, s):
    p, q = pi.norm(), (pi-1).norm()
    r, rem = divmod(q-1, 3 << s)
    if rem or gcd(r, 6) != 1 or p == q or not isprime(q) or not isprime(p):
        return False
    lam = (1-pi.a)*pow(pi.b, -1, q) % q
    return (n_order(2, q) == 3*r and n_order(2*lam, q) == r
            and n_order(1-lam, q) == q-1 and n_order(6+3*lam, q) == q-1)


def search(s, max_r):
    """Bounded scan of q = 1 + 3*2**s*r and the possible adjacent primes."""
    for r in range(1, max_r+1, 2):
        q = (3 << s)*r+1
        if r % 3 == 0 or pow(2, 3*r, q) != 1 or not isprime(q) or n_order(2, q) != 3*r:
            continue
        rho = eisenstein_prime(q)
        for u in UNITS:
            pi = 1+u*rho
            if pi.b < 0:
                pi = pi.conj()
            if matched(pi, s):
                return pi
    raise ValueError('no seed in range')


# (s, A, B) for pi = A + B omega.
HIGHER = [(6, 1606, 397), (7, 226, 2209), (8, -4191, 3791),
          (9, 7065, 9923), (10, -14175, 18383), (11, 27377, 63447),
          (12, 235409, 227367), (13, 168670, 135733)]
CONTROL = [(69593, 279747), (77785, 62659), (81881, 316611),
           (126937, 332995), (20441, 365763), (8153, 353475)]


def examples(E, regenerate):
    for j, (a, b) in enumerate(CONTROL):
        z = Eis(a, b)
        p, q = z.norm(), (z-1).norm()
        assert valuation(z-E.pi) >= 12 and isprime(p) and isprime(q)
        assert v2(q-1) == 6 and v2(int(n_order(2, q))) == j
        print('same 12 bits', p, q, j)
    for s, a, b in HIGHER:
        z = Eis(a, b)
        assert matched(z, s)
        cover = EisensteinCover.from_pi(z)
        C, G = cover.pair.curve, cover.marks[0]
        q = C.order
        r = (q-1)//(3 << s)
        # Isolate the 2-component of the norm-three motion.
        odd = 3*r
        e = odd*pow(odd, -1, 1 << s)
        w = pow(1-C.glv_lambda(), e, q)
        assert pow(w, 1 << (s-1), q) == q-1
        assert C.mul(pow(w, 1 << (s-1), q), G) == C.mul(-1, G)
        print('level', s, C.p, q, r, 'positions', 1 << (s-1))
        if regenerate:
            assert search(s, r) == z


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--search', action='store_true')
    args = parser.parse_args()
    E = K1Phase('secp256k1').curve
    seed_tower(E)
    extension_towers(E)
    examples(E, args.search)
