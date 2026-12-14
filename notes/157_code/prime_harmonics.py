"""Run python3 -Werror -m notes.157_code.prime_harmonics [--csv]."""
from argparse import ArgumentParser
from collections import Counter
import csv
from importlib import import_module
from math import gcd
from pathlib import Path
from sympy import primerange

from draft import Eis, K1Phase, W, eisenstein_prime

local = import_module('notes.156_code.transport').phase
TAU = 1-W


class Phases:
    """Only supplied Eisenstein multipliers, in units of a tau step."""
    def __init__(self):
        self.E = E = K1Phase('secp256k1').curve
        self.q = q = E.order
        self.r = (q-1)//192
        t = E.scalar_ev(TAU)
        self.slots = {pow(t, self.r*i, q): i for i in range(192)}
        assert len(self.slots) == 192

    def outer(self, z):
        a = self.E.scalar_ev(z)
        if not a:
            raise ValueError('multiplier is zero on the outer group')
        return self.slots[pow(a, self.r, self.q)]

    def read(self, z):
        x, y = self.outer(z) % 32, local(z, 7)
        return x, y, (x-y) % 32

    def ratio(self, z):
        return (self.outer(z)-self.outer(z.conj())) % 192


def survey(P):
    for a in primerange(3, 10001):
        x, y, d = P.read(Eis(a))
        assert y % 2 == 0 and y == local(Eis(a+64), 7)
        assert pow(a, (P.q-1)//2, P.q) == pow(-1, d, P.q)
        row = dict(prime=a, outer=x, local=y, delta=d, period=32//gcd(d, 32),
                   split='ramified' if a == 3 else 'inert')
        if a % 3 == 1:
            z = eisenstein_prime(a)
            u, v, w = P.read(z)
            i, j, k = P.read(z.conj())
            assert v == j and (u+i) % 32 == x and (w+k) % 32 == d
            r = P.ratio(z)
            assert r % 32 == (w-k) % 32
            assert z*z.conj() == Eis(a)
            row.update(split='split', A=z.a, B=z.b, factor_outer=u, conjugate_outer=i,
                       factor_local=v, ratio32=r % 32, ratio64=r % 64, ratio192=r)
        yield row


def invisible(P, n):
    """Norm-one ratio z/bar(z) equal to 1 mod 2**n but equal to tau mod rho."""
    E, q = P.E, P.q
    v = E.annihilator().conj()*(1 << n)
    c = E.scalar_ev(TAU-1)*pow(E.scalar_ev(v), -1, q) % q
    z = 1+c*v
    assert (z-1).a % (1 << n) == z.b % (1 << n) == 0
    assert E.scalar_ev(z.conj()) == 1 and E.scalar_ev(z) == E.scalar_ev(TAU)
    assert P.ratio(z) == 1
    return z


def certify(P, rows):
    by_prime = {row['prime']: row for row in rows}
    assert len(rows) == 1228
    first = {}
    for row in rows:
        first.setdefault(row['delta'], row['prime'])
    assert len(first) == 32 and first[1] == 19
    assert P.read(Eis(5119)) == (1, 0, 1)
    assert P.read(Eis(1091)) == (0, 2, 30)
    assert len({P.read(Eis(5119**i * 1091**j))[:2]
                for i in range(32) for j in range(16)}) == 512
    assert by_prime[73]['ratio192'] == 97
    assert by_prime[1657]['ratio192'] == 191
    assert by_prime[5701]['ratio192'] == 1
    q, E = P.q, P.E
    t = E.scalar_ev(TAU)
    e = P.r*pow(P.r, -1, 192)
    for l, sign in [(73, -1), (1657, 1), (5701, 1)]:
        z = eisenstein_prime(l)
        if l == 1657:
            z = z.conj()
        a = E.scalar_ev(z)*pow(E.scalar_ev(z.conj()), -1, q) % q
        assert pow(a, e, q) == sign*pow(t, e, q) % q
        assert pow(sign*a*pow(t, -1, q), P.r, q) == 1
    # tau and a norm-one ratio realize all pairs of 32 phases.
    z = eisenstein_prime(5701)
    pairs = set()
    for i in range(32):
        for j in range(32):
            a, b, _ = P.read(TAU**i*z**j)
            c, d, _ = P.read(z.conj()**j)
            pairs.add(((a-c) % 32, (b-d) % 32))
    assert len(pairs) == 1024
    for depth in (1, 6, 7, 32, 64, 256, 1024):
        invisible(P, depth)
    # Check the minimal local modulus separately for each harmonic.
    for f in range(32):
        L = [f*local(Eis(i), 7) % 32 for i in range(1, 64, 2)]
        modulus = next(m for m in (1, 4, 8, 16, 32, 64)
                       if len({((2*i+1) % m, L[i]) for i in range(32)}) == max(1, m//2))
        assert modulus == (1 if f % 16 == 0 else 64//gcd(16, f))
    print('first primes by delta:', [first[i] for i in range(32)])
    print('period counts:', sorted(Counter(row['period'] for row in rows).items()))
    print('split primes:', sum(row['split'] == 'split' for row in rows))
    print('all prime, split ratio, projector and harmonic tests passed')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--csv', action='store_true', help='write the reproducible prime table')
    args = parser.parse_args()
    P = Phases()
    rows = list(survey(P))
    certify(P, rows)
    if args.csv:
        with Path(__file__).with_name('primes.csv').open('w', newline='') as fp:
            writer = csv.DictWriter(fp, fieldnames=list(next(r for r in rows if r['split'] == 'split')),
                                    lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
