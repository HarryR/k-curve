"""Run python3 -Werror -m notes.154_code.coupling. Small test curves only."""
from importlib import import_module
from itertools import combinations_with_replacement
import numpy as np
from sympy import factorint
from draft import EisensteinCover, Fq

positions = import_module("notes.153_code.positions")


def columns(p, q):
    cover = EisensteinCover.from_primes(p, q)
    E, P = cover.pair.curve, cover.marks[0]
    factors = tuple(r for r, e in factorint(q-1).items() for _ in range(e))
    R, w, _ = positions.split(E, factors)
    rows = []
    for _ in range(32):
        rows.append(positions.row(E, P, R))
        P = E.mul(w, P)
    # A small quadratic field with i^2 = -1, p = 3 mod 4.
    assert p % 4 == 3
    F = Fq(p, 2)
    z = next(a for i in range(1, 100)
             if (a := F([i, 1])**((p*p-1)//32))**16 == -F.one())
    weights = [[(z**((-i*f) % 32)).c for f in range(32)] for i in range(32)]
    grid = np.array(rows, dtype=np.int64).T
    # Normalize by 32 so ordinary cyclic convolution represents multiplication.
    assert 32*p*p < 2**63
    modes = (grid @ np.array(weights).reshape(32, 64) % p)*pow(32, -1, p) % p
    modes = modes.reshape(R, 32, 2)
    assert np.array_equal(modes[:, :, 0], modes[:, np.arange(32)*p % 32, 0])
    assert np.array_equal((-modes[:, :, 1]) % p, modes[:, np.arange(32)*p % 32, 1])
    return F, z, modes


def conv(x, y):
    return [sum((x[i]*y[f-i] for i in range(32)), x[0].F.zero()) for f in range(32)]


def dynamics(F, modes):
    delta = [F.one()]+[F.zero()]*31
    for j in (0, 1, 31, len(modes)-1):
        a, b = [[F(row) for row in modes[i]] for i in (j, (j+1) % len(modes))]
        u = [v-x for v, x in zip(delta, a)]
        v = [t-y for t, y in zip(delta, b)]
        d = [F.embed(4)*t-F.embed(3)*x for t, x in zip(delta, conv(a, a))]
        assert conv(v, conv(d, d)) == [F.embed(64)*x for x in u]


def rank(rows, prime):
    basis = {}
    for row in rows:
        for i, a in enumerate(row):
            if a:
                if i not in basis:
                    basis[i] = [x*pow(a, -1, prime) % prime for x in row]
                    break
                row = [(x-a*y) % prime for x, y in zip(row, basis[i])]
    return len(basis)


def product_test(F, modes):
    p = F.p
    reps = [f for f in range(32) if f <= p*f % 32]
    orders = [p-1 if f in (0, 16) else p*p-1 for f in reps]
    assert len(reps) == 17
    samples = [[F(row[f]) for f in reps] for row in modes[:49]]
    assert all(not a.is_zero() for sample in samples for a in sample)
    inv = [a.inv() for a in samples[0]]
    ratios = [[a*b for a, b in zip(row, inv)] for row in samples[1:]]
    for ell in factorint(p*p-1):
        active = [i for i, n in enumerate(orders) if n % ell == 0]
        powers = [[row[i]**(orders[i]//ell) for i in active] for row in ratios]
        gen = next(x for row in powers for x in row if x != F.one())
        lookup, x = {}, F.one()
        for j in range(ell):
            lookup[x] = j
            x *= gen
        assert len(lookup) == ell and x == F.one()
        r = rank([[lookup[x] for x in row] for row in powers], ell)
        print('prime', ell, 'rank', r, '/', len(active))
        assert r == len(active)


def independent(matrix, p):
    """Check full column rank over F_p[i] by modular row reduction."""
    re, im = (np.ascontiguousarray(matrix[:, :, k]) for k in (0, 1))
    for j in range(re.shape[1]):
        pivots = np.flatnonzero(re[j:, j] | im[j:, j])
        if not len(pivots):
            return False
        h = j+int(pivots[0])
        if h != j:
            for m in (re, im):
                m[[j, h]] = m[[h, j]]
        a, b = int(re[j, j]), int(im[j, j])
        inv = pow((a*a+b*b) % p, -1, p)
        x, y = re[j, j+1:], im[j, j+1:]
        u = ((a*x+b*y) % p)*inv % p
        v = ((a*y-b*x) % p)*inv % p
        r, s = re[j+1:, j:j+1], im[j+1:, j:j+1]
        # Delay reduction until a value is used as a pivot or coefficient.
        re[j+1:, j+1:] -= r*u-s*v
        im[j+1:, j+1:] -= r*v+s*u
        if j+1 < re.shape[1]:
            for m in (re, im):
                m[j+1:, j+1] %= p
                m[j+1, j+2:] %= p
    return True


def rational_test(F, modes):
    # A ratio of two polynomials with shift one gives a relation between
    # neighboring weights after restricting to the doubling row of G.
    p, n = F.p, 412
    assert 2*n*p*p < 2**63
    groups = [[] for _ in range(32)]
    X = modes[:n, :, 0].T.copy()
    Y = modes[:n, :, 1].T.copy()
    for degree in range(4):
        for term in combinations_with_replacement(range(32), degree):
            a, b = np.ones(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
            for f in term:
                a, b = (a*X[f]-b*Y[f]) % p, (a*Y[f]+b*X[f]) % p
            groups[sum(term) % 32].append(np.stack((a, b), axis=-1))
    sizes = []
    for f in range(32):
        terms = groups[f]+groups[(f+1) % 32]
        sizes.append(len(terms))
        assert len(terms) <= n
        assert independent(np.stack(terms, axis=1), p)
    print('adjacent weights, independent columns', min(sizes), max(sizes))


def calibration(F, z, modes):
    """Use two W-invariants for the column, one rotating mode for the row."""
    p = F.p
    norms = (modes[:,:,0]**2 + modes[:,:,1]**2) % p
    assert np.all(norms)
    # When p = 15 mod 32 both odd norms have weight 16.
    divisor = modes[:, 16, 0] if p % 32 == 15 else np.ones(len(modes), dtype=np.int64)
    inv = np.array([pow(int(x), -1, p) for x in divisor], dtype=np.int64)
    A, B = (norms[:, f]*inv % p for f in (1, 3))
    print('distinct column keys', len(set(A)), len(set(B)), len(set(zip(A, B))))
    assert len(set(zip(A, B))) == len(modes)
    table = {(a, b): F(v).inv() for a, b, v in zip(A, B, modes[:, 1])}
    for i in range(32):
        w = z**i
        a1, a3 = F(modes[0, 1])*w, F(modes[0, 3])*w**3
        d = F(modes[0, 16])*w**16 if p % 32 == 15 else F.one()
        key = tuple(int((a**(p+1)*d.inv()).c[0]) for a in (a1, a3))
        assert a1*table[key] == w
    # At column j this choice of correction is 1/Z_1(2^j G).
    # Doubling must leave the corrected reading unchanged.
    for j, key in enumerate(zip(A, B)):
        assert F(modes[j, 1])*table[key] == F.one()


def check(p, q):
    F, z, modes = columns(p, q)
    dynamics(F, modes)
    product_test(F, modes)
    rational_test(F, modes)
    calibration(F, z, modes)


if __name__ == '__main__':
    for pair in [(2099263, 2096449), (2528527, 2527297)]:
        check(*pair)
