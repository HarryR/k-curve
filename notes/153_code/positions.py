"""Run python3 -Werror -m notes.153_code.positions from the repository root."""
from importlib import import_module
from sympy import factorint
from draft import EisensteinCover, K1Phase
from draft.k1_phase import FACTORS

previous = import_module('notes.152_code.invariant')


def split(E, factors):
    R = previous.certify(E, factors)
    q, l = E.order, E.glv_lambda()
    t, u = (1-l) % q, 2*l % q
    e = R*pow(R, -1, 192)
    a = pow(t, e, q)
    w = l*l*a % q
    drift = pow(t, 1-e, q)
    assert pow(drift, R, q) == 1 and pow(a, 32, q) == -l*l % q
    assert pow(w, 32, q) == q-1 and pow(w, 64, q) == 1
    assert w*l*drift % q == t
    assert pow(2, 3*R, q) == 1 and pow(2, R, q) != 1
    assert pow(u, R, q) == 1
    for r in set(factors):
        if R % r == 0:
            assert pow(drift, R//r, q) != 1
    print('order', q, 'R', R, 'W', w, flush=True)
    return R, w, drift


def c(E, P):
    return (1-3*E.b*pow(P[1], -2, E.p)) % E.p


def row(E, P, R):
    # Projected doubling from note 105.
    p = E.p
    start = x = c(E, P)
    result = []
    for _ in range(R):
        result.append(x)
        x = (1-64*(1-x)*pow(4-3*x*x, -2, p)) % p
    assert x == start
    return result


def area(a, b, p):
    return sum(a[j-1]*b[j]-a[j]*b[j-1] for j in range(len(a))) % p


def fourier_check(E, grid):
    # A primitive 32nd root lies in F_(p^2) on both examples.
    z = previous.layers.aligned_root(E, 192)**6
    p = E.p
    assert z**16 == -z.F.one() and z**(p*p) == z
    weights = [z**(-i) for i in range(32)]
    # Each column is a full W circle. Compute the coefficients with integer
    # dot products instead of doing each addition in the extension.
    def mode(col):
        return z.F([sum(x*w.c[r] for x, w in zip(col, weights))
                    for r in range(z.F.n)])
    values = [mode(col) for col in zip(*grid)]
    start = [r[0] for r in grid]
    assert mode(start[1:]+start[:1]) == z*values[0]
    assert sum(values, z.F.zero()) == mode([sum(r) for r in grid])
    assert not sum(values, z.F.zero()).is_zero()
    assert len(set(values)) == len(values) and all(not v.is_zero() for v in values)
    print('column phases: distinct, zeros, adjacent equal',
          len(set(values)), sum(v.is_zero() for v in values),
          sum(values[j] == values[j-1] for j in range(len(values))))
    # For every primitive frequency find a ratio along the doubling
    # direction whose order contains the full 2-part of p^2-1.
    witnesses = []
    for f in range(1, 32, 2):
        weights = [z**(-i*f) for i in range(32)]
        a = mode(start)
        assert not a.is_zero()
        for j, col in enumerate(zip(*grid)):
            b = mode(col)
            if not b.is_zero() and (b*a.inv())**((p*p-1)//2) == -z.F.one():
                witnesses.append(j)
                break
    assert len(witnesses) == 16
    print('nonsquare witnesses for odd frequencies', witnesses)


def check(p, q):
    cover = EisensteinCover.from_primes(p, q)
    E, G = cover.pair.curve, cover.marks[0]
    factors = tuple(r for r, n in factorint(q-1).items() for _ in range(n))
    R, w, drift = split(E, factors)
    # Only the small controls need the numerical shift. W uses no search.
    s = next(i for i in range(R) if pow(2*E.glv_lambda(), i, q) == drift)
    print('tau drift', s, 'after 32', 32*s % R)
    grid, raw = [], []
    P = Q = G
    for i in range(32):
        grid.append(row(E, P, R))
        raw.append(row(E, Q, R))
        P, Q = E.mul(w, P), E.tau(Q)
    assert P == E.mul(-1, G)
    assert len({x for r in grid for x in r}) == 32*R
    assert c(E, Q) == grid[0][32*s % R]
    for i in range(32):
        shift = i*s % R
        assert raw[i] == grid[i][shift:]+grid[i][:shift]
    sums = [sum(r) % p for r in grid]
    aligned = [area(grid[i], grid[(i+1) % 32], p) for i in range(32)]
    ordinary = [area(raw[i], raw[i+1], p) for i in range(31)] + [area(raw[-1], row(E, Q, R), p)]
    print('row readings: distinct, first three')
    for values in (sums, aligned, ordinary):
        assert len(set(values)) == 32
        print(len(set(values)), values[:3])
    fourier_check(E, grid)


if __name__ == '__main__':
    for pair in [(2099263, 2096449), (2528527, 2527297)]:
        check(*pair)
    split(K1Phase('secp256k1').curve, FACTORS['secp256k1'][0])
