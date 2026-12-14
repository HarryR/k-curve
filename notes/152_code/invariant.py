"""Run python3 -Werror -m notes.152_code.invariant. Two small prime-order pairs."""
from importlib import import_module
from math import gcd, prod
from sympy import factorint, isprime, n_order
from draft import EisensteinCover, K1Phase
from draft.k1_phase import FACTORS

layers = import_module("notes.151_code.layers")
NAMES = ('sum x', 'sum y', 'sum xy', 'sum d', 'prod x', 'prod y', 'prod xy', 'prod d')


def certify(E, factors):
    q = E.order
    R = (q-1)//192
    lam = E.glv_lambda()
    assert q-1 == 192*R and gcd(R, 6) == 1 and prod(factors) == q-1
    for a, order in [(6+3*lam, q-1), (1-lam, q-1), (2*lam, R)]:
        assert pow(a, order, q) == 1
        assert all(pow(a, order//r, q) != 1 for r in set(factors) if order % r == 0)
    assert layers.shifts(E, 192) == [96, 64, 128, 43]
    assert pow(-(1-lam)**32*lam, R, q) == 1
    return R


def orbit(E, P, R):
    """Compute scalar-free features on one complete 2 phi orbit."""
    p = E.p
    sx = sy = sxy = sd = 0
    ax = ay = 1
    start = P
    for _ in range(R):
        x, y = P
        sx += x
        sy += y
        sxy += x*y
        sd -= 2*y*pow(x, -2, p)
        ax, ay = ax*x % p, ay*y % p
        P = E.phi(E.add(P, P))
    assert P == start
    return tuple(t % p for t in (sx, sy, sxy, sd, ax, ay, ax*ay, pow(-2, R, p)*ay*pow(ax, -2, p)))


def rotations(E, seq, z):
    """Check the 32-term transform and all compatible frequencies."""
    F = z.F
    powers = [z**i for i in range(192)]
    assert powers[32] == F.embed(-E.beta**2)
    assert all(seq[(i+32) % 192] == -E.beta**2*seq[i] % E.p for i in range(192))
    assert len({pow(v, 6, E.p) for v in seq}) == 32
    # A fixed ratio already on the base field would have order 192.
    assert len({seq[(i+1) % 192]*pow(v, -1, E.p) % E.p for i, v in enumerate(seq)}) > 1
    values = [F.embed(v) for v in seq]

    def mode(start, frequency):
        return sum((powers[-frequency*j % 192]*values[(start+j) % 192]
                    for j in range(32)), F.zero())

    active = [i for i in range(1, 192, 6) if not mode(0, i).is_zero()]
    assert len(active) == 32
    ref = mode(0, 43)
    for i in range(192):
        assert mode(i, 43) == powers[43*i % 192]*ref
    return len(active)


def check(p, q):
    cover = EisensteinCover.from_primes(p, q)
    E, G = cover.pair.curve, cover.marks[0]
    R = certify(E, tuple(r for r, n in factorint(q-1).items() for _ in range(n)))
    if R == 13163:
        # Phi_R is irreducible over F_p: a single nonconstant orbit rules
        # out shortening its invariant weighted sum with arbitrary fixed weights.
        assert isprime(R) and n_order(p, R) == R-1
        assert all(a != b for a, b in zip(layers.readings(G, p),
                                          layers.readings(E.phi(E.add(G, G)), p)))
    z = layers.aligned_root(E, 192)
    data = []
    P = G
    for _ in range(192):
        data.append(orbit(E, P, R))
        P = E.tau(P)
    assert orbit(E, P, R) == data[0] == orbit(E, E.phi(E.add(G, G)), R)
    assert len({row[:2] for row in data}) == 192
    print(q, p, R, E.b, G, flush=True)
    for col, name in enumerate(NAMES):
        seq = [row[col] for row in data]
        assert len(set(seq)) == (96, 64, 192, 192)[col % 4]
        if col in (2, 3):
            assert rotations(E, seq, z) == 32
        print(name, len(set(seq)), 'values, zeros', seq.count(0), 'first', seq[:3])
    return E, G, data, z


if __name__ == '__main__':
    for pair in [(2099263, 2096449), (2528527, 2527297)]:
        check(*pair)
    certify(K1Phase("secp256k1").curve, FACTORS["secp256k1"][0])
