"""Shared multiplier phases. Run python3 -Werror -m notes.146_code.lockstep."""
from collections import Counter
from math import gcd

from draft import K1Phase, SeededWalk, W
from draft.k1_phase import FACTORS


def cubic(x, p, root):
    return (1, root, root**2 % p).index(pow(x, (p-1)//3, p))


def check_toy():
    cover = SeededWalk(3).cover
    E = cover.pair.curve
    G = cover.marks[0]
    q, p = E.order, E.p
    lam, beta = E.glv_lambda(), E.beta
    assert (q, p, lam, beta) == (97, 79, 35, 55)
    assert (pow(14, 98, q), pow(13, 98, p)) == (2, 2*beta % p) == (2, 31)

    def signature(k, a):
        return (cubic(k, q, lam)-cubic(a, p, beta)) % 3

    matched = {(k, a) for k in range(1, q) for a in range(1, p) if not signature(k, a)}
    for r in range(3):
        commands = [(14, 13), (lam, beta), (-1, -1), (2, 2*beta**r % p)]
        seen, todo = {(1, 1)}, [(1, 1)]
        while todo:
            k, a = todo.pop()
            for s, t in commands:
                nxt = k*s % q, a*t % p
                if nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
        assert len(seen) == (2496 if r == 1 else 7488)
        if r == 1:
            assert seen == matched
            assert set(Counter(k for k, a in seen).values()) == {26}
            assert set(Counter(a for k, a in seen).values()) == {32}
        print('97/79', r, len(seen), 'pairs')

    def d(P):
        x, y = P
        return -2*y*pow(x, -2, p) % p

    errors = Counter(signature(k, d(E.mul(k, G))*pow(d(G), -1, p) % p)
                     for k in range(1, q))
    print('Tangent phase differences', sorted(errors.items()))
    assert errors == {0: 36, 1: 18, 2: 42}
    assert pow(14, 96, q) == 1 and pow(13, 96, p) == 10
    assert pow(2, 48, q) == 1 and pow(31, 48, p) == 38


def check_named(name):
    phase = K1Phase(name)
    E = phase.curve
    q, p = E.order, E.p
    lam, beta = E.glv_lambda(), E.beta
    base = gcd(phase.orbits, phase.orbit(-1), phase.orbit(phase.tick(W)))
    indices = []
    for r in range(3):
        a = 2*beta**r % p
        index = gcd(base, phase.orbit(phase.join(2, a)))
        indices.append(index)
        if index == 3:
            # Calibrate the two cubic characters at the shared CM rotation.
            u, v = cubic(lam, q, lam), cubic(beta, p, beta)
            assert u*v
            for s, t in [phase.labels(phase.multiplier), (lam, beta), (-1, -1), (2, a)]:
                assert (v*cubic(s, q, lam)-u*cubic(t, p, beta)) % 3 == 0
    print(name, indices)
    return indices


if __name__ == '__main__':
    check_toy()
    assert {name: check_named(name) for name in FACTORS} == {
        'secp160k1': [3, 1, 1], 'secp192k1': [3, 1, 1],
        'secp224k1': [1, 1, 1], 'secp256k1': [1, 3, 1],
    }
