"""ECDSA public verification geometry, not a signature validation API."""
from hashlib import sha256
from itertools import combinations
from math import gcd

from draft import K1Phase
from .fixtures import Q, SAMPLES


def checks():
    phase = K1Phase("secp256k1")
    E, G, M = phase.curve, phase.walk.start, phase.modulus
    N, p = E.order, E.p
    assert E.on_curve(Q) and E.mul(N, Q) is None
    assert N < p

    def sub(A, B):
        return E.add(A, E.mul(-1, B))

    def point(z, r, s):
        w = pow(s, -1, N)
        return E.add(E.mul(z*w % N, G), E.mul(r*w % N, Q))

    states = []
    for message, r, s in SAMPLES:
        assert 1 <= r < N and 1 <= s < N
        z = int.from_bytes(sha256(message).digest(), 'big')
        R = point(z, r, s)
        assert R is not None and R[0] % N == r
        # Use the exact hash integer and lift ratios modulo N*p.
        c = z*pow(r, -1, M) % M
        b = s*pow(r, -1, M) % M
        U = E.mul(b % N, R)
        assert sub(U, E.mul(c % N, G)) == Q
        if s != r:
            C = E.mul(z*pow(s-r, -1, N) % N, G)
            assert sub(Q, C) == E.mul(b % N, sub(R, C))
        # Sign reversal leaves the normalized outer point unchanged.
        reverse = point(z, r, N-s)
        assert reverse == E.mul(-1, R) and reverse[0] % N == r
        assert E.mul((N-s)*pow(r, -1, N) % N, reverse) == U
        readings = []
        for alpha in (1, 2):
            # alpha is a chosen inner label of Q. It is absent from the signature.
            y = (z+r*alpha)*pow(s, -1, p) % p
            assert (s*y-z-r*alpha) % p == 0
            assert ((N-s)*(-y)-z-r*alpha) % p == -N*y % p
            assert ((-s)*(-y)-z-r*alpha) % p == 0
            u = b*y % p
            assert u == (alpha+c) % p
            readings.append(u)
        states.append((U, c, readings))

    edges = {}
    for i, j in combinations(range(len(states)), 2):
        U, c, y = states[i]
        V, d, w = states[j]
        t = (d-c) % M
        assert gcd(t, M) == 1
        edges[i, j] = sub(V, U)
        assert edges[i, j] == E.mul(t % N, G)
        for yy, ww in zip(y, w):
            assert (ww-yy) % p == t % p
        assert phase.orbit(-t) == (phase.orbit(t)+3) % 6
        # Lifting the canonical outer labels instead gives the same outer edge.
        alt = d % N - c % N
        assert (alt-t) % N == 0 and phase.orbit(alt) != phase.orbit(t)  # fixture result
        print(f"{i+1} -> {j+1}: class {phase.orbit(t)}, reversed {phase.orbit(-t)}, "
              f"alternate lift {phase.orbit(alt)}")
    assert E.add(edges[0, 1], edges[1, 2]) == edges[0, 2]
    print("Three normalized points, two choices of inner origin, closed triangle verified.")


if __name__ == "__main__":
    checks()
