"""Affine-only controls for note 238. Run python3 -Werror -m notes.238_code.affine_operations."""
from math import gcd
from random import Random

from sympy import n_order

from draft.cm_transfer import CMTransfer
from .compare import affine_sample
from .matched import PAIRS, matched_cover


def turn(E, P, R):
    minus = E.mul(-1, R)
    return minus, E.add(P, minus)


def check(pair, reverse):
    codec = CMTransfer(pair, reverse=reverse)
    E, F = codec.source, codec.target
    a, b = int(n_order(2, E.order)), int(n_order(2, F.order))
    states = a // gcd(a, b)
    print('periods', a, b, 'minimum auxiliary states', states, 'bits', (states-1).bit_length())
    rng = Random(238)
    starts = [None] + [affine_sample(E, rng) for _ in range(128)]
    doubled, summed = 0, 0
    for P in starts:
        R = affine_sample(E, rng)
        Q, tag = codec.encode(P)
        assert tag < 48
        # The original tag works for every signed CM rotation on the companion.
        X, Y = P, Q
        for _ in range(3):
            for sign in (1, -1):
                moved = F.mul(sign, Y)
                assert codec.decode(moved, tag) == E.mul(sign, X)
            X, Y = E.phi(X), F.phi(F.phi(Y))
        # A canonical encoding of a sum fixes its point independently of its tag.
        if P is not None:
            doubled += F.add(Q, Q) == codec.encode(E.add(P, P))[0]
            summed += F.add(Q, codec.encode(R)[0]) == codec.encode(E.add(P, R))[0]
        # Two source registers. Neither scalar labels nor companion points needed.
        U, V = E.add(P, R), E.add(P, E.mul(-1, R))
        half = (E.order+1)//2
        assert E.mul(half, E.add(U, V)) == P
        assert E.mul(half, E.add(U, E.mul(-1, V))) == R
        assert turn(E, *turn(E, *turn(E, P, R))) == (P, R)
        assert turn(E, P, E.mul(-1, E.phi(P)))[0] == E.phi(P)
    print(E.p, 'to', F.p, 'native double and sum point matches out of 128:', doubled, summed)


if __name__ == '__main__':
    for name in PAIRS:
        model = matched_cover(name)
        for reverse in (False, True):
            check(model.pair, reverse)
