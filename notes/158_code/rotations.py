"""Run python3 -Werror -m notes.158_code.rotations."""
from collections import Counter
from importlib import import_module
from math import gcd
from draft import EisensteinCover, SeededWalk, K1Phase
from draft.k1_phase import FACTORS
from draft.norm_one import Rotation

harmonics = import_module('notes.154_code.coupling')


def lifts():
    E = SeededWalk(3).cover.pair.curve
    for k in range(1, E.order):
        for a in range(1, E.p):
            u = Rotation.lift(E, k, a)
            assert u.labels(E) == (k, a)
            num, den = u.fraction()
            assert num.norm() == den**2
            assert u*u.inverse() == Rotation(1)
            assert (u*u).labels(E) == (k*k % E.order, a*a % E.p)
    assert Rotation(67, 79).labels(E) == (14, 1)
    assert Rotation(14, 79).labels(E) == (2, 1)
    assert Rotation(-9, 79).labels(E) == (96, 1)
    assert Rotation(67, 79)*Rotation(67, 79) != Rotation(14, 79)
    for x, a in [(0, 1), (1, 0)]:
        try:
            Rotation.lift(E, x, a)
        except ValueError:
            continue
        raise AssertionError('a zero component cannot be lifted')
    for name in FACTORS:
        phase = K1Phase(name)
        E = phase.curve
        for u in (1, 2, -1, phase.multiplier, phase.join(-1, 1), phase.join(1, -1)):
            assert Rotation.lift(E, *phase.labels(u)).labels(E) == phase.labels(u)
        print(name, 'CRT lifts verified')


def signed(x):
    """Project F_(p^2)^* onto the subgroup with norm +/-1 for p = 7 mod 8."""
    p = x.F.p
    assert p % 8 == 7 and not x.is_zero()
    return x*(x**(p+1))**(-(p+1)//4)


def tangent_test(p, q):
    cover = EisensteinCover.from_primes(p, q)
    E, G = cover.pair.curve, cover.marks[0]
    def d(P):
        x, y = P
        return -2*y*pow(x, -2, p) % p

    scale = pow(d(G), -1, p)
    seen = {}
    start = G
    for i in range(32):
        P = start
        for j in range(256):
            t = d(P)*scale % p
            # 1 + t*(1+2 omega). A pole must be excluded before reduction.
            if (1+3*t*t) % p:
                u = Rotation(1+t, 2*t).reduce(p, E.beta)
                assert u*Rotation(1-t, -2*t).reduce(p, E.beta) % p == 1
                if t in seen and seen[t][0] != i:
                    print('same normalized tangent', t, 'at (tau, double, P)', seen[t], (i, j, P))
                    return
                seen[t] = i, j, P
            P = E.add(P, P)
        start = E.tau(start)
    raise AssertionError('no witness')


def check(p, q):
    tangent_test(p, q)
    F, z, modes = harmonics.columns(p, q)
    norm_z = z**(p+1)
    assert norm_z == F.embed(1 if p % 32 == 31 else -1)
    assert 32//gcd(p-1, 32) == 16
    x = F(modes[0, 1])
    quotient = lambda v: v**(1-p)
    assert len({quotient(z**i*x) for i in range(32)}) == 16
    assert len({signed(z**i*x) for i in range(32)}) == 32
    assert all(signed(z**i*x) == z**i*signed(x) for i in range(32))
    # A power retraction onto mu_32 exists only when the cofactor is odd.
    exp = (p*p-1)//32
    if gcd(exp, 32) == 1:
        projector = exp*pow(exp, -1, 32)
    else:
        projector = None
    roots = {z**i: i for i in range(32)}
    observed = Counter()
    normalized, pure = set(), set()
    for row in modes:
        a = F(row[1])
        b = signed(a)
        assert signed(b) == b and b**(2*(p+1)) == F.one()
        assert b**2 == quotient(a) or b**2 == -quotient(a)
        normalized.add(b)
        pure.add(quotient(a))
        if projector is not None:
            observed[roots[b**projector]] += 1
            assert b**projector == a**projector
    print(q, 'columns', len(modes), 'quotients', len(pure), 'signed', len(normalized))
    if projector is not None:
        print('projected labels, min/max counts', len(observed), min(observed.values()), max(observed.values()))
        assert len(observed) == 32


if __name__ == '__main__':
    lifts()
    for pair in ((2099263, 2096449), (2528527, 2527297)):
        check(*pair)
