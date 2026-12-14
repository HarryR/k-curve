"""Run python3 -Werror -m notes.202_code.transfer."""
from draft import Curve, EisensteinCover, SeededWalk
from draft.cm_transfer import CMTransfer
from draft.k1_phase import FACTORS


def check(cover, full):
    for reverse in (False, True):
        codec = CMTransfer(cover.pair, reverse)
        E, F = codec.source, codec.target
        G = cover.marks[int(reverse)]
        samples = range(E.order) if full else (0, 1, 2, 3, 17, 12345, E.order-1)
        seen = set()
        for n in samples:
            P = E.mul(n, G)
            Q, tag = codec.encode(P)
            assert 0 <= tag < 48 and codec.decode(Q, tag) == P
            assert codec.encode(E.phi(P)) == (F.phi(F.phi(Q)), tag)
            assert codec.encode(E.mul(-1, P)) == (F.mul(-1, Q), tag)
            seen.add((Q, tag))
        assert len(seen) == len(samples)
        print(E.p.bit_length(), len(seen), 'round trips,', len({Q for Q, _ in seen}), 'target points')


if __name__ == '__main__':
    for cover in (EisensteinCover.from_primes(13, 7), SeededWalk(3).cover):
        check(cover, True)
    for name in FACTORS:
        check(EisensteinCover.from_pi(Curve.named(name).pi), False)

    from math import isqrt
    from sympy import primerange

    total = 0
    for p in primerange(7, 400):
        for q in primerange(7, p):
            d = 4*p-(p+1-q)**2
            if p % 6 == q % 6 == 1 and d > 0 and d == 3*isqrt(d//3)**2:
                check(EisensteinCover.from_primes(p, q), True)
                total += p+q
    assert total == 5632
