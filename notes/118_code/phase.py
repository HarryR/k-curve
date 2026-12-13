"""One signed turn on a finite difference grid. Run python3 -m notes.118_code.phase."""
from fractions import Fraction
from math import gcd

from draft import CompanionPair, Curve, Eis


def frequencies(pair):
    E = pair.curve
    z = (E.annihilator()*E.pi).conj()
    return z.a, z.b, z.a-z.b


def from_turn(pair, turn, axis=0):
    """Input is an exact signed phase in turns, not an affine point."""
    E = pair.curve
    M = E.order * E.p
    j = turn*M
    if not isinstance(j, (int, Fraction)) or j % 1:
        raise ValueError("expected an exact turn on the common grid")
    h = int(j)*pow(frequencies(pair)[axis], -1, M) % M
    return h % E.order, h % E.p


def inspect(pair, full=False):
    E = pair.curve
    N, p = E.order, E.p
    M = N*p
    freq = frequencies(pair)
    assert all(gcd(f, M) == 1 for f in freq)
    centered = []
    seen = set()
    for k in range(N):
        a0 = pair.transfer_label(k)
        for a in range(p) if full else (a0,):
            w = pair.difference_address(k, a)
            d = pair.difference_turns(w)
            for i, turn in enumerate(d):
                assert from_turn(pair, turn, i) == (k, a)
                assert from_turn(pair, -turn, i) == (-k % N, -a % p)
            if a == a0:
                centered.append(int(M*d[0]))
            seen.add(d[0])
            if full:
                j = int(M*d[0])
                assert (j*73 % 97, j*18 % 79) == (k, a)
                assert (j*3263 % M, j*4401 % M) == (M*d[1], M*d[2])
                assert p*d[0] % 1 == Fraction(4*k % N, N)
                assert N*d[0] % 1 == Fraction(22*a % p, p)
    assert len(seen) == (M if full else N)
    centered.sort()
    gap = min(b-a for a, b in zip(centered, centered[1:]+[centered[0]+M]))
    if full:
        assert freq == (101, 54, 47) and gap == 7
        assert from_turn(pair, Fraction(-235, M)) == (14, 36)
        assert from_turn(pair, Fraction(444, M)) == (14, 13)
        assert pair.difference_address(26, 47) == Eis(-1, -2)
        assert pair.transfer_label(26) == 47 and from_turn(pair, Fraction(7, M)) == (26, 47)
        assert len({min(t, 1-t) for t in seen}) == (M+1)//2
    print(f"{N} x {p}: {len(seen)} pairs, three axes checked; closest centered s gap {gap}/{M}")


if __name__ == "__main__":
    for p, b, c in [(79, 3, 5), (97, 5, 3), (31, 3, 7), (67, 2, 13),
                    (97, 10, 5), (109, 11, 29), (139, 2, 2), (661, 23, 5)]:
        E = Curve.j0(p, b)
        F = Curve.j0(E.order, c)
        pair = CompanionPair(E, F, (1, 43) if p == 79 else next(iter(F.all_points())))
        inspect(pair, full=(p == 79))
