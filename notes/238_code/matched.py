"""Select paired toy equations for the character and shared-factor tests of note 238."""
import argparse
from dataclasses import dataclass, fields
from math import gcd, isqrt, lcm

from sympy import isprime

from draft import Curve, EisensteinCover
from draft.parameters import CURVES


# Cached fixtures. Run with --rebuild to repeat the minimum-max(p,q) search.
PAIRS = {
    'secp160k1': (365611, 366811),
    'secp192k1': (81799, 81517),
    'secp224k1': (529237, 530599),
    'secp256k1': (207327247, 207312577),
}


def characters(r, b):
    return (pow(-3*b*b, (r-1)//3, r) == 1, pow(-2*b, (r-1)//2, r) == 1)


def valuation(n, prime):
    e = 0
    while n % prime == 0:
        n //= prime
        e += 1
    return e


def powers(r):
    return valuation(r-1, 2), valuation(r+1, 2), valuation(r-1, 3)


def shared(p, q):
    return tuple(gcd(p+i, q+j) for i in (-1, 1) for j in (-1, 1))


@dataclass(frozen=True)
class Signature:
    constants: tuple
    characters: tuple
    increasing: bool
    powers: tuple
    shared: tuple

    @classmethod
    def of(cls, p, q, b, c):
        return cls((b, c), (characters(p, b), characters(q, c)), p < q,
                   (powers(p), powers(q)), shared(p, q))

    def differences(self, other):
        return tuple(f.name for f in fields(self) if getattr(self, f.name) != getattr(other, f.name))


def target(name):
    d = CURVES[name]
    return Signature.of(d['p'], d['n'], d['b'], d['companion']['b'])


def signature(cover):
    E, F = cover.pair.curve, cover.pair.companion
    return Signature.of(E.p, F.p, E.b, F.b)


def matched_cover(name):
    p, q = PAIRS[name]
    goal = target(name)
    cover = EisensteinCover.from_primes(p, q, constants=goal.constants)
    diff = goal.differences(signature(cover))
    if diff:
        raise ValueError(f'{name} fixture differs on {diff}')
    return cover


def smallest(goal, limit):
    """Both fields >128 and <=limit. Enumerate CM traces, excluding twists of wrong order."""
    b, c = goal.constants
    best = None
    # The exact 2-adic powers of r±1 give r modulo 2^(max+1).
    modulus = 2**(1+min(max(v[:2]) for v in goal.powers))

    def residue(v):
        a, d = v[:2]
        return (1+2**a if a > d else -1+2**d) % modulus

    difference = residue(goal.powers[1])-residue(goal.powers[0])
    step = lcm(6, modulus)
    start = next(g for g in range(6, step+1, 6)
                 if (g if goal.increasing else -g) % modulus == difference % modulus)
    # Both primes are 1 mod 6. t = p+1-q is odd and 4p = t²+3f² with f odd.
    # The larger square in 4 max(p,q) is (abs(p-q)+1)².
    for f in range(1, isqrt(4*limit//3)+1, 2):
        if 3*f*f >= 4*limit:
            break
        bound = isqrt(4*limit-3*f*f)
        for gap in range(start, bound, step):
            large = ((gap+1)**2+3*f*f)//4
            if large > limit:
                break
            small = large-gap
            if small <= 128:
                continue
            p, q = (small, large) if goal.increasing else (large, small)
            if (p % 3 != 1 or (powers(p), powers(q)) != goal.powers
                    or shared(p, q) != goal.shared):
                continue
            if not isprime(p) or not isprime(q):
                continue
            if (characters(p, b), characters(q, c)) != goal.characters:
                continue
            if Curve.j0(p, b).order == q and Curve.j0(q, c).order == p:
                best = p, q
                limit = large-1
    return best


if __name__ == '__main__':
    from .affine_check import covers
    from .affine_locus import collision_pairs, unit_pair_count

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true', help='verify minimal field sizes')
    parser.add_argument('--profiles', action='store_true', help='check full toy profile loci')
    args = parser.parse_args()
    previous = [signature(C) for C in covers()]
    for name, pair in PAIRS.items():
        C = matched_cover(name)
        goal = target(name)
        assert signature(EisensteinCover.named(name)) == goal
        assert goal == signature(C)
        assert all(goal.differences(s) for s in previous)
        for E, G in zip((C.pair.curve, C.pair.companion), C.marks):
            assert E.on_curve(G) and G is not None and E.mul(E.order, G) is None
        if args.rebuild:
            assert smallest(goal, max(pair)) == pair
        print(name, pair, C.marks, goal)
        if args.profiles:
            for E in (C.pair.curve, C.pair.companion):
                print('  field', E.p, 'unit pairs', unit_pair_count(E.p, E.b),
                      'all pairs', len(collision_pairs(E.p, E.b)))
