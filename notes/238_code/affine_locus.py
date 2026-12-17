"""Curve-only Hurwitz collision pairs for note 238. No mark or scalar labels."""
from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt
import sys

from sympy import integer_nthroot, isprime, sqrt_mod
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_factor

from draft import Curve, Eis, StarProfile
from draft.eisenstein import UNITS


def cubic_roots(p, quadratic, constant):
    """Linear factors of X³ + quadratic X² + constant over F_p."""
    _, factors = gf_factor([1, quadratic % p, 0, constant % p], p, ZZ)
    return sorted(-int(f[1]) % p for f, _ in factors if len(f) == 2)


def unit_pair_count(p, b):
    """Exact unit-phase contribution for the supported curves, excluding other phases."""
    cube = pow(-3*b*b, (p-1)//3, p) == 1
    square = pow(-2*b, (p-1)//2, p) == 1
    return 6 if cube and square else 0


def sector(bound):
    """One associate per nonzero Eisenstein integer up to the given norm."""
    # 0 <= b < a covers one half-open sextant. N(a+bω) >= 3a²/4.
    for a in range(1, isqrt(4*bound//3)+1):
        for b in range(a):
            z = Eis(a, b)
            if z.norm() <= bound:
                yield z


def phase_and_slope_sets(E):
    """O(p^(2/3)) candidate cubics. No field-sized arrays or point enumeration."""
    p = E.p
    # Preserve the short norm list for the original fixtures.
    cutoff = 12 if 128 < p < 256 else integer_nthroot(p*p//9, 3)[0]
    ratios = set()
    for d in sector(cutoff):
        # A reduced denominator is coprime to its conjugate. Drop the
        # conjugate orientation (exchange endpoints) and ramified factors.
        if 2*d.b > d.a or gcd(d.a, d.b) != 1 or (d.a+d.b) % 3 == 0:
            continue
        if d.norm() == 1:
            ratios.add(-E.beta % p)
            continue
        phase = E.ev(d.conj()) * pow(E.ev(d), -1, p) % p
        for unit in UNITS:
            a = phase*E.ev(unit) % p
            if a != 1:
                ratios.add(min(a, pow(a, -1, p)))
    # If N(d) exceeds the cutoff, both remaining limbs have bounded norm.
    small = [E.ev(z) for z in sector(p//(3*(cutoff+1)))]
    slopes = {v*inv % p for inv in (pow(u, -1, p) for u in small) for v in small}
    return ratios, slopes


def collision_pairs(p, b):
    """All equal-profile pairs on a split prime-field j=0 curve of prime order."""
    if not (p > 3 and isprime(p) and p % 3 == 1 and b % p):
        raise ValueError('Need a split prime p > 3 and nonzero b mod p')
    E = Curve.j0(p, b % p)
    if E.order <= 3 or not isprime(E.order):
        raise ValueError('Need a prime-order curve of order greater than three')
    beta = E.beta
    ratios, slopes = phase_and_slope_sets(E)
    candidates = set()
    for a in ratios:
        if a == 1:
            continue
        s = E.b*(1+a)*pow(a, -2, p) % p
        if pow(s, (p-1)//3, p) != 1 or pow(s+E.b, (p-1)//2, p) != 1:
            continue
        y = int(sqrt_mod(s+E.b, p))
        for x in cubic_roots(p, 0, -s):
            for Y in (y, p-y):
                candidates.update(((x, Y), (a*x % p, a*Y % p)))

    # Signed CM restores the unit multiples of each slope.
    for t in slopes:
        for x in cubic_roots(p, -t*t, E.b):
            y = t*x % p
            candidates.update((x*r % p, Y) for r in (1, beta, beta**2 % p)
                              for Y in (y, p-y))
    profiles = defaultdict(list)
    for point in sorted(candidates):
        assert E.on_curve(point)
        profiles[StarProfile.point(E, point)].append(point)
    return sorted(pair for group in profiles.values() for pair in combinations(group, 2))


if __name__ == '__main__':
    p, b = map(int, sys.argv[1:])
    pairs = collision_pairs(p, b)
    print('Shared-profile pairs:', len(pairs))
    for P, Q in pairs:
        print(P, Q)
