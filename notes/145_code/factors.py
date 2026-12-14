"""Factor tests for the calibrated nearest transfer. Only supplied scalar labels.

Run python3 -Werror -m notes.145_code.factors from the repository root.
"""
from math import gcd, lcm, prod

from sympy import factorint, isprime, n_order

from draft import Eis, EisensteinCover, K1Phase, SeededWalk
from draft.eisenstein import UNITS
from draft.k1_phase import FACTORS


def toy(cover):
    E = cover.pair.curve
    h = cover.scalar_tick(*cover.labels(Eis(6, 3)))
    factors = [tuple(int(r) for r, e in factorint(n-1).items() for _ in range(e))
               for n in (E.order, E.p)]
    return E, cover.marks[0], int(n_order(h, cover.modulus)), factors


def check(name, E, G, period, factors):
    p, q = E.p, E.order
    fp_outer, fp_inner = factors
    for n, primes in ((q, fp_outer), (p, fp_inner)):
        assert prod(primes) == n-1 and all(isprime(r) for r in set(primes))
    g, exponent = gcd(q-1, p-1), lcm(q-1, p-1)
    assert g*exponent == (q-1)*(p-1) and exponent % period == 0
    assert q < 3*p  # a nonzero centered outer address cannot vanish modulo pi
    rho = E.annihilator()
    m = (q-1)//6
    inputs = sorted(r for r in set(fp_outer) if m % r == 0)
    outputs = sorted(set(fp_inner))

    def nearest(k):
        return E.ev(Eis(k % q) % rho)

    def tangent(P):
        x, y = P
        return -2*y*pow(x, -2, p) % p

    def correction(k):
        # Note 144, computed from a known calibration sample.
        scale = tangent(E.mul(k % q, G))
        return nearest(k)*tangent(G)*pow(scale, -1, p) % p

    assert all(correction(E.scalar_ev(u)) == 1 for u in UNITS)

    def witness(f, w, samples):
        """Each output prime must detect at least one nonidentity defect."""
        missing = set(outputs)
        base = f(w)
        for k in samples:
            delta = f(w*k)*pow(base*f(k), -1, p) % p
            assert delta
            missing = {s for s in missing if pow(delta, (p-1)//s, p) == 1}
            if not missing:
                return k
        raise AssertionError((name, w, missing))

    # Check the nearest label itself on either side of the first cell crossing.
    boundary = q//max((rho*u).trace() for u in UNITS)+1
    start = (boundary+1)//2
    last = witness(nearest, 2, range(start, start+4))

    # A representative of the unique order-r subgroup in the quotient by mu_6.
    # w^(6r)=1 and w^6!=1 certify its order there even for r=2 or 3.
    limits = []
    for r in inputs:
        b = next(b for b in (2, 3, 5) if pow(b, (q-1)//r, q) != 1)
        w = pow(b, m//r, q)
        assert pow(w, 6*r, q) == 1 and pow(w, 6, q) != 1
        limits.append(witness(correction, w, range(2, 6)))

    if q == 97:
        assert (correction(2), correction(4)) == (52, 7)
        assert correction(4)*pow(correction(2), -2, p) % p == 75
        assert n_order(75, p) == 78

    print(name, 'gcd', g, 'exponent / H period', exponent//period,
          'largest prime bits (outer, inner)', max(fp_outer).bit_length(), max(fp_inner).bit_length())
    print('  nearest: last offset', last-start, 'calibration:',
          len(inputs), 'x', len(outputs), 'prime pairs, final k per input', limits)


if __name__ == '__main__':
    check('97/79', *toy(SeededWalk(3).cover))
    check('1447/1483', *toy(EisensteinCover.from_primes(1483, 1447)))
    for curve_name in FACTORS:
        phase = K1Phase(curve_name)
        check(curve_name, phase.curve, phase.walk.start, phase.walk.period, FACTORS[curve_name])
