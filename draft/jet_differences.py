"""Finite differences on a supplied affine Eisenstein walk (note 175)."""
from math import inf

from .eisenstein import Eis, ONE, ZERO


def _valuation(x, prime):
    if x == ZERO:
        return inf
    v = 0
    while prime.divides(x):
        x = x / prime
        v += 1
    return v


def _power_minus_one(a, stride, prime):
    """Valuation of a**stride-1 without building that full power."""
    if a.norm() == 1 and a**(stride % 6) == ONE:
        return inf
    if stride == 1:
        return _valuation(a-1, prime)
    # Once the result differs from one, its valuation is exact.
    h = 1
    while True:
        remainder = pow(a, stride, prime**h)-1
        if remainder != ZERO:
            return _valuation(remainder, prime)
        h *= 2


def difference_levels(cover, linear: Eis, offset: Eis, start: Eis, order: int,
                      *, index=0, stride=1):
    """First visible levels (outer, inner) of Δ_stride^order z_index.

    The recurrence is z -> linear*z + offset. Supply exact Eisenstein
    commands and start, not their centered remainders. inf means exact zero.
    """
    if order < 1 or index < 0 or stride < 1:
        raise ValueError("positive order and stride, nonnegative index required")
    a = linear
    velocity = (a-1)*start + offset

    def first(prime):
        v = _valuation(velocity, prime)
        if index:
            v += index*_valuation(a, prime)
        if v == inf:
            return inf
        if a == ONE:
            return 1+v+_valuation(Eis(stride), prime) if order == 1 else inf
        jump = _power_minus_one(a, stride, prime)
        return 1+v+order*jump-_valuation(a-1, prime)

    return first(cover.rho), first(cover.pi)


def jet_differences(jets, samples):
    """Forward-difference triangle on actual jets, using the elliptic group law."""
    row = tuple(samples)
    while row:
        yield row
        row = tuple(jets.add(b, jets.act(-ONE, a)) for a,b in zip(row, row[1:]))


def observed_multiplier(jets, first, middle, last):
    """Possible local linear parts from three consecutive marked addresses.

    Return two (residue, modulus) constraints. A modulus of 1 imposes
    no restriction. None means the triple cannot fit any affine update.
    """
    from math import gcd

    labels = [jets.labels(jets.address(X)) for X in (first, middle, last)]
    result = []
    for n, (x,y,z) in zip((jets.inner.kernel_order, jets.outer.kernel_order), zip(*labels)):
        g = gcd(y-x, n)
        if (z-y) % g:
            return None
        modulus = n//g
        residue = 0 if modulus == 1 else ((z-y)//g)*pow((y-x)//g, -1, modulus) % modulus
        result.append((residue, modulus))
    return tuple(result)
