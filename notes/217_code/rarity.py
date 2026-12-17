"""Exact counting bounds for note 217. Run python3 -m notes.217_code.rarity."""
from fractions import Fraction
from importlib import import_module
from math import log2, prod

from sympy import isprime
from draft import Curve, j0_order

remainder = import_module("notes.215_code.binary").remainder


def report(label, bound, bits):
    # Only the display uses a floating-point approximation.
    assert Fraction(1, 2**(bits+1)) < bound < Fraction(1, 2**bits)
    print(label, 'upper bound ~ 2^(%.4f), strictly below 2^(-%d)' %
          (log2(bound), bits))


def check():
    widths = (160, 192, 224, 256)
    curves = [Curve.named(f'secp{n}k1') for n in widths]
    sizes, xs = [], []
    for E, width in zip(curves, widths):
        assert E.p.bit_length() == width
        assert isprime(E.p) and isprime(E.order) and j0_order(E.p, E.b) == E.order
        G = E.generator().xy()
        H = E.mul((E.order+1)//2, G)
        assert E.on_curve(H) and E.add(H, H) == G
        xs.append(H[0])
        sizes.append((E.order-1)//2)
    assert xs[-2] == xs[-1] and xs[-1].bit_length() == 166
    assert len({(x >> 4) % 2**152 for x in xs}) == 1
    assert len({(x >> 3) % 2**153 for x in xs}) == 1

    # Each fixed nonzero scalar times a uniform generator stays uniform.
    trials = 2 * 3 * 4000
    small = Fraction(2**166, sizes[-1])
    report('256: small half', small, 88)
    report('256: small after scan', trials*small, 74)
    report('224/256: equal and small', small / sizes[-2], 312)

    # Condition on the first curve. Its block is free, not prescribed.
    w = 152
    fixed = prod(Fraction(2**(n-w), m) for n, m in zip(widths[1:], sizes[1:]))
    windows = prod(n-w+1 for n in widths)
    assert windows == 2828385
    report('four: fixed windows', fixed, 452)
    report('four: all windows', fixed*windows, 431)
    report('four: all windows and scans', fixed*windows*trials**4, 373)

    base = xs[-1] & ~15
    valid = [{i for i in range(16) if pow((base+i)**3+E.b, (E.p-1)//2, E.p) == 1}
             for E in curves[-2:]]
    joint = set.intersection(*valid)
    hits = {i for i in joint if remainder(base+i) == 0}
    assert joint == {3, 8, 10, 12, 15} and hits == {3}
    print('binary hit given uniform common lift:', Fraction(len(hits), len(joint)))


if __name__ == '__main__':
    check()
