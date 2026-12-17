"""Run python3 -m notes.220_code.paired. Requires gmpy2 and scipy."""
from collections import Counter
from importlib import import_module

from gmpy2 import jacobi, powmod
from scipy.stats import chi2_contingency

from draft import Curve

prev = import_module('notes.219_code.phases')
R, mul, power = prev.R, prev.mul, prev.power
width = prev.WIDTH
# T^9=1. Precompute remainders on 18-bit chunks by XOR linearity.
small = [R(i) for i in range(512)]
table = [small[i >> 9] ^ small[i & 511] for i in range(1 << 18)]


def reduce_bits(x):
    r = 0
    while x:
        r ^= table[x & 0x3ffff]
        x >>= 18
    return r


def readings(E, x, classes):
    p = E.p
    v = x * E.beta % p
    a, b = reduce_bits(v), reduce_bits((-v-x) % p)
    if not a or not b:
        return None
    c = classes[int(powmod(x, (p-1)//6, p))]
    r = mul(a, power(b, 62))
    # r^21 always has order dividing three, even when r^9 != 1.
    t = (1, 8, 9).index(power(r, 21))
    j = phase.get(r)
    assert (j is not None) == (power(a, 9) == power(b, 9))
    assert j is None or t == j % 3
    return c, t, j


phase = {power(2, j): j for j in range(9)}


def enumerate_pairs(prefix):
    curves = [Curve.named(f'secp{bits}k1') for bits in (224, 256)]
    classes = [{pow(-e.beta, i, e.p): i for i in range(6)} for e in curves]
    assert all(len(c) == 6 for c in classes)
    assert all(0 < prefix < prefix + 2**width < e.p for e in curves)
    counts = Counter()
    lifts = 0
    for high in range(prefix, prefix + 2**width, 64):
        x = high ^ reduce_bits(high)
        if not high % 65536:
            assert R(x) == 0
            for e in curves:
                for i in (1, 2):
                    v = x * pow(e.beta, i, e.p) % e.p
                    assert reduce_bits(v) == R(v)
        if not all(jacobi(x**3 + e.b, e.p) == 1 for e in curves):
            continue
        lifts += 1
        a, b = [readings(e, x, c) for e, c in zip(curves, classes)]
        if a is not None and b is not None:
            counts[a + b] += 1
    return lifts, counts


def compare(counts, left, right):
    def label(row, cols):
        return tuple(row[i] for i in cols)
    pairs = Counter()
    for row, n in counts.items():
        key = label(row, left), label(row, right)
        if all(t is not None for t in key[0]+key[1]):
            pairs[key] += n
    rows, cols = [sorted({k[i] for k in pairs}) for i in range(2)]
    data = [[pairs[r, c] for c in cols] for r in rows]
    stat, p, df, exp = chi2_contingency(data, correction=False)
    n = sum(pairs.values())
    print(left, right, len(rows), len(cols), n, 'min', min(map(min, data)),
          'min expected %.2f X2=%.3f df=%d p=%.4g V=%.5f' %
          (exp.min(), stat, df, p, (stat/n/min(len(rows)-1, len(cols)-1))**0.5))
    if left == (1,) and right == (4,):
        print(data)


def main():
    E = Curve.named('secp256k1')
    h = E.mul((E.order+1)//2, E.generator().xy())[0]
    for prefix in (h >> width << width, ((h >> width) + 1) << width):
        lifts, counts = enumerate_pairs(prefix)
        print(hex(prefix), 2**(width-6), lifts, sum(counts.values()))
        for left, right in [((0,3),(1,4)), ((0,),(3,)), ((1,),(4,)),
                            ((0,3),(2,)), ((0,3),(5,)), ((2,),(5,))]:
            compare(counts, left, right)


if __name__ == '__main__':
    main()
