"""Run python3 -m notes.221_code.tape to compare coding rates for note 220."""
from importlib import import_module
from math import log2
from collections import Counter

paired = import_module('notes.220_code.paired')


def histogram(prefix):
    _, counts = paired.enumerate_pairs(prefix)
    table = Counter()
    for (c, t, _, d, u, _), n in counts.items():
        table[6*c+d, 3*t+u] += n
    assert len(table) == 36*9
    return table


def cost(train, test, conditional):
    # Ideal code length with a frozen model, excluding model storage.
    counts, totals = Counter(), Counter()
    for (c, t), n in train.items():
        row = c if conditional else 0
        counts[row, t] += n
        totals[row] += n
    return sum(n * log2(totals[c if conditional else 0] /
                        counts[c if conditional else 0, t])
               for (c, t), n in test.items())


def main():
    E = paired.Curve.named('secp256k1')
    h = E.mul((E.order+1)//2, E.generator().xy())[0]
    prefix = h >> paired.width << paired.width
    first = histogram(prefix)
    for data in (first, histogram(prefix + 2**paired.width)):
        n = sum(data.values())
        print('rows', n, 'uniform bits', n*log2(9), 'packed bytes', (pow(9,n).bit_length()+7)//8)
        for conditional in (False, True):
            bits = cost(first, data, conditional)
            print('conditional', conditional, 'bits', bits, 'bits/entry', bits/n)


if __name__ == '__main__':
    main()
