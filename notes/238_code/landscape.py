"""Enumerate the two fixed toy pairs. Run python3 -m notes.238_code.landscape."""
from collections import Counter
from draft import Eis, EisensteinCover, SeededWalk


def readings(point, field, *, extension=None):
    """Quadratic x character, extension character of x+j, and y."""
    if point is None:
        return ['O'] * 3
    x, y = point
    delta, order = extension or {7: (3, 4), 13: (2, 7), 79: (7, 5), 97: (7, 7)}[field]
    assert pow(delta, (field-1)//2, field) == field-1
    assert (field+1) % order == 0
    # (x+j) ^ ((field^2-1)/order), by repeated multiplication in the toy field
    a, b = 1, 0
    for _ in range((field**2-1)//order):
        a, b = (a*x + delta*b) % field, (a + b*x) % field
    assert (a*a-delta*b*b) % field == 1
    return [pow(x, (field-1)//2, field), f'{a},{b}', y]


def fixtures():
    yield 7, 13, EisensteinCover.from_primes(13, 7).swapped()
    yield 79, 97, SeededWalk(3).cover


def columns():
    for p, q, cover in fixtures():
        assert cover.modulus == p*q
        yield [[readings(cover.points(Eis(i))[side], field) for i in range(order)]
               for side, field, order in [(0, p, q), (1, q, p)]]


def summarize(rows, mask):
    groups = Counter()
    target = None
    for k, row in enumerate(rows):
        key = tuple(v for i, v in enumerate(row) if mask >> i & 1)
        groups[key] += 1
        if k == 14:
            target = key
    sizes = Counter(groups.values())
    assert sum(n*c for n, c in sizes.items()) == len(rows)
    return groups[target], dict(sorted(sizes.items()))


if __name__ == '__main__':
    for A, B in columns():
        p, q = len(B), len(A)
        rows = [A[k % q] + B[k % p] for k in range(p*q)]
        print('p q mask(A− A+ Ay B− B+ By) size_at_14 {size: number_of_classes}')
        for mask in range(64):
            print(p, q, f'{mask:06b}'[::-1], *summarize(rows, mask))
