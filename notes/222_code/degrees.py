"""Run python3 -m notes.222_code.degrees from the repository root."""
from importlib import import_module
from draft import Curve

binary = import_module('notes.216_code.bridge')


def orbit(r, m, j):
    seen = []
    while j not in seen:
        seen.append(j)
        j = r*j % m
    assert j == seen[0]
    return seen


def degrees(r):
    return tuple(len(orbit(r, m, 1)) for m in (7, 9, 63))


def check():
    assert degrees(2) == (3, 6, 6)
    for bits in (160, 192, 224, 256):
        E = Curve.named(f'secp{bits}k1')
        for name, r in [('p', E.p), ('q', E.order)]:
            print(bits, name, r % 9, degrees(r))
            assert r % 3 == 1
            if r % 9 != 1:
                for j in (1, 2, 4, 5, 7, 8):
                    roots = orbit(r, 9, j)
                    assert set(roots) == {j, (j+3) % 9, (j+6) % 9}
                    assert sum(roots) % 9 == 3*j % 9
    fibres = {}
    for j in range(9):
        z = binary.power(2, j)
        tr = z ^ binary.power(z, 8)
        assert binary.power(tr, 8) == tr
        assert binary.power(z, 21) == binary.power(8, j % 3)
        fibres.setdefault((tr, j % 3), []).append(j)
    assert [v for v in fibres.values() if len(v) > 1] == [[3, 6]]
    print('trace and cubic collisions:', [v for v in fibres.values() if len(v)>1])


if __name__ == '__main__':
    check()
