"""Run python3 -m notes.223_code.frame. Target roots use exponents modulo nine."""
from importlib import import_module
from draft import Curve

power = import_module("notes.216_code.bridge").power


def trace(j):
    return power(2, j % 9) ^ power(2, -j % 9)


def check():
    frames = {a for a in range(9) if 3*a % 9 == 3}
    assert frames == {1, 4, 7}
    for j in range(9):
        images = {a*j % 9 for a in frames}
        assert len(images) == (3 if j % 3 else 1)
        # Given a fixed target zeta^j, try all possible binary preimages.
        labels = {trace(pow(a, -1, 9)*j) for a in frames}
        assert len(labels) == len(images)
        assert len({a*j % 3 for a in frames}) == 1
    assert {j for j in range(9) if trace(j) == trace(4)} == {4, 5}
    for bits in (160, 192, 224, 256):
        E = Curve.named(f'secp{bits}k1')
        for field, r in [('coordinate', E.p), ('scalar', E.order)]:
            assert r % 3 == 1
            orbit = {pow(r, i, 9) for i in range(3)}
            assert orbit == ({1} if r % 9 == 1 else frames)
            print(bits, field, 'Frobenius orbit of 1:', sorted(orbit))
    # One shared frame acts diagonally. Enumerate all ordered phase pairs.
    for i in range(9):
        for j in range(9):
            pairs = {(a*i % 9, a*j % 9) for a in frames}
            assert len(pairs) == (3 if i % 3 or j % 3 else 1)


if __name__ == '__main__':
    check()
