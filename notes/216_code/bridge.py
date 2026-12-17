"""Run python3 -Werror -m notes.216_code.bridge from the repository root."""
from importlib import import_module

from draft import Curve

remainder = import_module("notes.215_code.binary").remainder


def multiply(x, y):
    out = 0
    while y:
        if y & 1:
            out ^= x
        x <<= 1
        y >>= 1
    return remainder(out)


def power(x, n):
    out = 1
    for _ in range(n):
        out = multiply(out, x)
    return out


def check():
    assert power(2, 9) == 1 and power(2, 3) != 1
    seen = set()
    for z in range(1, 64):
        a, b = power(z, 9), power(z, 56)  # z^(1-8) modulo order 63
        assert power(a, 7) == power(b, 9) == 1
        assert multiply(power(a, 4), power(b, 5)) == z
        seen.add((a, b))
    assert len(seen) == 63
    for bits in (224, 256):
        E = Curve.named(f"secp{bits}k1")
        H = E.mul((E.order+1)//2, E.generator().xy())
        x = H[0]
        assert remainder(x) == remainder(73) == 0
        assert pow(73**3+E.b, (E.p-1)//2, E.p) == 1
        residues = []
        for a in (x, 73):
            residues.append([remainder(a*pow(E.beta, i, E.p) % E.p) for i in (0, 1, 2)])
        assert not set(residues[0][1:]) & set(residues[1][1:])
        _, a, b = residues[0]
        assert a and b
        ratio = multiply(a, power(b, 62))
        order = next(i for i in range(1, 64) if power(ratio, i) == 1)
        assert order == {224: 21, 256: 9}[bits]
        assert (power(a, 9) == power(b, 9)) == (bits == 256)
        if bits == 256:
            assert {a, b} == {0x13, 0x28} and multiply(0x28, 1 << 4) == 0x13
            # Same sextic class and norm collision, different cubic character.
            u = 7099
            assert pow(u**3 + E.b, (E.p-1)//2, E.p) == 1
            assert remainder(u) == 0
            assert pow(u, (E.p-1)//6, E.p) == pow(x, (E.p-1)//6, E.p)
            c, d = [remainder(u*pow(E.beta, i, E.p) % E.p) for i in (1, 2)]
            assert (c, d) == (0x3c, 0x23)
            other = multiply(c, power(d, 62))
            assert other == 8 and power(other, 3) == 1
            assert power(other, 21) == 1 and power(ratio, 21) == 8
        print(bits, 'ratio order', order)
        print(bits, 'H and x=73', [[hex(v) for v in row] for row in residues])


if __name__ == '__main__':
    check()
