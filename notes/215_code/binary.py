"""Check the binary Phi_9 filter against joint point lifting. Run from repo root."""
from draft import Curve


def remainder(n):
    """Polynomial remainder over F_2 with bit i the coefficient of T^i."""
    divisor = (1 << 6) | (1 << 3) | 1
    while n.bit_length() >= divisor.bit_length():
        n ^= divisor << (n.bit_length() - divisor.bit_length())
    return n


def check():
    common = {}
    for bits in (160, 192, 224, 256):
        E = Curve.named(f'secp{bits}k1')
        G = E.generator().xy()
        x, y = E.mul((E.order+1)//2, G)
        assert E.add((x, y), (x, y)) == G
        assert (x**6+x**3+1) % E.p != 0
        base = x & ~15
        candidates = {i for i in range(16) if remainder(base+i) == 0}
        valid = {i for i in range(16) if pow((base+i)**3+E.b, (E.p-1)//2, E.p) == 1}
        print(bits, 'zeroed remainder', hex(remainder(base)), 'hits', sorted(candidates),
              'valid', sorted(valid))
        assert candidates == ({3} if bits >= 224 else set())
        if bits >= 224:
            assert x == base+3 and remainder(base) == 3
            common[bits] = (base, valid)
            byte_base = x & ~255
            binary = {i for i in range(256) if remainder(byte_base+i) == 0}
            assert binary == {0x2a, 0x63, 0xb8, 0xf1}
            lifts = {i for i in binary if pow((byte_base+i)**3+E.b, (E.p-1)//2, E.p) == 1}
            assert lifts == ({0x63, 0xb8} if bits == 224 else {0x63, 0xb8, 0xf1})
    assert common[224][0] == common[256][0]
    assert common[224][1] & common[256][1] == {3, 8, 10, 12, 15}


if __name__ == '__main__':
    check()
