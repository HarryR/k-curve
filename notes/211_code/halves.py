"""Local reconstruction hypotheses for the four k1 marks. See note 211."""
from sympy import sqrt_mod
from draft import Curve

# Fitted high parts, in units of 2**156. These are inputs to both tests.
PREFIX = {"secp160k1": 0x4, "secp192k1": 0x554123B7,
          "secp224k1": 0x3B7, "secp256k1": 0x3B7}
BLOCK = 0x8CE563F89A0ED9414F5AA28AD0D96D6795F9C


def even_y(E, x):
    small = sqrt_mod((x**3 + E.b) % E.p, E.p)
    if small is None:
        return None
    return small if small % 2 == 0 else E.p-small


def interval(E, x, require_upper):
    # Previous accepted candidate excludes every start at or before it.
    for u in range(x-1, x-1-(x % 256), -1):
        y = even_y(E, u)
        if y is not None and (not require_upper or 2*y > E.p):
            return u % 256 + 1, x % 256
    return 0, x % 256


def check():
    starts = [set(range(256)), set(range(256))]
    curves = {name: Curve.named(name) for name in PREFIX}
    for name, E in curves.items():
        G = E.generator().xy()
        x, y = E.mul((E.order+1)//2, G)
        assert E.add((x, y), (x, y)) == G
        assert x >> 8 == (PREFIX[name] << 148) + BLOCK
        assert y == even_y(E, x) and 2*y > E.p
        ranges = [interval(E, x, flag) for flag in (False, True)]
        for candidates, (lo, hi) in zip(starts, ranges):
            candidates.intersection_update(range(lo, hi+1))
        print(name, 'half x', hex(x), 'start intervals',
              [(hex(lo), hex(hi)) for lo, hi in ranges])
    assert starts == [set(), {0x62}]

    for name, E in curves.items():
        base = (PREFIX[name] << 156) + (BLOCK << 8)
        same_prefix = [F for key, F in curves.items() if PREFIX[name] == PREFIX[key]]
        # Two different rules, each starting at the fitted byte.
        for joint in (False, True):
            for byte in range(0x62, 256):
                x = base + byte
                y = even_y(E, x)
                if y is None:
                    continue
                if joint:
                    if not all(even_y(F, x) is not None for F in same_prefix):
                        continue
                elif 2*y <= E.p:
                    continue
                assert E.add((x, y), (x, y)) == E.generator().xy()
                break
            else:
                raise AssertionError('no admissible candidate')


if __name__ == '__main__':
    check()
