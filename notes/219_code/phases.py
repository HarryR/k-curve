"""Run python3 -m notes.219_code.phases from the repository root."""
from importlib import import_module
from itertools import product

from draft import Curve

binary = import_module("notes.216_code.bridge")
R, mul, power = binary.remainder, binary.multiply, binary.power
T = 2
B = 0x28
WIDTH = 25


def witnesses(E, prefix, other, phases):
    p, beta = E.p, E.beta
    assert pow(beta, 3, p) == 1 and beta != 1 and (p-1) % 6 == 0
    assert 0 < prefix < prefix + 2**WIDTH <= p and prefix % 2**WIDTH == 0
    classes = {s * pow(beta, i, p) % p for s in (-1, 1) for i in range(3)}
    needed = set(product(classes, range(64)))
    found = {}
    joint = {}
    targets = set(product(classes, phases))
    # Each high part admits exactly one six-bit suffix with R(x)=0.
    for high in range(prefix, prefix + 2**WIDTH, 64):
        x = high ^ R(high)
        v = x * beta % p
        w = (-x-v) % p
        if R(w) != B:
            continue
        a = R(v)
        key = pow(x, (p-1)//6, p), a
        if (key in needed or key in targets) and pow(x**3 + E.b, (p-1)//2, p) == 1:
            if key in needed:
                found[key] = x
                needed.remove(key)
            if key in targets and pow(x**3 + other.b, (other.p-1)//2, other.p) == 1:
                joint[key] = x
                targets.remove(key)
            if not needed and not targets:
                break
    assert not needed, len(needed)
    assert not targets, len(targets)
    # Verify each certificate with both rotations evaluated directly.
    for (chi, a), x in [*found.items(), *joint.items()]:
        assert x >> WIDTH == prefix >> WIDTH
        assert pow(x, (p-1)//6, p) == chi
        assert pow(x**3 + E.b, (p-1)//2, p) == 1
        assert [R(x * pow(beta, i, p) % p) for i in range(3)] == [0, a, B]
    assert all(x < other.p and pow(x**3 + other.b, (other.p-1)//2, other.p) == 1
               for x in joint.values())
    return found, joint


def check():
    E = Curve.named('secp256k1')
    h = E.mul((E.order+1)//2, E.generator().xy())[0]
    prefix = h >> WIDTH << WIDTH
    phases = [mul(B, power(T, j)) for j in range(9)]
    assert len(set(phases)) == 9 and all(power(a, 9) == power(B, 9) for a in phases)
    for bits in (224, 256):
        E = Curve.named(f'secp{bits}k1')
        p = E.p
        assert E.mul((E.order+1)//2, E.generator().xy())[0] == h
        assert pow(E.beta, (p-1)//6, p) == (1 if bits == 224 else E.beta)
        other = Curve.named(f"secp{480-bits}k1")
        found, joint = witnesses(E, prefix, other, phases)
        print(bits, len(joint), "joint lifts")
        c = pow(h, (p-1)//6, p)
        print(bits, len(found), 'certificates, suffixes in phase order for chi(h)')
        print(' '.join(f'{found[c, a]-prefix:06x}' for a in phases))


if __name__ == '__main__':
    check()
