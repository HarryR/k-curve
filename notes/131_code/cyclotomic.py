"""Test the ninth cyclotomic polynomial on the k1 grids and as an Eisenstein seed."""
from collections import Counter
from math import gcd, prod

from sympy import isprime, sqrt_mod

from draft import Curve, EisensteinCover, K1Phase, W, frobenius_from_orders
from draft.k1_phase import FACTORS


def phi9(x):
    return x**6 + x**3 + 1


def seed_pair(x):
    """Take pi=x^3-omega^2. The two norms need separate primality tests."""
    pi = x**3-W**2
    return pi, pi.norm(), (pi-1).norm()


def field_index(x, p, factors):
    """Index of <Phi_9(x)^6> in the sixth powers modulo p."""
    y = pow(phi9(x), 6, p)
    assert y
    d = m = (p-1)//6
    for r in factors:
        if d % r == 0 and pow(y, d//r, p) == 1:
            d //= r
    assert pow(y, d, p) == 1
    assert all(pow(y, d//r, p) != 1 for r in set(factors) if d % r == 0)
    return m//d


def named():
    for name, (_, factors) in FACTORS.items():
        phase = K1Phase(name)
        E = phase.curve
        p, q = E.p, E.order
        m = (p-1)//6
        assert prod(factors) == p-1
        assert (phase.walk.lifts == m) == (name in ("secp192k1", "secp256k1"))
        assert m % 7 == 0 and {phi9(i) % 7 for i in range(7)} == {1, 3}
        if phase.walk.lifts == m:
            # A prime divisor of Phi_9(x) equals 3 or is 1 mod 9.
            assert m % 3 and all(r % 9 != 1 for r in factors if m % r == 0)
            assert p % 9 != 1 and q % 9 != 1
        print(name, "p,q mod 9", p % 9, q % 9, "visits divisor", (p-1)//phase.walk.lifts)


def short_coordinate():
    E = Curve.named("secp256k1")
    p, q = E.p, E.order
    m = (p-1)//6
    factors = FACTORS[E.name][1]
    G = E.generator().xy()
    half = E.mul((q+1)//2, G)
    assert E.add(half, half) == G
    s = half[0]
    other = Curve.named("secp224k1")
    assert s == other.mul((other.order+1)//2, other.generator().xy())[0]
    assert 256-s.bit_length() == 90 and s % 2 == 1
    assert s << 90 < p and (s << 90) % (1 << 91) == 1 << 90
    indices = {}
    for shift in range(91):
        x = s << shift
        if pow(x**3+7, (p-1)//2, p) != 1:
            continue
        assert gcd(phi9(x), m) == 1
        assert gcd(phi9(x), p*q) == 1
        assert phi9(E.beta*x % p) % p == phi9(x) % p
        indices[shift] = field_index(x, p, factors)
    assert indices[0] == 7 and indices[90] == 1
    assert Counter(indices.values()) == {1: 38, 7: 6}
    assert pow(s, m, p) == pow(s << 90, m, p)
    print("half G x", hex(s), "indices for shifts 0 and 90", indices[0], indices[90])
    print("valid shifts by index", dict(Counter(indices.values())))


def constructed(x, bits, companion_b):
    pi, p, q = seed_pair(x)
    u = x**3
    assert p == phi9(x) and q == phi9(-x)
    assert isprime(p) and isprime(q) and p.bit_length() == q.bit_length() == bits
    assert p % 9 == q % 9 == 1 and pow(x, 9, p) == 1 and pow(x, 3, p) != 1
    assert pow(x, 9, q) == q-1 and pow(x, 3, q) != q-1
    assert frobenius_from_orders(p, q) == pi and p-q == 2*u
    assert gcd(p-1, q-1) == u*gcd(u+1, u-1)
    # The coordinate x itself must lift on the specified model.
    y = int(sqrt_mod(u+7, p))
    E = Curve.j0(p, 7)
    assert E.order == q and E.on_curve((x, y)) and E.mul(q, (x, y)) is None
    assert (p+2*E.glv_lambda()) % q == 0 and (q+2*E.beta**2) % p == 0
    cover = EisensteinCover.from_pi(pi, constants=(7, companion_b))
    assert cover.pair.companion.order == p
    print(bits, "bits, x =", x, "trailing zeros", (x & -x).bit_length()-1,
          "shared divisor", gcd(p-1, q-1))


if __name__ == "__main__":
    named()
    short_coordinate()
    constructed(6300000031824, 256, 3125)
    constructed(742995 << 90, 658, 13)
