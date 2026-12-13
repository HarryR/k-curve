"""Public CM constants and lattice reductions. Run python3 -m notes.108_code.scale."""
from decimal import Decimal, localcontext
from math import gcd, lcm, prod

from sympy import isprime

from draft import Curve, Eis

# Prime factors of p-1 and N-1, repeated according to multiplicity.
FIELD = (2, 3, 7, 13441, 205115282021455665897114700593932402728804164701536103180137503955397371)
GROUP = (2,)*6 + (3, 149, 631, 107361793816595537, 174723607534414371449,
                  341948486974166000522343609283189)


def order(h, modulus, factors):
    assert prod(factors) == modulus-1 and all(isprime(q) for q in set(factors))
    d = modulus-1
    for q in factors:
        if pow(h, d//q, modulus) == 1:
            d //= q
    assert pow(h, d, modulus) == 1
    assert all(pow(h, d//q, modulus) != 1 for q in set(factors) if d % q == 0)
    return d


def periods(E, H):
    p, n = E.p, E.order
    beta, lam = E.beta, E.glv_lambda()
    assert pow(beta, 2, p) == 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
    assert pow(lam, 2, n) == 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
    G = E.generator().xy()
    for k in (1, 2):
        b, L = pow(beta, k, p), pow(lam, k, n)
        h, s = (H.a+H.b*b) % p, (H.a+H.b*L) % n
        # Use the same choice of cubic root on both sides.
        phiG = (b*G[0] % p, G[1])
        assert phiG == E.mul(L, G)
        assert E.add(E.mul(6, G), E.mul(3, phiG)) == E.mul(s, G)
        assert s*s % n != 2
        a, d = order(h, p, FIELD), order(s, n, GROUP)
        assert a == k*((p-1)//2) and d == n-1
        assert gcd(a, d) == 3*k and lcm(a, d) == (p-1)*(n-1)//6
        print("toolkit" if k == 1 else "conjugate")
        print(f"  tangent 0x{h:064X}  order {a}")
        print(f"  point   0x{s:064X}  order {d}")
        print("  gcd", gcd(a, d), "lifts per point", a//gcd(a, d))
        print("  joint period", lcm(a, d), "bits", lcm(a, d).bit_length())


def boundaries(E, H):
    pi, alpha = E.pi, E.pi-1
    assert pi.norm() == E.p and alpha.norm() == E.order
    assert H.norm() == 27 and (H**2-2).norm() == 679
    print("pi", pi, "pi-1", alpha)
    # All boundary decisions use integers. Decimal values are only for display.
    with localcontext() as ctx:
        ctx.prec = 30
        for m in (E.p, E.order):
            print("length ratio", (Decimal(27)/m).sqrt(), "crossover", Decimal(m).ln()/Decimal(27).ln())
            assert 4*27**53 < m < 27**54
    assert H**54 == Eis(-3**81) and H**108 == Eis(3**162)
    assert 3*27**108 > 4*E.p*E.order
    for j in range(109):
        z = H**j
        a, b = z.round_div(pi), z.round_div(alpha)
        r, s = z-a*pi, z-b*alpha
        # A strict nearest-cell check against all six neighbours.
        for v, modulus in ((r, pi), (s, alpha)):
            u = modulus
            for _ in range(6):
                assert v.norm() < (v-u).norm()
                u *= Eis(1, 1)
        if j < 54:
            assert a == b == Eis(0)
        if j == 54:
            assert a == b == Eis(0, 1)
        if j < 108:
            assert a == b and s-r == a
        else:
            assert a-b == Eis(1, 2)
        if j in (54, 108):
            print("j", j, "quotients", a, b, "remainders", r, s)


if __name__ == "__main__":
    curve, element = Curve.named("secp256k1"), Eis(6, 3)
    boundaries(curve, element)
    periods(curve, element)
