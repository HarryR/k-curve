"""Toy witness characters and their unramified lifts. No scalar labels."""
from sympy import n_order

from draft import EisensteinCover, ToyPairing
from draft.cm_transfer import CMTransfer
from draft.extension import _poly_mulmod
from .matched import PAIRS
from .transfer_laws import subtract


def check(p, q):
    cover = EisensteinCover.from_primes(p, q)
    E, F = cover.pair.curve, cover.pair.companion
    A, B = cover.marks
    codec = CMTransfer(cover.pair)
    toy = ToyPairing(F, p)
    field = toy.EC.F
    k = toy.k
    assert k == n_order(q, p)

    def character(P):
        return toy.pair(toy.EC.embed(P), toy.G2)

    assert character(B) != field.one()
    # Integer polynomial arithmetic modulo q^3, not finite-field arithmetic.
    modulus = q**3
    one = [1] + [0]*(k-1)

    def mul(x, y):
        return _poly_mulmod(x, y, field.mod, modulus)

    def power(x, n):
        result = one
        while n:
            if n & 1:
                result = mul(result, x)
            x = mul(x, x)
            n //= 2
        return result

    def lift(z):
        # The residue field has size q^k. Two iterations suffice modulo q^3.
        value = power(list(z.c), (q**k)**2)
        assert field(value) == z and power(value, p) == one
        return value

    X = E.add(A, E.phi(A))
    M = codec.encode(A)[0]
    Y = codec.encode(X)[0]
    Z = field.one()
    lifted = one
    for a, b in [(2, 0), (1, 1), (1, -1), (2, 1), (3, -2)]:
        U = codec.encode(X)[0]
        X = E.add(E.mul(a, X), E.mul(b, A))
        V = codec.encode(X)[0]
        Y = F.add(F.mul(a, Y), F.mul(b, M))
        d = subtract(F, V, F.add(F.mul(a, U), F.mul(b, M)))
        W = subtract(F, V, Y)
        D = character(d)
        Z = Z**a * D
        assert Z == character(W) and Z*character(Y) == character(V)
        lifted = mul(power(lifted, a), lift(D))
        assert lifted == lift(Z)
    print((p, q), 'degree', k, 'five updates verified through modulus', modulus)


if __name__ == '__main__':
    for fields in [(211, 199), (241, 211)]:
        check(*fields)
    for name, (p, q) in PAIRS.items():
        print(name, 'source and companion degrees', n_order(p, q), n_order(q, p))
