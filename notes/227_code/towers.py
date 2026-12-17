"""Run python3 -Werror -m notes.227_code.towers from the repository root."""
from math import gcd
from draft import BN254, Curve, SeededWalk, ToyPairing, Eis
from draft.family import SEEDS


def overlap(p, q, k, ell):
    # No need to materialize q**ell.
    n = p**k - 1
    d = gcd(n, pow(q, ell, n) - 1)
    return d, gcd(d, p-q)


def lift(M, n, r):
    h, rem = divmod(n, r)
    assert rem == 0 and gcd(h, r) == 1
    e = h * pow(h, -1, r)
    return tuple(tuple((e*M[i][j] + (1-e)*(i == j)) % n
                       for j in range(2)) for i in range(2))


def apply(M, pair):
    x, y = pair
    return tuple(x**a * y**b for a, b in M)


def det(M):
    (a,b),(c,d) = M
    return a*d - b*c


def check_rectangle():
    cover = SeededWalk(3).cover
    reverse = cover.swapped()
    reversed_rows = []
    K = ((3494,7275),(2134,3494))
    for i, (p,b,r,M) in enumerate([(79,3,97,((2,0),(0,2))),
                                  (97,5,79,((18,7),(1,18)))]):
        T = ToyPairing(Curve.j0(p,b), r)
        E, n = T.EC, p**T.k-1
        def image(point):
            return T.pair(E.embed(point), T.G2)

        vals = tuple(image(cover.points(Eis(a))[i]) for a in (14,15))
        expected = tuple(image(cover.points(Eis(a))[i]) for a in (4781,5656))
        L = lift(M,n,r)
        assert apply(K, vals) == apply(M, vals) == apply(L, vals) == expected
        assert gcd(det(K), n) == 2 and gcd(det(L), n) == 1
        # On arbitrary ambient units the lift fixes their r-th powers.
        z = E.F([1, 1])
        pair = z, z + E.F.one()
        out = apply(L, pair)
        assert tuple(x**r for x in out) == tuple(x**r for x in pair)
        assert apply(L, tuple(x**p for x in pair)) == tuple(x**p for x in out)
        address = Eis(26,44)
        assert image(cover.points(address)[i]) == image(reverse.points(address.conj())[1-i])
        # Swap the input rows by cover conjugation, then apply the transported action.
        reversed_inputs = tuple(image(reverse.points(Eis(a).conj())[1-i]) for a in (14,15))
        reversed_rows.insert(0, (apply(L, reversed_inputs), expected))
    assert all(actual == expected for actual, expected in reversed_rows)
    print('79/97 cover swap, mixed action and cofactor lift verified')


def check_bn():
    for u in [*ToyPairing.seeds(BN254, 20), SEEDS['BN254']]:
        p, q = BN254.prime(u), BN254.subgroup_order(u)
        # The binomial identity holds for any reverse exponent, even if
        # (p-1)/6 is not the true order. Use the exact order on the toys.
        if u == SEEDS['BN254']:
            ell = (p-1)//6
        else:
            from sympy import n_order
            ell = int(n_order(q,p))
        d, e = overlap(p,q,12,ell)
        assert pow(q,ell,p) == 1
        assert gcd(p-1,q-1) == 6*abs(u)
        assert e == 6*abs(u)*gcd(u,12,ell)
        if u == SEEDS['BN254']:
            assert e == 18*u and d == 1072*e
            assert p%e == q%e == 1+6*u
            assert pow(p,3,e) == 1
            assert pow(p,12,q*q) != 1 and pow(q,ell,p*p) != 1
            print('BN254', d, e, 'Frobenius multiplier', p%e)


if __name__ == '__main__':
    assert overlap(7,13,12,2) == (24,6)
    assert overlap(79,97,16,13) == (96,6)
    check_bn()
    check_rectangle()
