"""Norm-one versions of the tower. Run python3 -Werror -m notes.213_code.plus."""
from math import prod
from draft import EisensteinCover
from draft.curve import CURVES
from draft.extension import Fq
from .tower import index, phi9


def plus_index(E, x):
    p = E.p
    # b is nonsquare: an affine point at x=0 would have order three.
    assert pow(E.b, (p-1)//2, p) == p-1
    field = Fq(p, 2, [(-E.b) % p, 0])
    j = field([0, 1])
    one = field.one()
    t = field.embed(phi9(x, p))
    u = (one+t*j)*(one-t*j).inv()
    assert u**p * u == one
    factors = E.order_factors.p_plus
    assert prod(l**e for l, e in factors.items()) == p+1
    orders = []
    for l, e in factors.items():
        previous, order = one, 1
        for i in range(1, e+1):
            w = u**((p+1)//l**i)
            assert w**l == previous
            if w != one:
                order *= l
            previous = w
        orders.append(order)
    total = prod(orders)
    assert u**total == one
    assert all(u**(total//l) != one for l in factors if total % l == 0)
    return (p+1)//total


if __name__ == '__main__':
    for name in CURVES:
        C = EisensteinCover.named(name)
        E, F = C.pair.curve, C.pair.companion
        G, B = C.marks
        H = E.mul((E.order+1)//2, G)
        indices = plus_index(E, H[0]), plus_index(E, G[0]), plus_index(F, B[0])
        print(name, 'norm-one indices H, G, B', indices)
        if E.b == 7:
            both = []
            for byte in range(256):
                x = (H[0] & ~255) + byte
                if x >= E.p or pow(x**3+E.b, (E.p-1)//2, E.p) != 1:
                    continue
                v = phi9(x, E.p)
                if v and index(v, E) == 7 and plus_index(E, x) == 2:
                    both.append(f'{byte:02x}')
            print('joint indices (7, 2)', both)
            assert both == {'secp160k1': ['62', 'bb'],
                            'secp256k1': ['0e', '63', 'a5']}[name]
