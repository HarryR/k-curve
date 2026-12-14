"""Run python3 -Werror -m notes.147_code.affine_phase from the repository root."""
from math import gcd

from sympy import Poly, symbols
from draft import SeededWalk, EisensteinCover


def cubic(x, p, root):
    return (1, root, root*root % p).index(pow(x, (p-1)//3, p))


def advance(E, P):
    # H = 3(2 + phi), computed by the group law alone.
    Q = E.add(E.add(P, P), E.phi(P))
    return E.add(E.add(Q, Q), Q)


def product(E, P, tangent=True):
    """Raw field product. Only use on the small examples."""
    p = E.p
    a = b = 1
    for _ in range((E.order-1)//6):
        x, y = P
        if tangent:
            a, b = a*(-2*y) % p, b*x*x % p
        else:
            a = a*x % p
        P = advance(E, P)
    return a*pow(b, -1, p) % p


def phase(E, P, reference, tangent=True):
    """For H transitive and q,p both 7 mod 9. Reference = product(E,G)."""
    if P is None:
        raise ValueError("the cubic phase is undefined at O")
    L = (E.order-1)//6
    ratio = product(E, P, tangent)*pow(reference, -1, E.p) % E.p
    return cubic(ratio, E.p, E.beta)*pow(L, -1, 3) % 3


def gcd_degree(errors):
    X = symbols('X')
    f = Poly.from_list(errors[::-1], X, modulus=3)
    return f.gcd(Poly(X**len(errors)-1, X, modulus=3)).degree()


def min_window(*sequences):
    """First consistent width for joint tangent and x weights, via column elimination mod 3."""
    L = len(sequences[0])
    basis = {}
    # Bit i is the coefficient of equation i in one of the two nonzero classes.
    def pack(seq):
        return tuple(sum(1 << i for i, x in enumerate(seq) if x == a) for a in (1, 2))

    for j in range(L):
        for seq in sequences:
            # Constant output error allowed, since we normalize at G.
            u, v = pack([(seq[(i+j) % L]-seq[j]) % 3 for i in range(1, L)] + [1])
            while u | v:
                bit = (u | v) & -(u | v)
                if bit == 1 << (L-1):
                    return j+1
                if v & bit:
                    u, v = v, u
                if bit not in basis:
                    basis[bit] = u, v
                    break
                a, b = basis[bit]
                # Subtract the normalized pivot column in F_3.
                z, w = ~(u | v), ~(a | b)
                u, v = (u & w) | (v & a) | (z & b), (v & w) | (u & b) | (z & a)
    raise AssertionError('full product must work')


def check(cover, exhaustive):
    E = cover.pair.curve
    G = cover.marks[0]
    p, q = E.p, E.order
    lam, beta = E.glv_lambda(), E.beta
    assert q % 9 == p % 9 == 7
    L = (q-1)//6
    h = (6+3*lam) % q
    assert len({pow(h, j, q) for j in range(q-1)}) == q-1
    assert gcd(L, 3) == 1
    assert cubic(lam, q, lam) == cubic(beta, p, beta) == 2
    P, k = G, 1
    rows = []
    # Known scalar labels only for the independent test and compression analysis.
    for _ in range(q-1):
        assert P == E.mul(k, G)
        x, y = P
        # x(2P)/x(P) and y(tau P) differ by a cube and 1/4.
        factor = (1-beta)*x*pow(y, -1, p) % p
        assert (4*E.add(P, P)[0] - x*E.tau(P)[1]*factor**3) % p == 0
        target = cubic(k, q, lam)
        d = -2*y*pow(x, -2, p) % p
        rows.append((P, target, cubic(d, p, beta), cubic(x, p, beta)))
        P, k = advance(E, P), k*h % q
    assert P == G
    errors = []
    for col in (2, 3):
        err = [(r[col]-r[1]) % 3 for r in rows]
        assert err == err[:L]*6
        errors.append(err[:L])
        # Check every window, including the wrap, by rolling the field exponents.
        total = start = sum(r[col] for r in rows[:L])
        ref = product(E, G, col == 2)
        assert cubic(ref, p, beta) == start % 3
        for i, (P, target, *_) in enumerate(rows):
            assert (total-start) % 3 == L*target % 3
            if exhaustive or i in (1, L-1, L, q-2):
                assert phase(E, P, ref, col == 2) == target
            total += rows[(i+L) % (q-1)][col]-rows[i][col]
        assert total == start
    degrees = [gcd_degree(e) for e in errors]
    widths = [min_window(e) for e in errors] + [min_window(*errors)]
    print(q, p, L, degrees, widths, flush=True)
    if q == 97:
        for P in (G, advance(E, G), E.add(G, G)):
            print(P, product(E, P), product(E, P, False))


if __name__ == '__main__':
    check(SeededWalk(3).cover, True)
    for p, q in [(1213, 1231), (1483, 1447), (3931, 4021), (7603, 7477)]:
        check(EisensteinCover.from_primes(p, q), False)
