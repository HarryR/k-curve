"""Run python3 -Werror -m notes.149_code.jacobi.  No large orbit enumeration."""
from draft import EisensteinCover, SeededWalk, K1Phase
from draft.eisenstein import UNITS
from draft.k1_phase import FACTORS


def character(q, lam, beta, p):
    """Map the cubic character of F_q into F_p, sending lam to beta."""
    roots = {0: 0, **{pow(lam, j, q): pow(beta, j, p) for j in range(3)}}
    return lambda n: roots[pow(n, (q-1)//3, q)]


def jacobi(z, lam, w, beta, enumerate_small=False):
    q, p = z.norm(), w.norm()
    assert (z.a + lam*z.b) % q == (w.a + beta*w.b) % p == 0
    u, = (u for u in UNITS if (u*z).a % 3 == 1 and (u*z).b % 3 == 0)
    J = -u*z
    j = (J.a + J.b*beta) % p
    chi = character(q, lam, beta, p)
    assert pow(q*j, (p-1)//3, p)*chi(p) % p == 1
    if enumerate_small:
        assert sum(chi(i)*chi(1-i) for i in range(q)) % p == j
    return j


def directions(E, small=False):
    rho, pi = E.annihilator(), E.pi
    assert rho == pi-1
    a, b = E.glv_lambda(), E.beta
    j, r = jacobi(rho, a, pi, b, small), jacobi(pi, b, rho, a, small)
    i = pi.b % 3
    assert j == pow(b, -i, E.p) and r == pow(a, i, E.order)
    return j, r


def weighted(E, P):
    """Two sums over one six-unit quotient, with no labels for P."""
    L, p = (E.order-1)//6, E.p
    h = 6+3*E.glv_lambda()
    step = character(E.order, E.glv_lambda(), E.beta, p)(h)
    X = Y = 0
    weight = 1
    for i in range(L):
        x, y = P
        X = (X + weight*x) % p
        Y = (Y + (-1)**(i % 2)*(y if L % 2 else x**3)) % p
        weight = weight*step % p
        Q = E.add(E.add(P, P), E.phi(P))
        P = E.add(E.add(Q, Q), Q)
    return X, Y


def toy(cover):
    E, G = cover.pair.curve, cover.marks[0]
    q, p = E.order, E.p
    L = (q-1)//6
    j, reverse = directions(E, True)
    assert q % 9 == 7
    h = 6+3*E.glv_lambda()
    assert len({pow(h, i, q) for i in range(q-1)}) == q-1
    chi = character(q, E.glv_lambda(), E.beta, p)
    c = [chi(i) for i in range(q)]
    x0, y0 = weighted(E, G)
    assert x0 and y0
    points = [None, G]
    for _ in range(2, q):
        points.append(E.add(points[-1], G))
    assert 6*x0 % p == sum(c[i]*points[i][0] for i in range(1, q)) % p
    tests = range(q) if q <= 1500 else (0, 1, 2, h % q, q//2, q-1)
    for k in tests:
        assert sum(c[i]*c[k-i] for i in range(q)) % p == j*c[k]**2 % p
        if k:
            x, y = weighted(E, points[k])
            assert x == x0*c[k]**2 % p
            s = 1 if pow(k, 3*L, q) == 1 else -1
            assert y == s*y0 % p
    print(q, p, 'Jacobi', j, reverse, 'weighted mark', x0, y0)


if __name__ == '__main__':
    toy(SeededWalk(3).cover)
    for p, q in [(1213, 1231), (1483, 1447), (3931, 4021), (7603, 7477)]:
        toy(EisensteinCover.from_primes(p, q))
    for name in FACTORS:
        E = K1Phase(name).curve
        j, r = directions(E)
        def exponent(value, root, m):
            return [1, root, root*root % m].index(value)
        print(name, exponent(j, E.beta, E.p), exponent(r, E.glv_lambda(), E.order))
