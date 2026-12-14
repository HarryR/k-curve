"""Exact harmonics of the two loop displacements. Run python3 -m notes.137_code.harmonics."""
from math import gcd

from draft import Eis, EisensteinCover, K1Phase, W
from draft.k1_phase import FACTORS


def split_inner(k, y):
    """Return i, v such that y=(-beta)^i * v and v is a sixth power."""
    E = k.curve
    p = E.p
    m = (p-1)//6
    if not y % p or gcd(6, m) != 1:
        raise ValueError("need a nonzero label and complementary orders 6 and (p-1)/6")
    root = pow(y, m*pow(m, -1, 6), p)
    units = [pow(-E.beta, i, p) for i in range(6)]
    return units.index(root), y*pow(root, -1, p) % p


def crossings(k):
    """Check the general carry formula, independently of any matching directions."""
    E, C = k.curve, k.modulus
    rho = E.annihilator()
    n = k.first_integer_crossing()
    A = k.addition_loop(n-1, 1)
    u = k.addition_carry(n-1, 1)
    j = next(i for i in range(1, 100) if k.scalar_loop(i) != 1)
    B = k.scalar_loop(j)
    z = k.step**j
    q = z.round_div(rho)
    assert n*(A-1) % C == k.tick(-rho*u)
    assert k.tick(z)*(B-1) % C == k.tick(-rho*q)
    assert k.tick(q)*n*(A-1) % C == k.tick(u*z)*(B-1) % C
    U = (k.tick(E.pi) + n*(A-1)) % C
    order = next(i for i in range(1, 7) if pow(U, i, C) == 1)
    print(E.name, "integer carry", u, "H carry", q, "inner unit order", order)
    return n, A, B, U


def check(k, n, A, B, U):
    E, C = k.curve, k.modulus
    N, p, m = E.order, E.p, k.walk.lifts
    d = 3**81
    outer, inner = k.join(1, 0), k.join(0, 1)
    J = n*(A-1) % C
    assert J == d*(B-1) % C == k.tick(E.annihilator()*W)
    assert k.labels(J) == (0, -E.beta % p)
    assert (J*J-J+inner) % C == 0 and pow(J, 3, C) == -inner % C
    assert U == (outer+J) % C and pow(U, 6, C) == 1
    assert pow(U, 3, C) == k.join(1, -1)
    assert [k.orbit(pow(U, i, C)) for i in range(6)] == [0, 5, 4, 3, 2, 1]
    assert 6*m == p-1 and m % 6 == 1
    assert pow(B, m, C) == 1
    for r in set(FACTORS[E.name][1]):
        if m % r == 0:
            assert pow(B, m//r, C) != 1
    assert pow(A, m, C) == pow(U, 3, C)
    assert split_inner(k, B)[0] == 0 and split_inner(k, A)[0] == 3

    # Compare on actual point pairs, and independently on all three turns.
    ref = EisensteinCover.from_pi(E.pi)
    cover = EisensteinCover.from_pi(E.pi, constants=(E.b, ref.pair.companion.b),
                                    marks=(k.walk.start, ref.marks[1]))
    pair = cover.pair
    P, S = E.mul(17, k.walk.start), cover.marks[1]
    for y in (0, 1, 11, p-1):
        state = pair.encode(P, y)
        def displacement(loop):
            moved = pair.act(k.address(loop), state)
            return pair.add(moved, pair.act(Eis(-1), state))
        assert pair.act(Eis(n), displacement(A)) == pair.act(Eis(d), displacement(B))
        assert pair.act(Eis(n), displacement(A)) == pair.encode(None, -E.beta*y)
        assert pair.act(-n*W**2, displacement(A)) == pair.encode(None, y)
        assert pair.act(k.address(U), state) == pair.encode(P, -E.beta*y)
        assert (n*k.loop_turn_change(A, y) - d*k.loop_turn_change(B, y)) % 1 == 0
        s, t, r = pair.companion_turns(y)
        assert pair.companion_turns(-E.beta*y) == (t, -r % 1, s)
    for i in range(6):
        for j in (0, 1, -2, 10**50):
            v = pow(B, j, p)
            assert split_inner(k, pow(U, i, p)*v) == (i, v)

    # Character values are represented by exact phase numerators modulo C.
    for t in (0, 1, k.join(17, 0), k.join(17, 11), k.advance(1, 1234)):
        for frequency in (1, k.angle(1), N, p):
            def phase(x):
                return frequency*x % C
            assert (n*(phase(A*t)-phase(t))-d*(phase(B*t)-phase(t))) % C == 0
            assert k.angle((A*A-1)*t)*n % C == k.angle((B-1)*(A+1)*t)*d % C
            for step in (A, B, U):
                assert phase(step*t+7) == (phase(7)+(frequency*step % C)*t) % C
    print("secp256k1: common displacement, six phases, affine pairs and harmonic identities passed")


if __name__ == "__main__":
    for name in FACTORS:
        k = K1Phase(name)
        loops = crossings(k)
        if name == "secp256k1":
            check(k, *loops)
