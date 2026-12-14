"""Addition and centered multiplication. Run python3 -Werror -m notes.135_code.routes."""
from draft import Eis, EisensteinCover, K1Phase, W
from draft.eisenstein import ONE, UNITS, ZERO
from draft.k1_phase import FACTORS

# Bit length of first crossing, carry, index of loop in F_p^*.
EXPECTED = {
    "secp160k1": (80, -ONE-W, 1),
    "secp192k1": (96, ONE, 2),
    "secp224k1": (112, -ONE, 18),
    "secp256k1": (128, -W, 3),
}


def paired_cover(k):
    E = k.curve
    ref = EisensteinCover.from_pi(E.pi)
    return EisensteinCover.from_pi(E.pi, constants=(E.b, ref.pair.companion.b),
                                    marks=(k.walk.start, ref.marks[1]))


def repeated_add(pair, n, state):
    """Evaluate n additions by the binary addition chain, without recentering."""
    current = (None, None)
    for digit in bin(n)[2:]:
        current = pair.add(current, current)
        if digit == "1":
            current = pair.add(current, state)
    return current


def check_routes(k, cover, n, u):
    E, F = k.curve, cover.pair.companion
    pair = cover.pair
    G, S = cover.marks
    lift = k.lift_scalar
    short = lift(n)
    total = lift(n-1) + lift(1)
    diff = (short-total) % k.modulus
    assert total == n and k.labels(diff) == (0, E.ev(u))
    assert k.addition_carry(n-2, 1) == ZERO
    assert k.addition_carry(n-1, 1) == u
    assert k.addition_carry(n+1, -1) == ZERO
    assert lift(n+1)-lift(1) == short
    assert k.addition_loop(n+1, -1) == 1

    # aG + 2R for R = [t]G, a + 2t = n. The final addition crosses the face.
    a = 1 if n % 2 else 2
    t = (n-a)//2
    assert k.addition_carry(t, t) == ZERO and k.addition_carry(a, 2*t) == u
    R = cover.points(k.address(lift(t)))
    mixed = pair.add(cover.points(Eis(a)), pair.add(R, R))
    assert mixed == repeated_add(pair, n, (G, S))
    assert mixed[0] == E.mul(n, G)
    assert pair.add(mixed, (None, F.mul(E.ev(u), S))) == cover.points(k.address(short))

    for P, Y in ((G, S), (E.mul(17, G), S), (G, F.mul(11, S)), (G, None)):
        state = P, Y
        def apply(m):
            return pair.act(k.address(m), state)
        via_sum = pair.add(apply(lift(n-1)), state)
        direct = apply(short)
        assert via_sum == apply(n)  # same integer action, ordinary group law
        assert direct == pair.add(apply(lift(n+1)), apply(lift(-1)))
        assert pair.add(direct, pair.act(-ONE, via_sum)) == (None, F.mul(E.ev(u), Y))
        assert pair.act(k.address(k.addition_loop(n-1, 1)), via_sum) == direct

    # With a different representative the scalar sum is exactly additive here.
    assert (n-1) % E.order + 1 == n % E.order
    assert k.lift_scalar(n, -E.ev(u)) == total
    try:
        k.addition_loop(1, -1)
    except ValueError:
        pass
    else:
        raise AssertionError("inverted a zero sum")
    assert k.addition_carry(1, -1) == ZERO


def check_carries(k, n):
    E = k.curve
    carry, lift = k.addition_carry, k.lift_scalar
    seen = set()
    for v in UNITS:
        a, b = E.scalar_ev(v*(n-1)), E.scalar_ev(v)
        c = carry(a, b)
        assert c == v*carry(n-1, 1)
        seen.add(c)
        assert k.labels(lift(a+b)-lift(a)-lift(b)) == (0, E.ev(c))
        for d in (1, -b, E.order//3):
            assert c + carry(a+b, d) == carry(a, b+d) + carry(b, d)
    assert seen == set(UNITS)


def check(name):
    k = K1Phase(name)
    E = k.curve
    p, rho = E.p, E.annihilator()
    bits, u, index = EXPECTED[name]
    n = k.first_integer_crossing()
    assert n.bit_length() == bits
    assert all((Eis(n-1)-rho*v).norm() > (n-1)**2 for v in UNITS)
    assert (Eis(n)-rho*u).norm() < n*n
    assert Eis(n).round_div(rho) == u
    cover = paired_cover(k)
    check_routes(k, cover, n, u)
    check_carries(k, n)

    loop = k.addition_loop(n-1, 1)
    order = (p-1)//index
    assert (p-1) % index == 0 and pow(loop, order, k.modulus) == 1
    assert k.labels(loop) == (1, (1+E.ev(u)*pow(n, -1, p)) % p)
    for r in set(FACTORS[name][1]):
        if order % r == 0:
            assert pow(loop, order//r, k.modulus) != 1
    if name == "secp256k1":
        H = k.advance(1, 54)
        Hshort = k.lift_scalar(H % E.order)
        D = k.lift_scalar(n)-n
        assert k.labels(D) == (0, -E.beta % p)
        assert (D+Hshort-H) % k.modulus == 0
        assert k.scalar_loop(54)*loop % k.modulus != 1
        halfway = pow(loop, (p-1)//6, k.modulus)
        assert k.labels(halfway) == (1, p-1)
        G, S = cover.marks
        assert cover.points(k.address(halfway)) == (G, cover.pair.companion.mul(-1, S))
        assert k.walk.lifts == order//2 and pow(loop**2, k.walk.lifts, k.modulus) == 1
        assert k.orbit(loop) == 3 and k.orbit(loop**2) == 0
        # Both additive differences cancel on the same lifted input.
        def points(m):
            return cover.points(k.address(m))

        assert cover.pair.add(points(k.lift_scalar(n)), points(Hshort)) == points(n+H)
        print("secp256k1: opposite additive displacements cancel, multiplicative loops do not")
    print(name, "first integer", n, "carry", u, "order (p-1)/", index)


if __name__ == "__main__":
    for name in EXPECTED:
        check(name)
