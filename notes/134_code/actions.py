"""Common scalar actions on the named k1 grids. Run python3 -m notes.134_code.actions."""
from importlib import import_module
from math import gcd

from draft import Eis, EisensteinCover, K1Phase, W
from draft.k1_phase import FACTORS

# First difference between transporting H and centering its final scalar,
# then indices of the inner subgroups for H, adding 2, adding -1, adding 3.
EXPECTED = {
    "secp160k1": (34, [15, 3, 3, 1]),
    "secp192k1": (41, [6, 3, 3, 1]),
    "secp224k1": (47, [9, 1, 1, 1]),
    "secp256k1": (54, [6, 2, 1, 1]),
}

LOOP_INDEX = {"secp160k1": 2, "secp192k1": 6, "secp224k1": 1, "secp256k1": 6}


def check_loop(k, first):
    E, G, C = k.curve, k.walk.start, k.modulus
    p, N = E.p, E.order
    assert k.scalar_loop(first-1) == 1
    loop = k.scalar_loop(first)
    outer, gamma = k.labels(loop)
    assert outer == 1 and gamma != 1
    order = (p-1)//LOOP_INDEX[E.name]
    # Verify the exact order directly against the checked factor list of p-1.
    assert pow(loop, order, C) == 1
    for prime in set(FACTORS[E.name][1]):
        if order % prime == 0:
            assert pow(loop, order//prime, C) != 1
    if E.name in ("secp192k1", "secp256k1"):
        assert order == k.walk.lifts and k.orbit(loop) == 0
    if E.name == "secp256k1":
        assert gamma == (1-E.beta*pow(3, -81, p)) % p
    # The companion model and mark are immaterial. Keep the named outer model.
    ref = EisensteinCover.from_pi(E.pi)
    cover = EisensteinCover.from_pi(E.pi, constants=(E.b, ref.pair.companion.b),
                                    marks=(G, ref.marks[1]))
    pair = cover.pair
    P, S = E.mul(17, G), cover.marks[1]
    short = k.lift_scalar(pow(k.walk.scalar, first, N))
    halfway = pair.act(k.address(short), (P, S))
    result = pair.act(k.step, halfway, -first)
    assert result == (P, pair.companion.mul(gamma, S))
    assert result == pair.act(k.address(loop), (P, S))
    assert pair.act(k.address(loop), result, -1) == (P, S)
    # Conjugating the unit translation gives a pure inner translation.
    L = cover.motion(linear=k.address(loop))
    T = cover.motion(offset=Eis(1))
    shift = L * T * L.inverse() * T.inverse()
    assert shift((P, None)) == (P, pair.companion.mul(gamma-1, S))
    assert shift.power(pow(gamma-1, -1, p))((P, None)) == (P, S)
    assert k.scale_state(loop, P, 0) == (P, 0)
    assert k.scale_state(pow(loop, 10**12, C), P, 11) == (P, 11*pow(gamma, 10**12, p) % p)
    print(E.name, "first loop order (p-1)/", LOOP_INDEX[E.name], "affine round trip passed")


def subgroup_indices(k):
    """For each generated subgroup, compute the kernel of the outer projection."""
    N = k.curve.order
    M = k.walk.point_period
    assert (N-1)//M in (1, 2)  # Only these two indices occur here.
    index = k.orbits
    rows = []
    for x in (k.multiplier, 2, -1, 3):
        # The quotient by H is cyclic, with log base 12 given by orbit().
        index = gcd(index, k.orbit(x))
        if pow(x, M, N) != 1:
            M = N-1
        outer_index = (N-1)//M
        assert index % outer_index == 0
        rows.append((outer_index, index//outer_index))
    return rows


def check(name):
    k = K1Phase(name)
    E, G, C = k.curve, k.walk.start, k.modulus
    N, p, rho = E.order, E.p, E.annihilator()
    # Two complementary projectors, valid even for singular multipliers.
    outer, inner = k.tick(E.pi), k.tick(-rho)
    assert k.labels(outer) == (1, 0) and k.labels(inner) == (0, 1)
    assert (outer+inner) % C == 1 and outer*inner % C == 0
    assert outer**2 % C == outer and inner**2 % C == inner
    assert k.scale_state(outer, G, 1) == (G, 0)
    assert k.scale_state(inner, G, 1) == (None, 1)

    for a in (0, 1, -1, N//3, N-1, k.walk.scalar, 3*N+5):
        A = k.lift_scalar(a)
        assert k.lift_scalar(a+N) == A
        assert k.lift_scalar(-a) == -A % C
        assert k.lift_scalar(E.glv_lambda()*a) == k.tick(W)*A % C
        for b in (0, 2, N//5, k.walk.scalar):
            B = k.lift_scalar(b)
            for value in (A+B, A*B, k.join(a, b)):
                assert k.lift_scalar(*k.split_scalar(value)) == value % C
            prod = (Eis(a) % rho)*(Eis(b) % rho)
            carry = prod.round_div(rho)
            assert k.split_scalar(A*B) == (a*b % N, -E.ev(carry) % p)
    assert k.lift_scalar(k.walk.scalar) == k.multiplier

    first, expected = EXPECTED[name]
    H = k.step
    for j in range(1, first+1):
        transported = k.advance(1, j)
        scalar, delta = k.split_scalar(transported)
        short = k.lift_scalar(scalar)
        assert (delta != 0) == (j == first)
        assert delta == -E.ev((H**j).round_div(rho)) % p
    assert k.lift_scalar(scalar, delta) == transported
    actual = k.scale_state(transported, G, 1)
    centered = k.scale_state(short, G, 1)
    assert actual[0] == centered[0] and (actual[1]-centered[1]) % p == delta
    assert k.advance(short, -first) != 1
    assert k.advance(k.lift_scalar(scalar, delta), -first) == 1
    rows = subgroup_indices(k)
    assert [b for a, b in rows] == expected
    if name == "secp256k1":
        assert (H**first).round_div(rho) == W and delta == -E.beta % p
        assert N % 4 == 1 and p % 4 == 3
    check_loop(k, first)
    print(name, "first difference", first, "carry", (H**first).round_div(rho),
          "(outer index, inner kernel index)", rows)


def reflection():
    fixtures = import_module("notes.133_code.fixtures")
    k = K1Phase("secp256k1")
    N, C = k.curve.order, k.modulus
    for _, r, s in fixtures.SAMPLES:
        ratio = k.lift_scalar(s)*pow(k.lift_scalar(r), -1, C) % C
        reversed_ratio = k.lift_scalar(N-s)*pow(k.lift_scalar(r), -1, C) % C
        assert reversed_ratio == -ratio % C
        reduced = k.lift_scalar(s*pow(r, -1, N))
        assert (ratio-reduced) % N == 0
        assert ratio != reduced  # fixture observation
        assert k.lift_scalar(*k.split_scalar(ratio)) == ratio
    print("All three public ratios respect reflection and require a composition correction.")


if __name__ == "__main__":
    for name in FACTORS:
        check(name)
    reflection()
