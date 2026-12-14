"""One seed to two marked curves and an exact transfer. See note 128."""
from argparse import ArgumentParser
from contextlib import ExitStack
from unittest.mock import patch

from draft import Curve, Eis, SeededWalk, W
from draft.eisenstein import ONE


def example(seed, steps):
    walk = SeededWalk(seed)
    c = walk.cover
    E, F = c.pair.curve, c.pair.companion
    z = walk.address(steps)
    hit = c.to_inner(z)
    back = c.to_outer(hit.address, shift=hit.return_shift)
    assert back.point == c.points(z)[0]
    print("seed", seed, "period", c.period, "marks", c.marks, "step", walk.step)
    print("curve models (field, b, order)", (E.p, E.b, E.order), (F.p, F.b, F.order))
    print("steps", steps, "address", z, "paired visit", c.points(z))
    print("nearest inner", hit.point, "return shift", hit.return_shift, "restored", back.point)


def check(seed):
    with ExitStack() as stack:
        # Neither the seeded construction nor address transfers use these paths.
        for name in ("draft.cover_map._Grid.__init__", "draft.cover_map._Grid._scan",
                     "draft.cover._sextic_nonresidue", "sympy.sqrt_mod",
                     "draft.curve.eisenstein_prime", "draft.curve.Curve.all_points"):
            stack.enter_context(patch(name, side_effect=AssertionError(f"unexpected call to {name}")))
        walk = SeededWalk(seed)
        c = walk.cover
        E, F = c.pair.curve, c.pair.companion
        R, S = c.marks
        assert E.on_curve(R) and F.on_curve(S)
        assert E.mul(seed, R) == (1, seed-1)
        assert E.mul(E.order, R) is None and F.mul(F.order, S) is None
        assert c.labels(walk.step**2)[0] == 2
        assert walk.address(0) == ONE
        assert c.points(walk.address(2))[0] == E.add(R, R)
        assert c.points(walk.step)[0] == E.add((1, seed-1), E.mul(-1, E.phi(E.phi((1, seed-1)))))
        if seed == 3:
            assert (c.period, R, S, walk.step) == (Eis(47, -54), (50, 5), (1, 43), Eis(6, 3))
            assert c.points(walk.step) == ((25, 67), (27, 26))
            assert c.to_inner(walk.step).point == (82, 92)
            assert c.to_inner(walk.step).return_shift == ONE+W
            assert c.labels(walk.step**2) == (2, 11)
            assert c.points(walk.address(97)) == ((25, 67), (26, 11))
            assert c.to_inner(walk.address(97)) == c.to_inner(walk.step)
            assert walk.address(1248) == ONE
            for divisor in (2, 3, 13):
                assert walk.address(1248 // divisor) != ONE
        steps = range(1248) if seed == 3 else (0, 1, 2, 3, 19, 193, 10**12)
        for i in steps:
            z = walk.address(i)
            assert c.points(z) == c.pair.act(walk.step, c.marks, i)
            for go, back, side in [(c.to_inner, c.to_outer, 0), (c.to_outer, c.to_inner, 1)]:
                hit = go(z)
                result = back(hit.address, shift=hit.return_shift)
                assert hit.point == c.points(hit.address)[1-side]
                assert result.point == c.points(z)[side]
                assert hit.address == result.address
    # Use a separate order computation outside the search-disabled block.
    for e in (E, F):
        assert Curve.j0(e.p, e.b).order == e.order
        if seed == 3:
            assert Curve.toy(e.p, e.b).order == e.order
    print(f"seed {seed}: {len(steps)} paired visits, both directions verified")


def tests():
    for s in (3, 263):
        check(s)
    for s in (0, 3.0, -3, 4, 5, 11, 45, 87):
        try:
            SeededWalk(s)
        except ValueError:
            continue
        raise AssertionError(f"accepted invalid seed {s}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    try:
        example(args.seed, args.steps)
    except ValueError as exc:
        parser.error(str(exc))
    if args.check:
        tests()
