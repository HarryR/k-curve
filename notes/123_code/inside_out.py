"""Run python3 -Werror -m notes.123_code.inside_out [--example]."""
from argparse import ArgumentParser

from draft import Eis, EisensteinCover, W
from draft.eisenstein import ONE, UNITS, ZERO

L = Eis(47, -54)
MARKS = ((50, 5), (1, 43))
H = Eis(6, 3)


def example(cover):
    E, F = cover.pair.curve, cover.pair.companion
    print("common", cover.period, "periods", cover.rho, cover.pi)
    print("models (field, b, order)", (E.p, E.b, E.order), (F.p, F.b, F.order))
    assert (cover.rho, cover.pi) == (Eis(-8, 3), Eis(-7, 3))
    assert (E.p, E.b, E.order, F.p, F.b, F.order) == (79, 3, 97, 97, 5, 79)
    assert cover.points(ONE) == MARKS
    for z in (ZERO, ONE, W, H, H % cover.rho, H**2, Eis(2)):
        print(z, cover.labels(z), cover.points(z))
    assert cover.points(H) == ((25, 67), (27, 26))
    assert cover.points(H % cover.rho) == ((25, 67), (82, 92))
    assert cover.labels(H**2) == (2, 11)
    assert cover.labels(Eis(2)) == (2, 2)
    assert cover.move(H, H, ONE) == cover.move(ONE, H**2, ONE)
    print("H then H then +1", cover.points(cover.move(H, H, ONE)))


def check(c, exhaustive=False):
    pair = c.pair
    E, F = pair.curve, pair.companion
    L = c.period
    assert E.pi == c.pi and F.pi == -c.rho.conj()
    assert E.order == F.p == c.rho.norm()
    assert F.order == E.p == c.pi.norm()
    assert c.labels(c.pi) == (1, 0) and c.labels(-c.rho) == (0, 1)
    assert c.labels(W) == (E.glv_lambda(), E.beta)
    assert E.beta == pow(F.glv_lambda(), 2, F.order)
    assert E.glv_lambda() == pow(F.beta, 2, F.p)
    assert len({c.points(u) for u in UNITS}) == 6
    assert c.points(L) == (None, None)
    assert c.points(c.pi) == (c.marks[0], None)
    assert c.points(-c.rho) == (None, c.marks[1])
    sites = (map(Eis, range(L.norm())) if exhaustive else
             [ZERO, ONE, W, -W, H, H**2, c.rho, c.pi, L+H, Eis(-43, 92)])
    seen = set()
    motion = c.motion(H, ONE)
    for z in sites:
        P, Q = c.points(z)
        seen.add((P, Q))
        k, a = c.labels(z)
        assert c.join(k, a) == z % L
        assert (P, Q) == (E.mul(k, c.marks[0]), F.mul(a, c.marks[1]))
        assert c.points(z+L) == (P, Q)
        d, x, y = c.phases(z)
        assert d == tuple((s-t) % 1 for s, t in zip(x, y))
        assert c.points(W*z) == (E.phi(P), F.phi(F.phi(Q)))
        assert c.points(-z) == (E.mul(-1, P), F.mul(-1, Q))
        assert c.points(2*z) == pair.add((P, Q), (P, Q))
        for u in UNITS:
            assert c.points(z+u) == pair.add((P, Q), c.points(u))
        assert c.points(c.move(z, H, ONE)) == motion((P, Q))
    if exhaustive:
        assert len(seen) == L.norm()
    print(f"{E.order} x {F.order}: {len(seen)} distinct sites tested")
    # Repeated H*z+1 folded into a single affine motion.
    z = W
    for _ in range(37):
        z = c.move(z, H, ONE)
    assert c.points(z) == motion.power(37)(c.points(W))


def reject(period, **kwargs):
    try:
        EisensteinCover(period, **kwargs)
    except ValueError:
        return
    raise AssertionError((period, kwargs))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    main = EisensteinCover(L, marks=MARKS)
    example(main)
    if not args.example:
        check(main, exhaustive=True)
        check(EisensteinCover(L))
        for pi in (Eis(-2, 1), Eis(11, 3), Eis(-5, 1), Eis(2, 9), Eis(3, 11),
                   Eis(-5, 7), Eis(-10, 3), Eis(9, 29)):
            c = EisensteinCover.from_pi(pi)
            assert c.pi == pi
            check(c)
        assert EisensteinCover(L.conj()).pi == -main.rho.conj()
        check(EisensteinCover(L, constants=(24, 7)))
        reject(L*W)  # Same ideal, incompatible marked difference orientation.
        reject(Eis(-2, 2))  # Periods without the required prime norms.
        reject(L, constants=(1, 5))
        reject(L, marks=(None, MARKS[1]))
        reject(L, marks=((0, 0), MARKS[1]))
