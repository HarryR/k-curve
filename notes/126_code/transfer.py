"""Run python3 -Werror -m notes.126_code.transfer --outer 25 67 or --inner 82 92."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import product

from draft import CoverPointMap, Eis, EisensteinCover

L = Eis(47, -54)
MARKS = ((50, 5), (1, 43))


def show(mapping, outer, point, shift):
    transfer = mapping.to_inner if outer else mapping.to_outer
    reverse = mapping.to_outer if outer else mapping.to_inner
    preimages = mapping.outer_preimages if outer else mapping.inner_preimages
    result = transfer(point, shift=shift)
    print("Input", point, "on", "outer" if outer else "inner")
    print("Common address", result.address, "labels", mapping.cover.labels(result.address))
    print("Target", result.point, "on", "inner" if outer else "outer")
    print("Nearest reverse", reverse(result.point).point)
    print("All nearest preimages of target", preimages(result.point))
    restored = reverse(result.point, shift=result.return_shift)
    print("Reverse with shift", result.return_shift, "gives", restored.point)
    assert restored.address == result.address


def check(c, exhaustive=False):
    m = CoverPointMap(c)
    E, F = c.pair.curve, c.pair.companion
    n, p = E.order, F.order
    assert m.orbit_counts == ((n-1)//6, (p-1)//6)
    # Independent reference multiples for verification only.
    X = [E.mul(i, c.marks[0]) for i in range(n)]
    Y = [F.mul(i, c.marks[1]) for i in range(p)]
    outer, inner = defaultdict(set), defaultdict(set)
    for k, P in enumerate(X):
        r = m.to_inner(P)
        assert r.address == Eis(k) % c.rho
        assert r.point == Y[c.pair.transfer_label(k)]
        assert m.to_outer(r.point, shift=r.return_shift).point == P
        outer[r.point].add(P)
    for a, Q in enumerate(Y):
        v = m.to_outer(Q)
        assert v.address == Eis(a) % c.pi
        assert v.point == X[c.labels(v.address)[0]]
        assert m.to_inner(v.point, shift=v.return_shift).point == Q
        inner[v.point].add(Q)
    for Q in Y:
        assert set(m.outer_preimages(Q)) == outer[Q]
    for P in X:
        assert set(m.inner_preimages(P)) == inner[P]
    if exhaustive:
        # Independently minimize the exact squared phase distances in each direction.
        best_x, best_y = {}, {}
        for k, a in product(range(n), range(p)):
            z = m.join(X[k], Y[a])
            assert z == c.join(k, a)
            assert c.points(z) == (X[k], Y[a])
            dist = z.norm()
            best_x[k] = min(best_x.get(k, (n*p, None)), (dist, a))
            best_y[a] = min(best_y.get(a, (n*p, None)), (dist, k))
        assert all(m.to_inner(P).point == Y[best_x[k][1]] for k, P in enumerate(X))
        assert all(m.to_outer(Q).point == X[best_y[a][1]] for a, Q in enumerate(Y))
    print(f"{n} x {p}: {m.orbit_counts} stored orbits, {n+p} round trips"
          + (f", {n*p} common addresses" if exhaustive else ""))


def tests():
    c = EisensteinCover(L, marks=MARKS)
    m = CoverPointMap(c)
    P, Q = (25, 67), (82, 92)
    assert m.to_inner(P).point == Q and m.to_inner(P).return_shift == Eis(1, 1)
    assert m.to_outer(Q).point == (41, 6)
    assert m.to_outer(Q, shift=Eis(1, 1)).point == P
    assert m.inner_preimages(P) == ()
    assert m.join(P, (27, 26)) == Eis(6, 3)
    assert m.to_inner(P, shift=Eis(-1, -1)).point == (27, 26)
    assert m.to_inner(c.pair.curve.point(*P)) == m.to_inner(P)
    for shift in (Eis(-1, -1), Eis(3, -7), L):
        t = m.to_inner(P, shift=shift)
        back = m.to_outer(t.point, shift=t.return_shift)
        assert back.point == P and back.address == t.address and back.return_shift == shift
    for bad in (lambda: m.to_inner((0, 0)), lambda: m.to_outer((0, 0)),
                lambda: m.to_outer(c.pair.curve.point(*P)), lambda: CoverPointMap(c, max_sites=99)):
        try:
            bad()
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    check(c, exhaustive=True)
    check(EisensteinCover(L))
    check(EisensteinCover(L.conj()), exhaustive=True)
    check(EisensteinCover(Eis(5, -6)), exhaustive=True)
    check(EisensteinCover.from_pi(Eis(9, 29)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--outer", nargs=2, type=int, metavar=("X", "Y"))
    group.add_argument("--inner", nargs=2, type=int, metavar=("X", "Y"))
    parser.add_argument("--shift", nargs=2, type=int, default=(0, 0), metavar=("A", "B"))
    args = parser.parse_args()
    if args.outer or args.inner:
        m = CoverPointMap(EisensteinCover(L, marks=MARKS), indexed=False)
        try:
            show(m, bool(args.outer), tuple(args.outer or args.inner), Eis(*args.shift))
        except ValueError as exc:
            parser.error(str(exc))
    else:
        tests()
