"""Exact tests for note 117. Run python3 -Werror -m notes.117_code.difference."""
from argparse import ArgumentParser
from fractions import Fraction

from draft import CompanionPair, Curve, Eis
from draft.eisenstein import UNITS


def apply(m, turns):
    """Eisenstein multiplication directly on turns, without using address labels."""
    s, t, u = turns
    assert (s-t) % 1 == u
    x = (m.a*s - m.b*t) % 1
    y = (m.b*s + (m.a-m.b)*t) % 1
    return x, y, (x-y) % 1


def check_pair(pair, k, a):
    E = pair.curve
    rho = E.annihilator()
    w = pair.difference_address(k, a)
    d = pair.difference_turns(w)
    x, y = pair.source_turns(k), pair.companion_turns(a)
    assert d == tuple((s-t) % 1 for s, t in zip(x, y))
    assert apply(E.pi, d) == x and apply(rho, d) == y
    assert pair.difference_labels(w) == (k, a)
    assert pair.difference_labels(2*w) == (2*k % E.order, 2*a % E.p)
    return w


def check(pair, exhaustive=False):
    E = pair.curve
    rho = E.annihilator()
    period = rho*E.pi
    seen = set()
    for k in range(E.order):
        z = Eis(k) % rho
        a = pair.transfer_label(k)
        assert pair.project_address(Eis(k))[1] == z == check_pair(pair, k, a)
        assert all(z.norm() < (z+rho*u).norm() for u in UNITS)
        # Reduced displacement for 2k, after removing a source period.
        carry = (2*z).round_div(rho)
        next_z = 2*z-rho*carry
        assert pair.difference_labels(next_z) == (2*k % E.order, pair.transfer_label(2*k))
        assert pair.transfer_label(2*k) == (2*a+E.ev(carry)) % E.p
        if exhaustive:
            for j in range(E.p):
                w = check_pair(pair, k, j)
                assert w not in seen
                seen.add(w)
                assert w.norm() > z.norm() if j != a else w == z
    if exhaustive:
        assert len(seen) == period.norm() == E.order*E.p
    print(f"{E.order} -> {E.p}   {E.order} closest lifts checked, "
          f"cover size {period.norm()}" + (" (all pairs checked)" if exhaustive else ""))


def example(pair):
    E = pair.curve
    assert E.pi*E.annihilator() == Eis(47, -54)
    print("source  companion  address  squared phase distance")
    for k, a, norm in [(14, 13, 27), (14, 36, 25), (14, 51, 1519),
                       (28, 72, 100), (28, 49, 7), (5, 5, 25), (6, 5, 19)]:
        w = check_pair(pair, k, a)
        assert w.norm() == norm
        print(f"{k:6}  {a:9}  {str(w):>10}  {Fraction(norm, E.order*E.p)}")
    assert pair.difference_address(14, 36) == Eis(-5, -5)
    assert pair.difference_address(28, 49) == Eis(1, -2)
    step = E.annihilator()*Eis(-1, -1)
    assert pair.difference_labels(step) == (0, 56)
    assert pair.difference_address(28, 72) + step == pair.difference_address(28, 49)
    assert pair.difference_address(14, 13) - step == pair.difference_address(14, 36)
    assert pair.difference_labels(Eis(6, 3)**2) == (2, 11)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    pair = CompanionPair(Curve.j0(79, 3), Curve.j0(97, 5), (1, 43))
    example(pair)
    if not args.example:
        check(pair, exhaustive=True)
        for p, b, c in [(97, 5, 3), (31, 3, 7), (67, 2, 13), (97, 10, 5),
                        (109, 11, 29), (139, 2, 2), (661, 23, 5)]:
            E = Curve.j0(p, b)
            F = Curve.j0(E.order, c)
            check(CompanionPair(E, F, next(iter(F.all_points()))))
