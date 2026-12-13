"""Exhaustive signed first-fold test of the prior denominator factor."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Eis
from draft.eisenstein import TAU, UNITS


def check(p):
    curve = Curve.toy(p, 3)
    factor = TAU**2
    numerator_cap = 13**2
    denominator_cap = factor.norm()
    assert 4*numerator_cap < p
    # On E_3, the six signed roots with x^3=1 have x unit and y=±2.
    # The whole first-fold family has x'=13*x/t^2 and y'= -23*y/t^3.
    # Test on every signed point, including outsiders and infinity.
    roots = {u for u in UNITS if u**3 == 1}
    parents = {(curve.ev(u), y % p) for u in roots for y in (2, -2)}
    expected = {curve.tau(q) for q in parents}
    y_scale = -23 * pow(curve.ev(TAU**3), -1, p) % p
    target_ys = {2*y_scale % p, -2*y_scale % p}
    accepted = set()
    square_roots = {}
    for y in range(p):
        square_roots.setdefault(y*y % p, []).append(y)
    inspected = 1  # identity has no affine abscissa
    for x in range(p):
        ys = square_roots.get((x**3 + 3) % p, ())
        inspected += len(ys)
        if not ys:
            continue
        numerator = curve.lift(curve.ev(factor) * x % p)
        if numerator.norm() > numerator_cap or not Eis(13).divides(numerator):
            continue
        if numerator / 13 in roots:
            accepted.update((x, y) for y in ys if y in target_ys)
    assert accepted == expected and len(expected) == 6 and inspected == curve.order
    plain = 4*numerator_cap*denominator_cap < p
    print(f'n={curve.order}, same-box plain uniqueness={plain}, '
          f'factored uniqueness=True, signed coverage={len(accepted)}/{inspected}')


if __name__ == '__main__':
    for p in (1051, 10099):
        check(p)
