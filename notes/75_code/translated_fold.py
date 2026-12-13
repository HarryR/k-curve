"""Do two known translations of a common folded family separate locally?"""
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from draft import Curve, Eis
from draft.eisenstein import ONE, TAU, UNITS

sys.path.insert(0, str(ROOT / "notes/73_code"))
from denominator_orders import valuation


def fold(a, y, c, b):
    return a**3 + 4*b*c**6, y*(a**3 - 8*b*c**6), TAU*a*c


def reduce_point(curve, point):
    a, y, c = point
    inv = pow(curve.ev(c), -1, curve.p)
    return curve.ev(a)*inv**2 % curve.p, curve.ev(y)*inv**3 % curve.p


def translated_x(point, anchor, b):
    a, y, c = point
    e, h, f = anchor
    det = (a*f**2 - e*c**2)**2
    delta = c*(3*a*e**2*c*f**2 - e**3*c**3 + 2*b*c**3*f**6 - 2*y*h*f**3)
    return delta + e*det, f**2 * det


def difference_order(num, den, anchor):
    e, _, f = anchor
    diff = num*f**2 - e*den
    return valuation(diff, TAU) - valuation(den*f**2, TAU) if diff != 0 else float('inf')


def run():
    b = 3
    # G and 2G in weighted coordinates on the same E_3.
    anchors = ((ONE, Eis(2), ONE), (Eis(-23), Eis(-11), Eis(4)))
    assert difference_order(anchors[0][0], anchors[0][2]**2, anchors[1]) == 2
    curve = Curve.toy(1051, b)
    base = reduce_point(curve, anchors[0])
    assert reduce_point(curve, anchors[1]) == curve.add(base, base)
    branch_sizes = {j: [] for j in range(1, 5)}
    shell_sizes = {j: Counter() for j in branch_sizes}
    finite_checks = 0
    for unit in UNITS:
        for seed in anchors:
            a, y, c = seed
            q = a*unit**2, y*unit**3, c
            assert q[1]**2 == q[0]**3 + b*q[2]**6
            public = reduce_point(curve, q)
            for j in branch_sizes:
                q = fold(*q, b)
                public = curve.tau(public)
                assert reduce_point(curve, q) == public
                for anchor in anchors:
                    num, den = translated_x(q, anchor, b)
                    reduced = curve.add(public, reduce_point(curve, anchor))
                    if curve.ev(den):
                        assert reduced is not None and curve.ev(num) == reduced[0]*curve.ev(den) % curve.p
                        finite_checks += 1
                    else:
                        assert reduced is None or public[0] == reduce_point(curve, anchor)[0]
                    assert difference_order(num, den, anchor) == j
                    keep = [a for a in anchors if difference_order(num, den, a) >= j]
                    assert anchor in keep
                    branch_sizes[j].append(len(keep))
                    shell = [other for other in keep if difference_order(num, den, other) == j]
                    assert anchor in shell
                    shell_sizes[j][len(shell)] += 1
    print("independent finite additions checked", finite_checks)
    for j, sizes in branch_sizes.items():
        assert set(sizes) == ({2} if j <= 2 else {1})
        total = len(sizes)
        expected = {2: total} if j < 2 else {1: total}
        if j == 2:
            expected = {1: total//2, 2: total//2}
        assert shell_sizes[j] == expected
        print("depth", j, "disk sizes", set(sizes), "exact shell sizes", dict(shell_sizes[j]))


if __name__ == '__main__':
    run()
