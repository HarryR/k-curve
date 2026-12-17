"""Certify frequency orbit sizes and local cancellation on the matched toys."""
from __future__ import annotations

from importlib import import_module
from math import lcm
from random import Random

from sympy import n_order

from draft.base import Point
from draft.cm_transfer import CMTransfer

matched = import_module("notes.238_code.matched")
affine_sample = import_module("notes.238_code.compare").affine_sample


def check(codec: CMTransfer, mark: Point, trials: int = 32) -> tuple[int, int, int, int]:
    source, target = codec.source, codec.target
    q, p = source.order, target.order
    rng = Random((q << p.bit_length()) + p)

    def transfer(x: Point) -> Point:
        return codec.encode(x)[0]

    def defect(x: Point, y: Point) -> Point:
        images = target.add(transfer(x), transfer(y))
        return target.add(transfer(source.add(x, y)), target.mul(-1, images))

    assert transfer(None) is None and transfer(mark) is not None
    assert defect(mark, mark) is not None  # H(A) = I(A) differs from H(O) = I(O).
    degree = int(n_order(p, q))
    orbit = lcm(degree, 6)
    assert (q - 1) % orbit == 0
    for _ in range(trials):
        x, y, h = (affine_sample(source, rng) for _ in range(3))
        image = transfer(x)
        assert transfer(source.phi(x)) == target.phi(target.phi(image))
        assert transfer(source.mul(-1, x)) == target.mul(-1, image)
        xs = [x, source.add(x, h), source.add(x, source.mul(2, h))]
        ys = [y, source.add(y, h), source.add(y, source.mul(2, h))]

        def cyclic_sum(step: int) -> Point:
            total = None
            for i in range(3):
                total = target.add(total, defect(xs[i], ys[(i + step) % 3]))
            return total

        assert cyclic_sum(1) == cyclic_sum(-1)
        # The mixed difference keeps just the second difference at x+y.
        left = target.add(defect(xs[1], ys[1]), defect(x, y))
        right = target.add(defect(xs[1], y), defect(x, ys[1]))
        z = source.add(x, y)
        d2 = target.add(transfer(z), transfer(source.add(z, source.mul(2, h))))
        d2 = target.add(d2, target.mul(-2, transfer(source.add(z, h))))
        assert target.add(left, target.mul(-1, right)) == d2

    return q, degree, orbit, (q - 1) // orbit


if __name__ == "__main__":
    print("matched toy, reverse, source order, extension degree, orbit size, orbits")
    for name in matched.PAIRS:
        cover = matched.matched_cover(name)
        for reverse in (False, True):
            codec = CMTransfer(cover.pair, reverse=reverse)
            print(name, reverse, *check(codec, cover.marks[int(reverse)]), sep=", ")
