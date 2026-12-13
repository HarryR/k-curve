"""Compare exact pullback and certified geometric covers of radix blocks."""
from collections import defaultdict
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
import sys

from sympy import sqrt_mod

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import Curve, Eis, Frame
from draft.base import Point


def lift_box(curve: Curve, point: Point, side: int) -> tuple[int, ...] | None:
    if point is None:
        return None
    x, y = map(curve.lift, point)
    return x.a // side, x.b // side, y.a // side, y.b // side


def lift_box_cover(curve: Curve, boxes: set, side: int) -> tuple[set[Point], int]:
    """Enumerate every curve point in the selected canonical lift boxes."""
    if side < 1:
        raise ValueError("box side must be positive")
    points = {None} if None in boxes else set()
    x_boxes = {box[:2] for box in boxes if box is not None}
    for a_box, b_box in x_boxes:
        for a, b in product(range(a_box * side, (a_box + 1) * side),
                            range(b_box * side, (b_box + 1) * side)):
            lift = Eis(a, b)
            x = curve.ev(lift)
            if curve.lift(x) != lift:
                continue
            for y in sqrt_mod((x**3 + curve.b) % curve.p, curve.p, all_roots=True):
                point = x, y
                if lift_box(curve, point, side) in boxes:
                    points.add(point)
    return points, len(x_boxes) * side**2


def report_cover(labels: list, seeds: list[int], descendants: dict[int, int],
                 radix: int, depth: int, name: str) -> set[int]:
    order = len(labels)
    offsets = radix**depth
    moves = [defaultdict(set) for _ in range(radix)]
    for a, label in enumerate(labels):
        for digit, move in enumerate(moves):
            move[label].add(labels[(radix * a + digit) % order])

    initial = {labels[s] for s in seeds}
    base = {a for a, label in enumerate(labels) if label in initial}
    outside = set(range(order)) - descendants.keys()
    pullback_counts = [0] * order
    whole_counts = dict.fromkeys(set(labels), 0)
    composed_counts = whole_counts.copy()
    for digits in product(range(radix), repeat=depth):
        support = initial
        offset = 0
        for digit in digits:
            offset = radix * offset + digit
            support = set().union(*(moves[digit][label] for label in support))
        image = {(offsets * a + offset) % order for a in base}
        whole_labels = {labels[a] for a in image}
        assert whole_labels <= support
        assert all((offsets * s + offset) % order in image for s in seeds)
        for a in image:
            pullback_counts[a] += 1
        for label in whole_labels:
            whole_counts[label] += 1
        for label in support:
            composed_counts[label] += 1

    print(f"{name}: parent cover {len(base) / order:.2%} of the line")
    for method, counts in (
        ("inverse region test", pullback_counts),
        ("whole-block region", [whole_counts[label] for label in labels]),
        ("per-digit regions", [composed_counts[label] for label in labels]),
    ):
        assert all(counts[a] for a in descendants)
        retained = sum(counts[a] for a in descendants) / (len(descendants) * offsets)
        worst = max(counts[a] for a in descendants) / offsets
        rejected = sum(counts[a] == 0 for a in outside) / len(outside)
        print(f"  {method:20} mean kept {retained:6.1%}, worst {worst:6.1%}, outside rejected {rejected:6.1%}")
    return base


def report_lift_envelopes(curve: Curve, generator: Point, points: list[Point],
                          covered: set[Point], side: int, descendants: dict[int, int],
                          offsets: int) -> None:
    """Bound each transported seed box by one axis-aligned envelope."""
    lifts = {point: lift_box(curve, point, 1) for point in points}
    seed_boxes = defaultdict(list)
    for point in covered:
        seed_boxes[lift_box(curve, point, side)].append(curve.mul(offsets, point))

    counts = dict.fromkeys(points, 0)
    point_set = set(points)
    for d in range(offsets):
        shift = curve.mul(d, generator)
        represented = set()
        for scaled in seed_boxes.values():
            image = {curve.add(point, shift) for point in scaled}
            assert image <= point_set
            if None in image:
                represented.add(None)
            coordinates = [lifts[point] for point in image if point is not None]
            if coordinates:
                bounds = [(min(axis), max(axis)) for axis in zip(*coordinates)]
                represented.update(point for point, lift in lifts.items() if lift is not None
                                   and all(lo <= value <= hi for value, (lo, hi) in zip(lift, bounds)))
            assert image <= represented
        assert all(points[a] in represented for a, digit in descendants.items() if digit == d)
        for point in represented:
            counts[point] += 1

    retained = sum(counts[points[a]] for a in descendants) / (len(descendants) * offsets)
    worst = max(counts[points[a]] for a in descendants) / offsets
    outside = set(range(len(points))) - descendants.keys()
    rejected = sum(counts[points[a]] == 0 for a in outside) / len(outside)
    print(f"  {'lift envelopes':20} mean kept {retained:6.1%}, worst {worst:6.1%}, outside rejected {rejected:6.1%}")


def check_curve(p: int, b: int) -> None:
    curve = Curve.toy(p, b)
    order = curve.order
    squares = {y * y % p: y for y in range(p)}
    generator = next((x, squares[rhs]) for x in range(p)
                     if (rhs := (x**3 + b) % p) in squares)
    points = [None]
    for _ in range(order - 1):
        points.append(curve.add(points[-1], generator))
    assert len(set(points)) == order and curve.add(points[-1], generator) is None
    radix, depth = 3, 3
    offsets = radix**depth
    seeds = Random(72).sample(range(order // offsets), 7)
    descendants = {offsets * s + d: d for s, d in product(seeds, range(offsets))}
    words = [Frame.from_xy(curve, point).address() for point in points]
    side = 2 * isqrt(isqrt(p)) - 4
    boxes = [lift_box(curve, point, side) for point in points]
    print(f"line order {order}: generated coverage {len(descendants) / order:.2%}")
    for depth_limit in (1, 2):
        labels = [tuple(word[:depth_limit]) if point is not None else None
                  for point, word in zip(points, words)]
        report_cover(labels, seeds, descendants, radix, depth, f"CF prefix depth {depth_limit}")
    base = report_cover(boxes, seeds, descendants, radix, depth, f"lift boxes, side {side}")
    covered, tested = lift_box_cover(curve, {boxes[s] for s in seeds}, side)
    assert covered == {points[a] for a in base}
    report_lift_envelopes(curve, generator, points, covered, side, descendants, offsets)
    print(f"  local lift enumeration verified: {tested} candidate x lifts, {len(covered)} curve points")


if __name__ == "__main__":
    check_curve(2089, 7)
    check_curve(12043, 5)
