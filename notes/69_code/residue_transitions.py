"""Compare local child-label transitions and their two-digit compositions."""
from __future__ import annotations

from collections import Counter, defaultdict
from math import log2
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "67_code"))

from residue_tree import projective_label

from draft.curve import Curve
from draft.eisenstein import TAU, W, Eis
from draft.frame import Frame


def angular_sector(lift: Eis) -> int:
    phase = lift**6
    for wedge in range(6):
        if 0 <= phase.b < phase.a:
            return 2 * wedge + int(2 * phase.b >= phase.a)
        phase *= -W  # rotate back by 60 degrees
    raise ValueError("angular sector requires a nonzero lift")


def point_labels(curve: Curve, points: list) -> dict[str, list]:
    labels = defaultdict(list)
    for point in points:
        if point is None:
            for name in ("CF tau^2", "H6(x)", "field sextic (x,y)", "coordinate mod 3", "CF + H6(x)"):
                labels[name].append(None)
            continue
        frame = Frame.from_xy(curve, point)
        a, _, c, _ = frame.fold()
        cf = projective_label(a, c, TAU, 2)
        x, y = point
        angular = angular_sector(curve.lift(x)) if x else None
        labels["CF tau^2"].append(cf)
        labels["H6(x)"].append(angular)
        labels["field sextic (x,y)"].append((curve.chi(x, 6), curve.chi(y, 6)))
        labels["coordinate mod 3"].append((x % 3, y % 3))
        labels["CF + H6(x)"].append((cf, angular))
    labels["scalar mod 12 (control)"] = [a % 12 for a in range(len(points))]
    return labels


def transition(pairs: list[tuple]) -> dict:
    table = defaultdict(set)
    for x, y in pairs:
        table[x].add(y)
    return table


def held_out_gain(labels: list, train: list[int], test: list[int], radix: int, offset: int) -> float:
    marginal = Counter(labels[radix * a + offset] for a in train)
    conditional = defaultdict(Counter)
    for a in train:
        conditional[labels[a]][labels[radix * a + offset]] += 1
    bins = len(set(labels))
    gain = 0.0
    for a in test:
        y = labels[radix * a + offset]
        baseline = (marginal[y] + 1 / bins) / (len(train) + 1)
        counts = conditional[labels[a]]
        predicted = (counts[y] + 16 * baseline) / (counts.total() + 16)
        gain += log2(predicted / baseline)
    return gain / len(test)


def composed_support(labels: list, parents: list[int], e: int, d: int) -> dict:
    first = transition([(labels[a], labels[3 * a + e]) for a in parents])
    second = transition([(labels[3 * a + e], labels[9 * a + 3 * e + d]) for a in parents])
    return {x: set().union(*(second[y] for y in middle)) for x, middle in first.items()}


def exact_support(labels: list, parents: list[int], e: int, d: int) -> tuple[float, float]:
    direct = transition([(labels[a], labels[9 * a + 3 * e + d]) for a in parents])
    composed = composed_support(labels, parents, e, d)
    assert all(direct[x] <= composed[x] for x in direct)
    marginal = set().union(*direct.values())
    denominator = len(parents) * len(marginal)
    return (sum(len(direct[labels[a]]) for a in parents) / denominator,
            sum(len(composed[labels[a]]) for a in parents) / denominator)


def held_out_support_recall(labels: list, train: list[int], test: list[int], e: int, d: int) -> float:
    support = composed_support(labels, train, e, d)
    return sum(labels[9 * a + 3 * e + d] in support.get(labels[a], ()) for a in test) / len(test)


def check_curve(p: int, b: int) -> None:
    curve = Curve.toy(p, b)
    squares = {y * y % p: y for y in range(p)}
    generator = next((x, squares[rhs]) for x in range(p)
                     if (rhs := (x**3 + b) % p) in squares)
    points = [None]
    for _ in range(curve.order - 1):
        points.append(curve.add(points[-1], generator))
    assert len(set(points)) == curve.order and curve.add(points[-1], generator) is None

    # The scalar indices are ground truth for T_e and T_d o T_e on these windows.
    count = curve.order // 9
    windows = [list(range(i * count // 4, (i + 1) * count // 4)) for i in range(4)]
    splits = []
    rng = Random(62)
    for window in windows:
        train = rng.sample(window, len(window) // 2)
        splits.append((train, sorted(set(window) - set(train))))

    print(f"order {curve.order}, {count} parents in four disjoint windows")
    print("label                   one-digit gain  two-digit gain   direct support   composed support   seed recall")
    for name, labels in point_labels(curve, points).items():
        gains = []
        for radix in (3, 9):
            scores = [held_out_gain(labels, train, test, radix, d)
                      for train, test in splits for d in range(radix)]
            gains.append(sum(scores) / len(scores))
        supports = [exact_support(labels, window, e, d) for window in windows
                    for e in range(3) for d in range(3)]
        direct, composed = (sum(column) / len(supports) for column in zip(*supports))
        recalls = [held_out_support_recall(labels, train, test, e, d) for train, test in splits
                   for e in range(3) for d in range(3)]
        recall = sum(recalls) / len(recalls)
        if name.startswith("scalar"):
            assert direct == composed and recall == 1 and min(gains) > 0
        print(f"{name:23} {gains[0]:+8.3f} bits {gains[1]:+8.3f} bits"
              f" {direct:13.1%} {composed:16.1%} {recall:13.1%}")


if __name__ == "__main__":
    check_curve(12043, 5)
    check_curve(25057, 5)
