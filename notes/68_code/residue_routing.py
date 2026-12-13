"""Toy routing of unseen descendants under two radix-three permutations."""
from __future__ import annotations

from collections import defaultdict
from math import isqrt
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "67_code"))

from residue_tree import projective_label

from draft.curve import Curve
from draft.eisenstein import TAU, Eis
from draft.frame import Frame


def public_labels(curve: Curve, points: list) -> dict[str, list]:
    labels = defaultdict(list)
    for point in points:
        frame = Frame.from_xy(curve, point)
        word = frame.address()
        labels["CF first digit"].append(tuple(word[:1]) if point else None)
        a, _, c, _ = frame.fold() if point else (None,) * 4
        for name, prime, depth in (("tau^2", TAU, 2), ("tau^4", TAU, 4),
                                   ("2^2", Eis(2), 2), ("2^3", Eis(2), 3)):
            label = projective_label(a, c, prime, depth) if point else None
            labels[f"CF {name}"].append(label)
        labels["(x,y) mod 4"].append(tuple(v % 4 for v in point) if point else None)
        labels["(x,y) mod 8"].append(tuple(v % 8 for v in point) if point else None)
        labels["exact point"].append(point)
    return labels


def summarize(masks: dict[int, int], held_out: dict[int, int], outside: set[int]) -> str:
    recall = sum(bool(masks[a] & (1 << d)) for a, d in held_out.items()) / len(held_out)
    survivors = sum(masks[a].bit_count() for a in held_out) / len(held_out)
    rejected = sum(masks[a] == 0 for a in outside) / len(outside)
    return f"{recall:6.1%} {survivors:5.2f} {rejected:6.1%}"


def check_curve(p: int, b: int) -> None:
    curve = Curve.toy(p, b)
    order = curve.order
    assert all(order % d for d in range(2, isqrt(order) + 1))
    squares = {y * y % p: y for y in range(p)}
    generator = next((x, squares[rhs]) for x in range(p)
                     if (rhs := (x**3 + b) % p) in squares)
    points = [curve.mul(a, generator) for a in range(order)]
    assert len(set(points)) == order

    width = 3**2
    parents = range(order // (2 * width))
    seeds = set(Random(62).sample(list(parents), len(parents) // 2))
    generated = {width * a + d: d for a in parents for d in range(width)}
    held_out = {a: d for a, d in generated.items() if a // width not in seeds}
    outside = set(range(order)) - generated.keys()
    negative_offsets = [curve.mul(-d, generator) for d in range(width)]
    by_point = {point: a for a, point in enumerate(points)}
    # Indices are simulator bookkeeping. The inverse moves act on public points.
    inv = pow(width, -1, order)
    inverse_parents = [[by_point[curve.mul(inv, curve.add(point, offset))]
                        for offset in negative_offsets] for point in points]
    assert all(inverse_parents[a][d] == a // width for a, d in generated.items())

    print(f"order {order}: {len(seeds)} seeds, {len(held_out)} held-out descendants, {len(outside)} outside")
    print("label            | seed forward support  | seed inverse support  | full inverse support")
    print("each column      | recall  left outside | recall  left outside | recall  left outside")
    for name, labels in public_labels(curve, points).items():
        forward = defaultdict(int)
        for a in seeds:
            for d in range(width):
                forward[labels[width * a + d]] |= 1 << d
        seed_labels = {labels[a] for a in seeds}
        full_labels = {labels[a] for a in parents}
        queries = held_out.keys() | outside
        forward_masks = {a: forward[labels[a]] for a in queries}
        seed_masks = {}
        full_masks = {}
        for a in queries:
            pulled = [labels[i] for i in inverse_parents[a]]
            seed_masks[a] = sum(1 << d for d, label in enumerate(pulled) if label in seed_labels)
            full_masks[a] = sum(1 << d for d, label in enumerate(pulled) if label in full_labels)
        assert all(full_masks[a] & (1 << d) for a, d in held_out.items())
        if name == "exact point":
            assert all(full_masks[a] == 1 << d for a, d in held_out.items())
            assert all(full_masks[a] == 0 for a in outside)
        print(f"{name:16} | {summarize(forward_masks, held_out, outside)}"
              f" | {summarize(seed_masks, held_out, outside)}"
              f" | {summarize(full_masks, held_out, outside)}")


if __name__ == "__main__":
    check_curve(2089, 7)
    check_curve(3001, 13)
