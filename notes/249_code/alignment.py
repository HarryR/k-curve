"""Estimate survival of a fixed CM-invariant comparison along uncorrected toy walks."""
from __future__ import annotations

from importlib import import_module
from random import Random

from draft.base import Point
from draft.cm_transfer import CMTransfer

matched = import_module("notes.238_code.matched")
affine_sample = import_module("notes.238_code.compare").affine_sample


def survival(codec: CMTransfer, trials: int, depth: int, seed: int) -> tuple[list[int], list[int]]:
    source, target = codec.source, codec.target
    rng = Random(seed)
    modulus = target.p
    scale = pow(target.b, -1, modulus)

    def reading(point: Point) -> int:
        assert point is not None
        return pow(point[0], 3, modulus) * scale % modulus

    def close(left: int, right: int) -> bool:
        gap = abs(left - right)
        return 4 * min(gap, modulus - gap) <= modulus

    # Use the same source trajectory in both comparisons. Keep the partner
    # fixed for the entire walk, including in the independent-start control.
    counts = ([0] * depth, [0] * depth)
    for _ in range(trials):
        x = affine_sample(source, rng)
        other = affine_sample(source, rng)
        starts = [codec.encode(t)[0] for t in (x, other)]
        active = [True, True]
        for j in range(depth):
            x = source.add(x, x)
            actual = reading(codec.encode(x)[0])
            for i, point in enumerate(starts):
                if active[i]:
                    starts[i] = target.add(point, point)
                    active[i] = close(actual, reading(starts[i]))
                    counts[i][j] += int(active[i])
            if not any(active):
                break
    return counts


def run(samples: int, seed: int, length: int = 8) -> None:
    totals = [[0] * length for _ in range(2)]
    print(f"{samples} trials per direction, cumulative counts at steps 1 to {length}")
    for name in matched.PAIRS:
        cover = matched.matched_cover(name)
        for reverse in (False, True):
            codec = CMTransfer(cover.pair, reverse=reverse)
            result = survival(codec, samples, length, seed * codec.source.order)
            print(name, "reverse" if reverse else "forward", *result)
            for total, row in zip(totals, result):
                for j, count in enumerate(row):
                    total[j] += count
    print("total", *totals)


if __name__ == "__main__":
    run(4096, 249)
    run(16384, 250)
