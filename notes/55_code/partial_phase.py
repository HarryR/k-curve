"""Test when a scale-free canonical prefix resolves a marked cubic orbit."""

import sys
from pathlib import Path
from random import Random
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import Curve, Eis, Frame
from draft.eis_canon import IDENTITY_FOLD, Fold, fold_step


def orbit_abscissae(curve: Curve, x: int) -> list[int]:
    reference = min(x * pow(curve.beta, j, curve.p) % curve.p for j in range(3))
    return [reference * pow(curve.beta, j, curve.p) % curve.p for j in range(3)]


def cone_residuals(fold: Fold, orbit: list[Eis], ordinate: Eis) -> list[int]:
    A, _, C, _ = fold
    return [4 * C.norm() * (A * ordinate - C * lift).norm() for lift in orbit]


def sextic_prefix_mask(curve: Curve, fold: Fold, reference: tuple[int, int]) -> tuple[int, ...]:
    """Keep phases compatible with the cone of a supplied canonical prefix."""
    x, y = reference
    phases = []
    for i in range(6):
        lift = curve.lift(x * pow(curve.beta, i, curve.p) % curve.p)
        ordinate = curve.lift((-1)**i * y % curve.p)
        (residual,) = cone_residuals(fold, [lift], ordinate)
        if residual <= 3 * ordinate.norm():
            phases.append(i)
    return tuple(phases)


def report_prefixes(curve: Curve, points: list[tuple[int, int]]) -> None:
    """Compare a prefix cone with an oracle using all three full words."""
    samples = []
    for point in points:
        x, y = point
        if x == 0 or y == 0:
            continue
        orbit = orbit_abscissae(curve, x)
        label = orbit.index(x)
        full_words = [Frame.from_xy(curve, (candidate, y)).address() for candidate in orbit]
        word = full_words[label]
        if len(word) < 2:
            continue
        X = [curve.lift(candidate) for candidate in orbit]
        Y = curve.lift(y)
        Y_norm = Y.norm()
        survivors = set(range(3))
        fold = IDENTITY_FOLD
        first_cone = first_known_length = first_exact = len(word)
        depth_survivors = set(range(3))
        for depth, digit in enumerate(word[:-1], start=1):
            fold = fold_step(fold, digit)
            residuals = cone_residuals(fold, X, Y)
            survivors = {j for j in survivors if residuals[j] <= 3 * Y_norm}
            # If the total length is supplied, truncate the geometric sum.
            tail_power = 3**(len(word) - depth)
            depth_survivors = {j for j in depth_survivors
                               if tail_power**2 * residuals[j] <= 3 * (tail_power - 1)**2 * Y_norm}
            exact = {j for j, candidate_word in enumerate(full_words)
                     if len(candidate_word) >= depth and candidate_word[:depth] == word[:depth]}
            assert label in exact <= survivors and label in depth_survivors
            assert {j for j in exact if len(full_words[j]) == len(word)} <= depth_survivors
            if len(survivors) == 1:
                first_cone = min(first_cone, depth)
            if len(depth_survivors) == 1:
                first_known_length = min(first_known_length, depth)
            if len(exact) == 1:
                first_exact = min(first_exact, depth)
        samples.append((len(word), first_cone, first_known_length, first_exact))

    if not samples:
        print(f"{curve!r}: no eligible points with at least two digits")
        return
    print(f"{curve!r}: {len(samples)} eligible points with at least two digits, "
          f"median total depth {median(depth for depth, *_ in samples):g}")
    for index, name in enumerate(("prefix cone", "cone with length", "exact prefix oracle"), 1):
        early = [row[index] for row in samples if row[index] < row[0]]
        print(f"  {name}: {len(early)}/{len(samples)} early, "
              f"{early.count(1)} on first digit, median early depth "
              f"{median(early) if early else '—'}")


def main() -> None:
    for toy in (Curve.toy(7, 3), Curve.toy(19, 2), Curve.toy(79, 3), Curve.toy(103, 5)):
        report_prefixes(toy, toy.all_points())
    curve = Curve.named("secp256k1")
    base = curve.generator().xy()
    rng = Random(55)
    points = []
    for _ in range(64):
        point = curve.mul(rng.randrange(1, curve.order), base)
        assert point is not None
        points.append(point)
    report_prefixes(curve, points)


if __name__ == "__main__":
    main()
