"""Exact algebraic block tests on the source curve and pairing target."""
from argparse import ArgumentParser
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from random import Random
import sys
from time import perf_counter

from sympy import Poly, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import CMTrace, Curve, TorsionNavigator
from draft.base import Point


VARIABLE = symbols("x")


@dataclass
class SourceBlocks:
    curve: Curve
    negative_offsets: list[Point]
    high_scalars: dict[Point, set[int]]
    high_abscissae: set[int]
    offsets_by_abscissa: dict[int, list[int]]
    identity_offsets: set[int]
    low_polynomial: Poly

    def candidate_offsets(self, query: Point) -> set[int]:
        """Return the offsets that survive the abscissa test."""
        if not self.curve.on_curve(query):
            raise ValueError("query must lie on the curve")
        if query is None:
            return {d for d, point in enumerate(self.negative_offsets) if point in self.high_scalars}
        p, b = self.curve.p, self.curve.b
        q = query[0] % p
        resultant = Poly(1, VARIABLE, modulus=p)
        for h in self.high_abscissae:
            s3 = Poly.from_list([(h - q)**2, -2 * q * h * (h + q) - 4 * b,
                                 (h * q)**2 - 4 * b * (h + q)], VARIABLE, modulus=p)
            resultant = (resultant * s3).rem(self.low_polynomial)
        common = self.low_polynomial.gcd(resultant)
        offsets = {d for x, digits in self.offsets_by_abscissa.items()
                   if common.eval(x) == 0 or (None in self.high_scalars and x == q)
                   for d in digits}
        if q in self.high_abscissae:
            offsets.update(self.identity_offsets)
        return offsets

    def signed_matches(self, query: Point, offsets: Iterable[int]) -> dict[int, tuple[int, ...]]:
        """Verify offsets in the source group and report their matching scalars."""
        if not self.curve.on_curve(query):
            raise ValueError("query must lie on the curve")
        if query is not None:
            query = query[0] % self.curve.p, query[1] % self.curve.p
        matches = {}
        for d in sorted(offsets):
            if not 0 <= d < len(self.negative_offsets):
                raise ValueError("offset outside the precomputed block")
            residual = self.curve.add(query, self.negative_offsets[d])
            if residual in self.high_scalars:
                matches[d] = tuple(sorted((scalar + d) % self.curve.order
                                          for scalar in self.high_scalars[residual]))
        return matches

    def recover(self, query: Point) -> dict[int, tuple[int, ...]]:
        """Return matching scalars by offset, or an empty dict for a subtree miss."""
        return self.signed_matches(query, self.candidate_offsets(query))


def precompute_source(curve: Curve, generator: Point, seed_scalars: Iterable[int], *,
                      width: int, high_length: int) -> SourceBlocks:
    """Index [width * (s + j) + d]G for seeds s, 0 <= j < high_length, 0 <= d < width."""
    if width < 1 or high_length < 1:
        raise ValueError("width and high_length must be positive")
    if generator is None or not curve.on_curve(generator):
        raise ValueError("generator must be a nonidentity point on the curve")
    generator = generator[0] % curve.p, generator[1] % curve.p

    high_step = curve.mul(width, generator)
    high_scalars = defaultdict(set)
    for seed in seed_scalars:
        scalar = width * seed % curve.order
        point = curve.mul(scalar, generator)
        for _ in range(high_length):
            high_scalars[point].add(scalar)
            point = curve.add(point, high_step)
            scalar = (scalar + width) % curve.order

    negative_offsets = []
    offsets_by_abscissa = defaultdict(list)
    identity_offsets = set()
    negative_step = curve.mul(-1, generator)
    point = None
    for d in range(width):
        negative_offsets.append(point)
        if point is None:
            identity_offsets.add(d)
        else:
            offsets_by_abscissa[point[0]].append(d)
        point = curve.add(point, negative_step)

    low_polynomial = Poly(1, VARIABLE, modulus=curve.p)
    for x in offsets_by_abscissa:
        low_polynomial *= Poly.from_list([1, -x], VARIABLE, modulus=curve.p)
    return SourceBlocks(curve, negative_offsets, dict(high_scalars),
                        {point[0] for point in high_scalars if point is not None},
                        dict(offsets_by_abscissa), identity_offsets, low_polynomial)


def source_fixture() -> tuple[Curve, tuple[int, int]]:
    curve = Curve.toy(12043, 5)
    squares = {y * y % curve.p: y for y in range(curve.p)}
    generator = next((x, squares[rhs]) for x in range(curve.p)
                     if (rhs := (x**3 + curve.b) % curve.p) in squares)
    return curve, generator


def check_source() -> None:
    curve, generator = source_fixture()
    width = 27
    rng = Random(62)
    seeds = rng.sample(range(curve.order // width**2), 7)
    index = precompute_source(curve, generator, (width * seed for seed in seeds),
                              width=width, high_length=width)
    truth = {width * (width * seed + upper) + lower: lower
             for seed, upper, lower in product(seeds, range(width), range(width))}
    inside = rng.sample(sorted(truth), 24)
    outside = rng.sample(sorted(set(range(curve.order)) - truth.keys()), 24)
    cases = inside + outside
    queries = [curve.mul(a, generator) for a in cases]
    started = perf_counter()
    candidates = [index.candidate_offsets(query) for query in queries]
    algebra_time = perf_counter() - started
    started = perf_counter()
    direct = [index.signed_matches(query, range(width)) for query in queries]
    lookup_time = perf_counter() - started
    for a, query, kept, expected in zip(cases, queries, candidates, direct):
        assert expected.keys() <= kept
        assert index.signed_matches(query, kept) == expected == ({truth[a]: (a,)} if a in truth else {})
    assert index.recover(None) == index.signed_matches(None, range(width))
    print(f"Source order {curve.order}, {len(index.high_scalars)} high states, {width} offsets")
    print(f"S3 candidates average {sum(map(len, candidates[:24])) / 24:.2f} inside, "
          f"{sum(map(len, candidates[24:])) / 24:.2f} outside, with zero true offsets excluded")
    print(f"48 queries: algebraic support {algebra_time:.3f} s, direct membership {lookup_time:.3f} s")


def check_target() -> None:
    cm = CMTrace(TorsionNavigator(Curve.toy(103, 5)))
    target = cm.nav.weil(cm.nav.G, cm.Q)
    zero, one = cm.F.zero(), cm.F.one()
    width = 9
    stride = target**width
    length = 4
    coefficients = [one]
    for seed in (0, 1):
        start = stride**(length * seed)
        # Coefficients of the geometric run, in descending order.
        run = [one]
        for k in range(1, length + 1):
            run.append(-run[-1] * start * stride**(k - 1) * (one - stride**(length - k + 1))
                       * (one - stride**k).inv())
        combined = [zero] * (len(coefficients) + length)
        for i, coefficient in enumerate(coefficients):
            for j, run_coefficient in enumerate(reversed(run)):
                combined[i + j] += coefficient * run_coefficient
        coefficients = combined

    # Enumerate the high states only in the independent membership check.
    high = {stride**k for k in range(2 * length)}
    ratio = target.inv()
    chirp = [ratio**(s * (s - 1) // 2) for s in range(width + len(coefficients) - 1)]
    inverse = [factor.inv() for factor in chirp[:max(len(coefficients), width)]]
    for exponent in range(cm.ell):
        query = target**exponent
        weighted = [c * query**k * inverse[k] for k, c in enumerate(coefficients)]
        outputs = [inverse[d] * sum((c * chirp[d + k] for k, c in enumerate(weighted)), zero)
                   for d in range(width)]
        matches = {d for d, value in enumerate(outputs) if value.is_zero()}
        block_value = one
        for value in outputs:
            block_value *= value
        collapsed = ratio**(len(high) * width * (width - 1) // 2)
        for offset in range(width * len(high)):
            collapsed *= query - target**offset
        assert collapsed == block_value
        assert matches == {d for d in range(width) if query * ratio**d in high}
        assert matches == ({exponent % width} if exponent < width * len(high) else set())
    print(f"Target order {cm.ell}: exact geometric batch on all {cm.ell} elements, "
          f"degree {len(coefficients) - 1}, {width} outputs per query")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="run the source and pairing reference checks")
    parser.add_argument("--width", type=int, default=27, help="number of low offsets")
    parser.add_argument("--high-length", type=int, default=27, help="high states per seed")
    parser.add_argument("--seed-count", type=int, default=7, help="number of sampled high runs")
    parser.add_argument("--rng-seed", type=int, default=62, help="make the demo sampling reproducible")
    parser.add_argument("--inside", action="store_true", help="sample within the generated subtree")
    args = parser.parse_args()
    if args.check:
        check_source()
        check_target()
        return

    curve, generator = source_fixture()
    width, high_length = args.width, args.high_length
    if width < 1 or high_length < 1 or args.seed_count < 1:
        parser.error("width, high-length and seed-count must be positive")
    block_size = width * high_length
    blocks = curve.order // block_size
    if args.seed_count > blocks:
        parser.error(f"this toy fixture fits at most {blocks} disjoint blocks of size {block_size}")

    rng = Random(args.rng_seed)
    seeds = [high_length * block for block in rng.sample(range(blocks), args.seed_count)]
    started = perf_counter()
    index = precompute_source(curve, generator, seeds, width=width, high_length=high_length)
    elapsed = perf_counter() - started
    print(f"Precompute: {len(seeds)} seeds, {len(index.high_scalars)} high points, "
          f"{width} offsets in {elapsed:.4f} s")
    print(f"Generated coverage: {len(seeds) * block_size}/{curve.order} points")

    scalar = (width * rng.choice(seeds) + rng.randrange(block_size) if args.inside
              else rng.randrange(curve.order))
    query = curve.mul(scalar, generator)
    started = perf_counter()
    candidates = index.candidate_offsets(query)
    matches = index.signed_matches(query, candidates)
    elapsed = perf_counter() - started
    recovered = sorted({a for scalars in matches.values() for a in scalars})
    covered = scalar // block_size in {s // high_length for s in seeds}
    assert recovered == ([scalar] if covered else [])
    print(f"Postcompute: {len(candidates)}/{width} offsets passed the abscissa test "
          f"in {elapsed:.4f} s including signed verification")
    print(f"Recovered scalars: {recovered}" if recovered else "Point is outside the generated subtree")
    print(f"Demo ground truth: {scalar}")


if __name__ == "__main__":
    main()
