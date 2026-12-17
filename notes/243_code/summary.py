"""Report the rounding sensitivity and compare the paired integer counts."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from math import log2, sqrt
from pathlib import Path
from typing import NamedTuple

if __package__:
    from .windows import schedule
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from windows import schedule

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "241_code"))
from frontier import shape


class Floor(NamedTuple):
    quotients: int
    steps: int
    dimension: int
    rank: int
    query_bits: int


def deep_group(bits: int) -> Floor | None:
    """One all-middle-zero group, assuming full prime order r >= 2^(bits-2)."""
    par = shape(bits, 2)
    place, scale = 0, 1
    while 3*(scale*par.Y)**2 <= 1 << (bits-2):
        scale *= par.Y
        place += 1
    if place == 0:
        return None
    # A lower bound on the number of steps, even at unit length and zero precision.
    short = schedule((1,)*place, 0, 0)
    dimension = place*(6*par.g+3)+short.added_dimension
    rank = 2*dimension
    return Floor(place, short.steps, dimension, rank, 2*rank)


def report(bits: list[int]) -> None:
    print("bits d g leading rounded remaining_coefficient")
    for b in bits:
        p = shape(b, 2)
        # Square roots occur in the local term for odd d. Use log-sum-exp.
        outer, local = 10*log2(p.Y), 6*log2(p.Y)+p.d*log2(p.n)/2
        rounded = max(outer, local)+log2(1+2**(-abs(outer-local)))
        leading = sqrt(6*p.n*log2(p.n))
        print(b, p.d, p.g, f"{leading:.2f}", f"{rounded:.2f}",
              f"{(b/2-rounded)/sqrt(p.n):.2f}")
    print("bits quotients steps dimension rank log2_tie_queries (all lower bounds)")
    for b in bits:
        floor = deep_group(b)
        if floor is not None:
            print(b, *floor)
    with Path(__file__).with_name("audit.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    pairs = list(zip(rows[::2], rows[1::2], strict=True))
    for x, y in pairs:
        if any(x[k] != y[k] for k in ("p", "b", "term", "part")) or int(x["cap"]) >= int(y["cap"]):
            raise ValueError("expected split and original rows for the same group")
    print("stage split_wins pairs min_ratio max_ratio")
    for key in ("proxy_squared", "shared_minimum", "sign_terms", "gaussian_lower"):
        other = "gaussian_upper" if key == "gaussian_lower" else key
        values = [(int(x[key]), int(y[other])) for x, y in pairs]
        ratios = [sqrt(a/b) if key == "proxy_squared" else a/b for a, b in values]
        print(key, sum(a < b for a, b in values), len(pairs),
              f"{min(ratios):.6g}", f"{max(ratios):.6g}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bits", nargs="+", type=int)
    report(parser.parse_args().bits)
