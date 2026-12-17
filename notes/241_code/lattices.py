"""Balanced Eisenstein carries and rational lower bounds on Gaussian shell cutoffs."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from pathlib import Path

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "240_code"))
from shells import coordinate_polynomials, shell_tables
from toy import require

Pair = tuple[int, int]


def norm(t: Pair) -> int:
    x, y = t
    return x*x-x*y+y*y


def inside(t: Pair, B: int) -> bool:
    x, y = t
    return max(abs(2*x-y), abs(2*y-x), abs(x+y)) < B


def carry_gap(B: int, d: Pair, e: Pair) -> int:
    """Transfer one real unit of carry between adjacent digits."""
    return norm((d[0]+B, d[1])) + norm((e[0]-1, e[1])) - norm(d) - norm(e)


def digit_check(B: int) -> tuple[int, int, int, int]:
    if B < 3 or B % 2 == 0 or B % 3 == 0:
        raise ValueError("expected a radix coprime to six")
    # Count the lattice points by vertical slices. Never form digit words.
    h = (B-1)//2
    total = 0
    for x in range(-2*h, 2*h+1):
        lo = max(2*x-2*h, (x-2*h+1)//2, -2*h-x)
        hi = min(2*x+2*h, (x+2*h)//2, 2*h-x)
        total += max(0, hi-lo+1)
    ties = B*B-total
    # Check the open face 2x-y=B. The other five follow by unit rotation.
    # Subtract the outward unit to move into the strict interior.
    face = 0
    for x in range(B+1):
        y = 2*x-B
        if max(abs(2*y-x), abs(x+y)) < B:
            require(inside((x-1, y), B), (B, x, y))
            face += 1
    require(ties == 3*face == (B+1 if B % 3 == 2 else B-1), (B, total))
    require(not inside((-h, 1), B) and norm((-h, 1)) == norm((h+1, 1)), B)
    edge = carry_gap(B, (-h, 1), (h, 0))
    require(edge == 2-B, (B, edge))
    require(carry_gap(B, (-h, 1), (1, 1)) == 0, B)
    require(inside((-h, 0), B) and inside((h, 0), B), B)
    good = carry_gap(B, (-h, 0), (h, 0))
    bad = carry_gap(B, (-h, h), (h, -h))
    require(good == 2 and 2*bad == 5-B*B, (B, good, bad))
    return ties, good, edge, bad


def parity_ranks(B: int, cutoff: int, width: int) -> list[int]:
    """Rank of [truncated products | 1] over F_2, one width at a time.

    A row is a bit polynomial plus its augmentation bit. Extension by a
    fixed factor is linear on augmented rows, so only a basis is propagated.
    Full column rank gives an odd square minor, also nonzero over Q.
    """
    if width < 1 or cutoff < 0:
        raise ValueError("invalid shell dimensions")
    multipliers = tuple(tuple(j for j, x in enumerate(row) if x & 1)
                        for row in coordinate_polynomials(B, cutoff))
    flag = 1 << (cutoff+1)
    basis = {1: flag | 1}
    ranks = []
    for _ in range(width):
        pivots: dict[int, int] = {}
        for parent in basis.values():
            for shifts in multipliers:
                row = 0
                for j in shifts:
                    row ^= parent << j
                row = (row & (flag-1)) | (parent & flag)
                while row:
                    lead = row & -row
                    if lead not in pivots:
                        pivots[lead] = row
                        break
                    row ^= pivots[lead]
            if len(pivots) == cutoff+2:
                break
        basis = pivots
        ranks.append(len(basis))
        if len(basis) == cutoff+2:
            break
    return ranks


def report(B: int, width: int, cutoff: int, exact: bool) -> None:
    ties, good, edge, bad = digit_check(B)
    print(f"B={B} tied_classes={ties} interior_gap={good} edge_gap={edge} square_gap={bad}")
    ranks = parity_ranks(B, cutoff, width)
    print(f"H={cutoff} ranks={ranks} columns={cutoff+2}")
    if ranks[-1] == cutoff+2:
        print(f"Certified H_min({B},{len(ranks)}) >= {cutoff+1}")
    else:
        print("Parity test inconclusive.")
    if exact:
        for table in shell_tables(B, width):
            last = max(i for i, x in enumerate(table.numerators) if x)
            print(f"B={B} h={table.width} rank={table.rank} H_min={last}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("radix", type=int, help="Gaussian digit modulus A²+1 for even A")
    parser.add_argument("width", type=int, help="maximum product width")
    parser.add_argument("cutoff", type=int, help="trial degree H for augmented rank")
    parser.add_argument("--exact", action="store_true", help="also run the full rational solve")
    args = parser.parse_args()
    report(args.radix, args.width, args.cutoff, args.exact)
