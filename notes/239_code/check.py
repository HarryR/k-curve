"""Independent finite checks for note 239. Standard library only."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import count, product
from math import isqrt
from typing import Literal

Kind = Literal["G", "E"]
Vector = tuple[int, ...]
Point = tuple[int, int]
Weights = dict[int, F]
Table = dict[Vector, dict[Vector, F]]


def require(ok: bool, data: object) -> None:
    if not ok:
        raise AssertionError(data)


@dataclass(frozen=True)
class Shell:
    kind: Kind
    radix: int
    multiplier: int

    def digits(self, limit: int) -> Iterator[tuple[int, int]]:
        # Both norms dominate (v^2+w^2)/2.
        r = isqrt(2 * limit)
        for v, w in product(range(-r, r + 1), repeat=2):
            j = v*v + w*w - (v*w if self.kind == "E" else 0)
            if j <= limit:
                yield v + self.multiplier*w, j

    def rows(self, width: int, limit: int) -> Iterator[Counter[int]]:
        polys: list[Counter[int]] = [Counter() for _ in range(self.radix)]
        for d, j in self.digits(limit):
            polys[d % self.radix][j] += 1
        for labels in product(range(self.radix), repeat=width):
            row = Counter({0: 1})
            for label in labels:
                row = multiply(row, polys[label], limit)
            yield row

    def direct(self, width: int, weights: Weights) -> Table:
        """Enumerate actual vectors independently of the polynomial products."""
        table: Table = {}
        for choice in product(self.digits(max(weights)), repeat=width):
            degree = sum(j for _, j in choice)
            if degree in weights:
                digit = tuple(x for x, _ in choice)
                key = tuple(x % self.radix for x in digit)
                terms = table.setdefault(key, {})
                terms[digit] = terms.get(digit, F(0)) + weights[degree]
        require(len(table) == self.radix**width, (self, width, len(table)))
        for key, terms in table.items():
            require(sum(terms.values()) == 1, (self, key, terms))
        return table


def multiply(left: Counter[int], right: Counter[int], limit: int) -> Counter[int]:
    out: Counter[int] = Counter()
    for a, x in left.items():
        for b, y in right.items():
            if a+b <= limit:
                out[a+b] += x*y
    return out


def first_weights(counts: Sequence[Counter[int]], limit: int) -> Weights:
    # Each basis vector carries its expansion in the original shell columns.
    basis: dict[int, tuple[list[F], Weights]] = {}
    target = [F(1)] * len(counts)
    weights: Weights = defaultdict(F)
    for j in range(limit+1):
        col = [F(row[j]) for row in counts]
        coeff: Weights = defaultdict(F, {j: F(1)})
        for i, (vec, terms) in basis.items():
            if col[i]:
                scale = col[i]
                col = [x-scale*y for x, y in zip(col, vec)]
                for k, y in terms.items():
                    coeff[k] -= scale*y
        if not any(col):
            continue
        pivot = next(i for i, x in enumerate(col) if x)
        scale = col[pivot]
        vec = [x/scale for x in col]
        terms = {k: y/scale for k, y in coeff.items() if y}
        basis[pivot] = vec, terms
        scale = target[pivot]
        target = [x-scale*y for x, y in zip(target, vec)]
        for k, y in terms.items():
            weights[k] += scale*y
        if not any(target):
            return {k: x for k, x in weights.items() if x}
    raise ValueError(f"No certificate through degree {limit}")


def check_shell(shell: Shell, width: int, limit: int) -> Weights:
    counts = list(shell.rows(width, limit))
    weights = first_weights(counts, limit)
    require(all(sum(row[j]*w for j, w in weights.items()) == 1
                for row in counts), (shell, width))
    if width == 2:
        shell.direct(width, weights)
    print(shell, f"width={width}", " ".join(f"{j}={w}" for j, w in weights.items()))
    return weights


def check_controls() -> None:
    # Published example, shells.tex. These inputs define the external control.
    original = {0: F(1), 2: F(-15), 66: F(1, 3)}
    gaussian = Shell("G", 5, 2)
    gaussian.direct(2, original)
    simple = first_weights(list(gaussian.rows(2, max(original))), max(original))
    eisenstein = Shell("E", 7, 2)
    bad = sum(sum(row[j]*w for j, w in simple.items()) != 1
              for row in eisenstein.rows(2, max(simple)))
    require(bad == 2*(eisenstein.radix-1), bad)
    for k in range(1, 8):
        radix = 4**k+1
        require(not any((u*u+u+1) % radix == 0 for u in range(radix)), radix)
    print("Original certificate passed. Wrong weights failed on", bad, "tuples.")


def expand(y: Vector, radix: int, tables: Sequence[Table]) -> Iterator[tuple[Vector, F]]:
    h = len(tables)
    if not h:
        yield y, F(1)
        return
    key = tuple(x % radix for x in y[:h])
    for d, w in tables[-1][key].items():
        if not w:
            continue
        following = tuple((a-b)//radix for a, b in zip(y, d)) + y[h:]
        rebuilt = tuple(radix*a+b for a, b in zip(following, d)) + following[h:]
        require(rebuilt == y, (rebuilt, y))
        for top, mass in expand(following, radix, tables[:-1]):
            yield top, w*mass


def balanced_top(value: int, radix: int, levels: int) -> int:
    for _ in range(levels):
        value = (value + radix//2)//radix
    return value


def check_carries(shell: Shell, limit: int) -> Counter[str]:
    # Deliberately stress the two boundaries of the balanced digit interval.
    B = shell.radix
    half = B//2
    offsets = (B*(half-1) - B**2*half + B**3, -B*half - B**2, 0)
    width = len(offsets)
    tables: list[Table] = []
    degree = 0
    for h in range(1, width+1):
        weights = check_shell(shell, h, limit)
        degree = max(degree, max(weights))
        tables.append(shell.direct(h, weights))

    radius = isqrt(2*degree-1)+1  # ceil(sqrt(2H))
    allowance = F((1+abs(shell.multiplier))*radius, B-1)
    stats: Counter[str] = Counter()
    for r in product(range(-half, half+1), repeat=width):
        y = tuple(a+b for a, b in zip(r, offsets))
        expected = tuple(balanced_top(a, B, width-i) for i, a in enumerate(y))
        paths = list(expand(y, B, tables))
        require(sum(w for _, w in paths) == 1, y)
        for top, _ in paths:
            for i, z in enumerate(top):
                bound = F(abs(y[i]), B**(width-i)) + allowance
                require(abs(z) <= bound, (y, top))
        stats["targets"] += 1
        stats["negative"] += any(w < 0 for _, w in paths)
        stats["distinct_tops"] += len({t for t, _ in paths}) > 1
        stats["one_top_fails"] += sum(w for t, w in paths if t == expected) != 1
    require(stats["targets"] == B**width, stats)
    print("Three levels", dict(stats))
    return stats


def is_prime(n: int) -> bool:
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


@dataclass(frozen=True)
class Curve:
    p: int
    b: int
    points: frozenset[Point]

    @property
    def order(self) -> int:
        return len(self.points)+1


def curves(lower: int, upper: int, constant: int | None = None) -> Iterator[Curve]:
    """Yield the first b per prime order per split field, or one requested b."""
    for p in range(lower, upper+1):
        if p <= 3 or p % 3 != 1 or not is_prime(p):
            continue
        roots: dict[int, list[int]] = defaultdict(list)
        for y in range(p):
            roots[y*y % p].append(y)
        seen: set[int] = set()
        for b in range(1, p) if constant is None else (constant,):
            if not 0 < b < p:
                continue
            points = frozenset((x, y) for x in range(p)
                               for y in roots.get((x**3+b) % p, []))
            curve = Curve(p, b, points)
            if curve.order > 3 and curve.order not in seen and is_prime(curve.order):
                seen.add(curve.order)
                yield curve


def check_curve(curve: Curve) -> int:
    p, points = curve.p, curve.points
    rho = next(a for a in range(2, p) if (a*a+a+1) % p == 0)
    turns = tuple(pow(rho, i, p) for i in range(3))
    matches = 0
    for x, y in points:
        orbit = {(a*x % p, s*y % p) for a in turns for s in (-1, 1)}
        require(len(orbit) == 6 and orbit <= points, orbit)
        m = 3*x*x*pow(2*y, -1, p) % p
        X = (m*m-2*x) % p
        twice = X, (m*(x-X)-y) % p
        require(twice in points, twice)
        matches += twice == (rho*x % p, y)
    # A match implies [2^2+2+1]P = O. For order seven either
    # orientation can be chosen, so check constancy instead.
    require(matches == 0 or (curve.order == 7 and matches == len(points)), matches)
    print(f"p={p} b={curve.b} order={curve.order} rho={rho} "
          f"affine={len(points)} doubling_matches={matches}")
    return matches


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    fields = parser.add_mutually_exclusive_group()
    fields.add_argument("--field", type=int, help="single toy field prime")
    fields.add_argument("--bits", type=int, default=8, help="toy field bit length (default 8)")
    parser.add_argument("--constant", type=int, help="select b in y^2=x^3+b with --field")
    parser.add_argument("--limit", type=int, default=32, help="shell degree search ceiling")
    args = parser.parse_args()
    if args.constant is not None and args.field is None:
        parser.error("--constant requires --field")
    if args.bits < 3 or args.limit < 1:
        parser.error("need at least three bits and a positive degree ceiling")
    if args.field is None:
        lower, upper = 1 << (args.bits-1), (1 << args.bits)-1
    else:
        lower = upper = args.field
    found = False
    for curve in curves(lower, upper, args.constant):
        check_curve(curve)
        found = True
    if not found:
        parser.error("no split prime field with a nonsingular prime-order fixture (order > 3)")

    check_controls()
    # Fixed comparison cases from the tables in note 239.
    for u in (2, 4):
        check_shell(Shell("G", u*u+1, u), 2, args.limit)
        check_shell(Shell("E", u*u+u+1, u), 2, args.limit)
    check_shell(Shell("E", 5, 2), 2, args.limit)
    check_shell(Shell("E", 7, 2), 3, args.limit)
    shared = next(n for n in count(2) if n % 12 == 1 and is_prime(n))
    gaussian = Shell("G", shared, next(u for u in range(shared) if (u*u+1) % shared == 0))
    eisenstein = Shell("E", shared, next(u for u in range(shared) if (u*u+u+1) % shared == 0))
    for width in (2, 3):
        check_shell(gaussian, width, args.limit)
    check_carries(eisenstein, args.limit)


if __name__ == "__main__":
    main()
