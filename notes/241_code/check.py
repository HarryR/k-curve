"""Check affine CM rotations, shell identities and symbolic interpolation bounds."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import accumulate
from math import gcd, isqrt, lcm, prod
from pathlib import Path

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "240_code"))
from groups import Group, groups, node_count, shifted_pairs
from manuscript import Parameters, Sphere, chain, prepare
from nets import FixedNet
from shells import Vector, shell_bound, shell_tables, solve
from toy import Toy, models, require


def extension(q: int, nodes: int) -> int:
    degree, size = 1, q
    while size <= nodes:
        size *= q
        degree += 1
    return degree


def phase(ends: Vector, i: int) -> int:
    return ((2*sum(a*a for a in ends)-1)*(i*i+i+1)
            + 2*sum(ends)*(2*i+1)+3) % 6


def separate(curve: Toy) -> Vector:
    """Put one high-place unit first, then split it using at most four new ends."""
    links = list(chain(curve))
    original = tuple(link.end for link in links)
    if len({phase(original, i) for i in range(3)}) == 3:
        return original
    Y = Parameters.for_curve(curve).Y
    if Y < 7 or curve.order < Y or Y % 3 == 0:
        raise ValueError("need Y >= 7 prime to three and M >= Y")
    link = next(x for x in links if x.place)
    links.remove(link)
    step = Y**link.place
    extra = [step, (link.odd-2)*step] if link.odd > 1 else []
    ends = tuple(accumulate([step, *extra, *(x.end-x.start for x in links)]))
    missing = (2-sum(a*a for a in ends)) % 3
    choices = (((), (1, 4, 5, 6)), ((1, 6), (5, 6)), ((1, 2), (1, 4)))
    for prefix in choices[missing]:
        candidate = tuple(j*(step//Y) for j in prefix) + ends
        if sum(candidate) % 3:
            return candidate
    raise ArithmeticError("no separating prefix")


def summands(net: FixedNet, ends: Vector, i: int) -> Vector:
    """The original two-column Section 3 expression, one term per link."""
    starts = (0, *ends[:-1])
    squares = [net((a*i+1, -a))**2 for a in (0, *ends)]
    return tuple(net.quotient(b-a, (i, -1))*net(((a+b)*i+2, -a-b))
                 *prod(squares[:j])*prod(squares[j+2:]) % net.p
                 for j, (a, b) in enumerate(zip(starts, ends, strict=True)))


def check_rotation(curve: Toy, original: Vector, revised: Vector) -> None:
    """Check individual terms before cancellation. No scalar address is required."""
    p = curve.p
    u = pow(curve.b, (p-1)//6, p)
    require(pow(u, 3, p) == p-1 and pow(u, 2, p) != 1, u)
    rotated = Toy(p, curve.b, curve.order,
                  (curve.base[0]*u**2 % p, -curve.base[1] % p),
                  (curve.target[0]*u**2 % p, -curve.target[1] % p))
    left, right = FixedNet(curve, True), FixedNet(rotated, True)
    require(len({phase(revised, i) for i in range(3)}) == 3, revised)
    for ends in (original, revised):
        require(ends[-1] == curve.order and all(b > a and (b-a) % 2
                for a, b in zip((0, *ends[:-1]), ends, strict=True)), ends)
        for i in range(3):
            terms = summands(left, ends, i)
            multiplier = pow(u, phase(ends, i), p)
            require(any(terms), (curve, ends, i))
            require(summands(right, ends, i) == tuple(x*multiplier % p for x in terms),
                    (curve, ends, i))


def span(indices: Vector, width: int, energy: int, C: int) -> int:
    """Range length (including both endpoints) of a nonconstant basis term."""
    def bound(j: int) -> int:
        return isqrt(energy) if j < width else C

    if len(indices) == 2 and indices[0] == indices[1]:
        d = bound(indices[0])
        return 1 + d*(d+1)//2
    return 1 + 2*prod(map(bound, indices))


def budgets(group: Group) -> tuple[int, int]:
    sphere = group.plan.sphere
    pairs = list(shifted_pairs(group))
    # The last block consists of constant external units. Keep those at the node.
    offset = len(group.forms((0,)*group.dimension).powers) - len(group.plan.fixed_bases(group.term))
    terms = {x.monomial for x in pairs if x.unit < offset and x.monomial}
    scale = sum(span(t, sphere.width, sphere.energy, group.C) for t in terms)
    return (node_count(group, len(pairs)),
            1 + group.exponent_bound + group.term.bounds.cutoff*scale)


def repair(rows: dict[int, Vector], cutoff: int, primes: set[int]) -> tuple[Vector, int]:
    """Try one free column. A failed congruence leaves the original weights intact."""
    w, d = solve(rows, cutoff)
    bad = {p for p in primes if d % p == 0}
    if not bad:
        return w, d
    size = min(cutoff+1, len(next(iter(rows.values())))-1)
    free = next((k for k in range(size) if k not in rows), None)
    if free is None:
        return w, d
    delta, den = solve({i: (*row[:-1], -row[free]) for i, row in rows.items()}, cutoff)
    v = list(delta)
    v[free] = den
    # Seek integral t with (w/d + t v/den) integral at all requested primes.
    common = lcm(d, den)
    a = [x*(common//d) for x in w]
    b = [x*(common//den) for x in v]
    t, period = 0, 1
    for p in sorted(primes):
        power = 1
        while common % (power*p) == 0:
            power *= p
        if all(x % power == 0 for x in a):
            residue = 0
        else:
            pivot = next((j for j, x in enumerate(b) if x % p), None)
            if pivot is None:
                return w, d
            residue = -a[pivot]*pow(b[pivot], -1, power) % power
        if power > 1:
            t += period*((residue-t)*pow(period, -1, power) % power)
            period *= power
    nums = [x+t*y for x, y in zip(a, b, strict=True)]
    factor = gcd(common, *nums)
    new = common//factor
    if any(new % p == 0 for p in primes):
        return w, d
    print(f"H={cutoff} rank={len(rows)} p={sorted(bad)} "
          f"c[{free}]={t} D={d}->{new}")
    return tuple(x//factor for x in nums), new


def audit(center: int, width: int, energy: int, *, mixed: bool = False) -> None:
    if mixed:
        if __package__:
            from .sqrt6 import Query, mixed_plan
        else:
            from sqrt6 import Query, mixed_plan
    fields: dict[int, dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
    cases: list[tuple[int, int, Vector]] = []
    counts: Counter[int] = Counter()
    reduced: Counter[int] = Counter()
    old, new = [], []
    for curve in models():
        if mixed:
            plan = mixed_plan(Query(curve, center, width, energy))
        else:
            plan = prepare(Sphere(curve, center, width, energy))
            ends = tuple(link.end for link in chain(curve))
            revised = separate(curve)
            check_rotation(curve, ends, revised)
            phases = tuple(phase(ends, i) for i in range(3))
            print(f"p={curve.p} b={curve.b} M={curve.order} B={plan.sphere.params.B} "
                  f"phases={phases} revised={revised}")
        p, B = curve.p, plan.sphere.params.B
        for term in plan.terms:
            for group in groups(plan, term):
                for h in group.level_widths:
                    fields[B][h].add(p)
                cases.append((B, p, group.level_widths))
                n, tight = budgets(group)
                counts[extension(p, n)] += 1
                reduced[extension(p, tight)] += 1
                old.append(n)
                new.append(tight)
    for label, values, histogram in (("CM" if mixed else "paper", old, counts),
                                     ("regrouped", new, reduced)):
        print(f"{label} groups={len(values)} N={min(values)}..{max(values)} "
              f"degrees={dict(sorted(histogram.items()))}", flush=True)
    for B, widths in fields.items():
        # One certificate per width, shared by all models that use it.
        by_cutoff = {shell_bound(B, h): primes for h, primes in widths.items()}

        def choose(rows: dict[int, Vector], cutoff: int) -> tuple[Vector, int]:
            return repair(rows, cutoff, by_cutoff.get(cutoff, set()))

        tables = shell_tables(B, max(widths), solver=choose)
        raised = sum(any(tables[h-1].denominator % p == 0 for h in levels)
                     for radix, p, levels in cases if radix == B)
        print(f"B={B} groups still needing extra precision={raised}")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mixed", action="store_true", help="audit the two-direction CM chain")
    parser.add_argument("--sphere", required=True, nargs=3, type=int,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    args = parser.parse_args()
    audit(*args.sphere, mixed=args.mixed)
