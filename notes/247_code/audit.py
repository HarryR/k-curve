"""Radix contact and cyclotomic projections on the note 246 models."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from math import gcd
from pathlib import Path
from typing import Iterator

from sympy import Poly, factorint
if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import Trial, annihilator, mixed_plan, models, multiple, survivors
from contact import contact

Row = dict[str, int | str]


def factors(n: int) -> str:
    return "*".join(str(q) if a == 1 else f"{q}^{a}" for q, a in factorint(n).items())


def pair_counts(fs: tuple[Poly, ...]) -> str:
    return "/".join(str(f.degree()//2) for f in fs)


def audit(depth: int) -> Iterator[tuple[Row, list[Row]]]:
    if depth <= 0:
        raise ValueError("positive depth required")
    for c in models():
        p = c.p
        trial = Trial(c, 0, 2, 5, levels=depth)
        beta = annihilator(c).beta
        if pow(c.b, (p-1)//2, p) != p-1:
            raise ValueError("need a nonsquare for the twist representative")
        for m in sorted({trial.params.B, trial.params.Y}):
            q = multiple(p, c.base, m)
            if q is None or q[0] == c.base[0]:
                raise ValueError("need distinct affine endpoints")
            for n in (p-1, p+1):
                h = contact(p, c.b, c.base[0], q[0], m, n, beta)
                if h.any_scale.degree():
                    raise ArithmeticError("free scales require a separate second-order test")
                admissible = h.allowed//2
                first = admissible-(h.no_scale.degree()+h.zero_scale.degree())//2
                ident = dict(p=p, b=c.b, r=c.order, m=m, N=n)
                hits = []
                for hit in survivors(h.second, h.scale, c, m, n):
                    if hit.degree < 3:
                        raise ArithmeticError((ident, hit))
                    kind = "square" if pow(hit.scale, (p-1)//2, p) == 1 else "nonsquare"
                    hits.append(dict(**ident, **hit._asdict(), kind=kind,
                                     twist_b=c.b*hit.scale**3 % p))
                yield dict(**ident, beta=beta, x=c.base[0], x_m=q[0], allowed=admissible,
                           rotations=pair_counts(h.rotations), twists=pair_counts(h.nonsquares),
                           impossible=h.no_scale.degree()//2, zero_scale=h.zero_scale.degree()//2,
                           first=first, second=len(hits)), hits


def characters(depth: int) -> Iterator[Row]:
    for c in models():
        plan = mixed_plan(Trial(c, 0, 2, 5, levels=depth))
        for i, term in enumerate(plan.terms):
            for f in term.factors:
                b = f.multiplier
                if b is None:
                    continue
                for label, n in (("p-1", c.p-1), ("p+1", c.p+1),
                                 ("r-1", c.order-1), ("r+1", c.order+1)):
                    if n % c.p == 0 or b % c.p == 0:
                        raise ValueError("inseparability outside this experiment")
                    yield dict(p=c.p, b=c.b, r=c.order, term=i, multiplier=b, group=label,
                               N=n, factors=factors(n), constant_zeros=gcd(n, b)-1,
                               missing_modes=n//(b+1) if n % (b+1) == 0 else 0)


def save(path: Path, data: list[Row]) -> None:
    if not data:
        raise ValueError("no records")
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = list(audit(args.levels))
    save(args.output/"contact.csv", [row for row, hits in results])
    save(args.output/"exceptions.csv", [hit for row, hits in results for hit in hits])
    save(args.output/"characters.csv", list(characters(args.levels)))
