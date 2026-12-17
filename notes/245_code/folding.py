"""Two equal ordinary Tate theta factors, before redundant digits are introduced."""
from __future__ import annotations

import sys
from dataclasses import dataclass, replace
from itertools import product
from math import isqrt
from pathlib import Path
from typing import Iterator

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"242_code"))
from blocks import BlockGroup, Evaluation, groups, split
from bounds import triangular
from manuscript import Factor, Term, Transformed, ceil_root
from nets import Vector


def theta_terms(cutoff: int, parity: int) -> Iterator[tuple[int, int]]:
    """(degree, Laurent index) of the moving factor, without the parity sign."""
    if cutoff < 0 or parity not in (0, 1):
        raise ValueError("expected a nonnegative cutoff and a bit")
    bound = (1-parity+isqrt((1-parity)**2+4*cutoff))//2
    for u in range(1-parity-bound, bound+1):
        yield u*(u+parity-1), 2*u+parity


def constants(cutoff: int, parity: int) -> Iterator[tuple[int, int]]:
    """Unsigned (degree, multiplicity). The old Forms.sign already includes parity."""
    if cutoff < 0 or parity not in (0, 1):
        raise ValueError("expected a nonnegative cutoff and a bit")
    for v in range(1+(isqrt(parity+4*cutoff)-parity)//2):
        yield v*(v+parity), 2 if v or parity else 1


def normalized(factor: Factor, plan: Transformed) -> bool:
    """Only discard the exact first basis vector with fixed multiplier one."""
    if factor.multiplier is not None or plan.constants[0] != 1:
        return False
    return all(row == (int(i == 0),)+(0,)*plan.sphere.width
               for i, row in enumerate(factor.rows))


def simplify(plan: Transformed, term: Term) -> tuple[Term, Term, Vector]:
    """Keep quotient order and the old K. Pair equal ordinary factors only."""
    raw = tuple(f for f in term.factors if not normalized(f, plan))
    keep: list[Factor] = []
    positions = []
    i = 0
    while i < len(raw):
        f = raw[i]
        if f.multiplier is None and i+1 < len(raw) and raw[i+1] == f:
            positions.append(len(keep))
            i += 1
        keep.append(f)
        i += 1
    return replace(term, factors=raw), replace(term, factors=tuple(keep)), tuple(positions)


@dataclass(frozen=True)
class Folded(BlockGroup):
    full: BlockGroup
    copies: tuple[tuple[int, int], ...]

    def expand(self, z: Vector) -> Vector:
        """At v=0 the original angles are u+e,u. No new summation variable."""
        out: list[int] = []
        end = 0
        size = 2*self.plan.sphere.params.g+1
        for start, parity in self.copies:
            out.extend(z[end:start])
            out.extend((z[start]+parity, *z[start+1:start+size]))
            end = start
        out.extend(z[end:])
        return tuple(out)

    def evaluate(self, z: Vector) -> Evaluation:
        # Get the exact powers (including both Ward prefactors) from the old forms.
        # Only the compressed variables contribute to the new radial constraints.
        radial = super().evaluate(z)
        old = self.full.evaluate(self.expand(z))
        return old._replace(forms=old.forms._replace(shells=radial.forms.shells,
                                                    top=radial.forms.top))


def branches(full: BlockGroup, slim: BlockGroup, pairs: Vector) -> Iterator[Folded]:
    params = slim.plan.sphere.params
    g, B = params.g, params.B
    pos = slim.plan.sphere.width
    offsets = []
    for i, part in enumerate(slim.parts):
        if part is not None:
            # In the mixed plans all ordinary factors precede the quotients.
            break
        if i in pairs:
            offsets.append(pos)
        pos += 2*g+1
    if len(offsets) != len(pairs) or full.dimension != slim.dimension+len(pairs)*(2*g+1):
        raise ValueError("unexpected factor order or dimensions")
    U = ((1+isqrt(B-1))*ceil_root(max(slim.shell_bounds))*((B**g-1)//(B-1))
         + B**g*ceil_root(slim.top_bound))
    # T_(u+e) <= T_(U+1) for |u| <= U. The independent series stays outside.
    bounded = replace(slim, exponent_bound=slim.exponent_bound+len(pairs)*triangular(U+1))
    for bits in product((0, 1), repeat=len(pairs)):
        yield Folded(**vars(bounded), full=full, copies=tuple(zip(offsets, bits, strict=True)))


def cases(plan: Transformed) -> Iterator[tuple[int, BlockGroup, tuple[Folded, ...]]]:
    g = plan.sphere.params.g
    for i, term in enumerate(plan.terms):
        full, slim, pairs = simplify(plan, term)
        for old, raw, new in zip(groups(plan, term), groups(plan, full),
                                 groups(plan, slim), strict=True):
            depth = len(old.shell_bounds)
            if depth <= g:
                continue
            for cap in (g, depth):
                options = tuple(branches(split(raw, cap), split(new, cap), pairs))
                yield i, split(old, cap), options
