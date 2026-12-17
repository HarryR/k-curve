"""Symbolic Tate exponents, signed slope groups and Section 7 node budgets."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement, product
from math import isqrt
from typing import Iterator, NamedTuple

if __package__:
    from .bounds import triangular
    from .manuscript import Term, Transformed, ceil_root, dot, net_powers
    from .nets import Vector
    from .shells import shell_bound
else:
    from bounds import triangular
    from manuscript import Term, Transformed, ceil_root, dot, net_powers
    from nets import Vector
    from shells import shell_bound


def ceil_div(a: int, b: int) -> int:
    return (a+b-1)//b


class Coordinate(NamedTuple):
    levels: int
    required: int
    odd: bool = False


class Forms(NamedTuple):
    # Units in order: gamma*Lambda, Lambda, U_j, theta singles/pairs,
    # and the fixed column-change bases in that same single/pair order.
    powers: Vector
    exponent: int
    sign: int
    energy: int
    shells: Vector
    top: int
    # Each test is [left >= 0] - [right >= 0], or just [left >= 0].
    tests: tuple[Vector, ...]


@dataclass(frozen=True)
class Group:
    plan: Transformed
    term: Term
    # None for W, -1 for the reflected slice, 0..g-1 for middle, g for last.
    parts: tuple[int | None, ...]
    coordinates: tuple[Coordinate, ...]
    shell_bounds: Vector
    top_bound: int
    C: int
    exponent_bound: int

    @property
    def dimension(self) -> int:
        return self.plan.sphere.width+sum(2*c.levels+1 for c in self.coordinates)

    @property
    def level_widths(self) -> Vector:
        return tuple(sum(c.levels > j for c in self.coordinates)
                     for j in range(len(self.shell_bounds)))

    def forms(self, z: Vector) -> Forms:
        """Polynomial inputs, before testing any constraints or summing any tuples."""
        if len(z) != self.dimension:
            raise ValueError("wrong group dimension")
        sphere = self.plan.sphere
        params = sphere.params
        B, g = params.B, params.g
        rad = isqrt(B-1)
        x = z[:sphere.width]
        cursor = sphere.width
        shells = [0]*len(self.shell_bounds)
        top = 0
        angles = []
        for coord in self.coordinates:
            levels = coord.levels
            tail = z[cursor+2*levels]
            top += tail**2
            digits = list(z[cursor:cursor+2*levels])
            cursor += 2*levels+1
            if coord.odd:
                # The v coefficients and the top coefficient are odd, rad is even.
                digits[0] = 1+2*digits[0]-sum(digits[2::2])-tail
            y = tail*B**levels
            for j in range(levels):
                v, w = digits[2*j:2*j+2]
                shells[j] += v*v+w*w
                y += B**j*(v+rad*w)
            angles.append(y)

        indices = iter(angles)
        u = [0]*len(self.plan.basis)
        change = [0]*len(self.plan.constants)
        tests = []
        ordinary = quotients = exponent = sign = 0
        for factor, part in zip(self.term.factors, self.parts, strict=True):
            v = factor.index(x)
            for j, power in enumerate(net_powers(v)):
                change[j] += factor.change_power*power
            b = factor.multiplier
            if b is None:
                ordinary += 1
                ell = angle = next(indices)
                nu = k = 0
            else:
                quotients += 1
                if part is None:
                    raise ValueError("missing slope")
                if part == -1:
                    ell, angle = (next(indices)+1)//2, next(indices)
                    nu, k = 0, angle-b*ell
                    tests.append((k,))
                else:
                    ell, nu, k = next(indices), next(indices), next(indices)
                    angle = b*ell+k
                    scaled = 8*self.term.bounds.cutoff*nu
                    left = scaled-B**(2*part)*(2*k+1)
                    right = -k-1 if part == g else scaled-B**(2*part+2)*(2*k+1)
                    tests.append((left, right))
            exponent += triangular(ell)+triangular(nu+1)+nu*k
            sign += ell+nu
            for j, value in enumerate(v):
                fixed = (triangular(value) if b is None else
                         triangular(b*value)-triangular(value))
                u[j] += fixed+angle*value

        # The denominators G_v^* have the negatives of the change powers.
        orientation, extra = self.term.prefactor(tuple(x))
        sign += int(orientation < 0)
        powers = (sum(change)-ordinary, -quotients, *u, *(-v for v in change), *change,
                  *(power for _, power in extra))
        return Forms(powers, exponent, sign, dot(x, x), tuple(shells), top, tuple(tests))


def groups(plan: Transformed, term: Term) -> Iterator[Group]:
    """Only slope choices are expanded. A group is common to all ordinate branches."""
    sphere = plan.sphere
    params = sphere.params
    B, g, K = params.B, params.g, term.bounds.cutoff
    rad = isqrt(B-1)
    parts = [(None,) if f.multiplier is None else tuple(range(-1, g+1))
             for f in term.factors]
    for choice in product(*parts):
        coords: list[Coordinate] = []
        for part in choice:
            if part == -1:
                coords.extend((Coordinate(g, 5*ceil_root(K), True), Coordinate(2*g, 4*K)))
                continue
            coords.append(Coordinate(g, 1+ceil_root(2*K)))
            if part is not None:
                nu = ceil_root(2*K) if part == g else ceil_div(B**(part+1), 2)
                k = 1+ceil_div(2*K, B**part)
                coords.extend((Coordinate(part, nu),
                               Coordinate(g if part == g else 2*g-part, k)))

        # One table for every active level, including the second g levels.
        sizes = [sum(c.levels > j for c in coords) for j in range(max(c.levels for c in coords))]
        shells = tuple(shell_bound(B, h) for h in sizes)
        peak = max(shells)
        low = ceil_root(peak)
        spill = ceil_div((1+rad)*ceil_root(2*peak), B-1)
        top = sum((ceil_div(c.required, B**c.levels)+spill)**2 for c in coords)
        high = ceil_root(top)
        C = max(1, ceil_root(sphere.energy), low, high)
        full = []
        for c in coords:
            scale = B**c.levels
            full.append((1+rad)*low*((scale-1)//(B-1))+scale*high)
            if c.odd:
                # 2 z' = v_0 - 1 + sum_{j>0} v_j + top.
                C = max(C, ceil_div(c.levels*low+1+high, 2))

        # Section 7 needs the enlarged support, including degrees above K.
        limits = iter(full)
        bound = 0
        for part in choice:
            ell = next(limits)
            if part == -1:
                ell = (ell+1)//2
                next(limits)  # w only enters the unit powers
            elif part is not None:
                nu, k = next(limits), next(limits)
                bound += triangular(nu+1)+nu*k
            bound += triangular(ell+1)
        yield Group(plan, term, choice, tuple(coords), shells, top, C, bound)


class Pair(NamedTuple):
    unit: int
    # () = constant, (i,) = z_i, (i,i) = binom(z_i,2), (i,j) = z_i z_j.
    monomial: Vector
    coefficient: int


def shifted_pairs(group: Group) -> Iterator[Pair]:
    """Section 7 integral basis, excluding the separate t^E and integer signs."""
    n = group.dimension
    zero = (0,)*n
    constant = group.forms(zero).powers
    # A fixed column multiplier equal to one contributes no unit power.
    bases = group.plan.fixed_bases(group.term)
    offset = len(constant)-len(bases)
    active = [i for i in range(len(constant))
              if i < offset or bases[i-offset] != 1]
    for i in active:
        if constant[i]:
            yield Pair(i, (), constant[i])
    linear = []
    z = list(zero)
    for j in range(n):
        z[j] = 1
        values = group.forms(tuple(z)).powers
        z[j] = 0
        row = tuple(a-b for a, b in zip(values, constant, strict=True))
        linear.append(row)
        for i in active:
            if row[i]:
                yield Pair(i, (j,), row[i])
    for j, k in combinations_with_replacement(range(n), 2):
        z[j] += 1
        z[k] += 1
        values = group.forms(tuple(z)).powers
        z[j] -= 1
        z[k] -= 1
        for i in active:
            a = values[i]-constant[i]-linear[j][i]-linear[k][i]
            if a:
                yield Pair(i, (j, k), a)


def node_count(group: Group, pair_count: int) -> int:
    return 1+group.exponent_bound+3*group.term.bounds.cutoff*pair_count*(group.C**2+1)
