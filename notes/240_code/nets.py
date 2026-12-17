"""Sections 3 and 4. Fixed net values on the toy curves y^2 = x^3 + b."""
from __future__ import annotations

from math import comb

if __package__:
    from .toy import Point, Toy
else:
    from toy import Point, Toy

Vector = tuple[int, ...]
# Each Ward child has norm at most ||v||_infty/2 + 2.
LEAF_RADIUS = 4


def determinant(rows: list[list[int]], p: int) -> int:
    """Eliminate in place over the toy field."""
    value = 1
    for i, row in enumerate(rows):
        if not row[i]:
            pivot = next((j for j in range(i+1, len(rows)) if rows[j][i]), None)
            if pivot is None:
                return 0
            rows[i], rows[pivot] = rows[pivot], row
            row = rows[i]
            value = -value
        value = value*row[i] % p
        inverse = pow(row[i], -1, p)
        for other in rows[i+1:]:
            ratio = other[i]*inverse % p
            for j in range(i, len(row)):
                other[j] = (other[j]-ratio*row[j]) % p
    return value


def confluent(p: int, points: tuple[Point, ...], index: Vector) -> int:
    """Section 3 determinant, only for the bounded leaves of Ward recursion."""
    if len(points) != len(index) or any(abs(v) > LEAF_RADIUS for v in index):
        raise ValueError("expected a bounded net index of matching rank")
    size = sum(map(abs, index))
    if not size:
        return 0
    rows: list[list[int]] = []
    factor = 1
    for i, vi in enumerate(index):
        if not vi:
            continue
        x, y = points[i]
        sign = 1 if vi > 0 else -1
        m = abs(vi)
        h = m*(m-1)//2
        # (-1)^h (-epsilon Z_i)^h = (epsilon Z_i)^h.
        factor *= pow(2*sign*y, h, p)*sign**(m*(size+sum(map(abs, index[i+1:]))))
        for j in range(i+1, len(index)):
            if vi*index[j] > 0:
                factor *= pow(points[j][0]-x, -m*abs(index[j]), p)
        # Coefficients of the ordinate at x+w, on the branch through epsilon R_i.
        ordinate = [sign*y % p]
        for d in range(m):
            if d:
                rhs = comb(3, d)*x**(3-d)
                cross = sum(ordinate[k]*ordinate[d-k] for k in range(1, d))
                ordinate.append((rhs-cross)*pow(2*ordinate[0], -1, p) % p)
            row = []
            for col in range(size):
                # Basis 1, x, y, x^2, xy, ... in increasing pole order.
                uses_y = col != 0 and col % 2 == 0
                power = (col+1)//2-int(uses_y)
                coeff = 0
                for k in range(min(d, power)+1):
                    c = ordinate[d-k] if uses_y else int(k == d)
                    coeff += comb(power, k)*x**(power-k)*c
                row.append(coeff % p)
            rows.append(row)
    return factor*determinant(rows, p) % p


class FixedNet:
    """Memoization belongs to one input point list, never to a scalar range."""

    def __init__(self, curve: Toy, search: bool) -> None:
        self.points = (curve.base, curve.target) if search else (curve.base,)
        self.p = curve.p
        self.values: dict[Vector, int] = {}

    def __call__(self, v: Vector) -> int:
        if len(v) != len(self.points):
            raise ValueError("wrong net rank")
        if v not in self.values:
            self.values[v] = self._evaluate(v)
        return self.values[v]

    def _evaluate(self, v: Vector) -> int:
        if max(map(abs, v)) <= LEAF_RADIUS:
            return confluent(self.p, self.points, v)
        # search.tex, fixed large indices. Above the leaf radius every child shrinks.
        b = tuple(x % 2 for x in v)
        if not any(b):
            b = (2,) + (0,)*(len(v)-1)
        elif len(b) > 2 and not self(b):
            # An enlarged point list can have a vanishing subset sum. Reverse
            # one selected column. Parity is unchanged and the sum is -2P_j.
            j = b.index(1)
            b = (*b[:j], -1, *b[j+1:])
        u = tuple((x+y)//2 for x, y in zip(v, b, strict=True))
        w = tuple((x-y)//2 for x, y in zip(v, b, strict=True))

        def adjacent(t: Vector) -> int:
            return self((t[0]+1, *t[1:]))*self((t[0]-1, *t[1:]))

        return (adjacent(u)*self(w)**2-adjacent(w)*self(u)**2)*pow(self(b), -1, self.p) % self.p

    def quotient(self, b: int, v: Vector) -> int:
        """Section 3 composition and regular value at a net zero."""
        if b < 1 or b % 2 == 0:
            raise ValueError("multiplier must be positive and odd")
        value = self(v)
        if value:
            return self(tuple(b*x for x in v))*pow(value, -1, self.p) % self.p
        X = -self((v[0]+1, *v[1:]))*self((v[0]-1, *v[1:]))
        return b*pow(X, (b*b-1)//2, self.p) % self.p
