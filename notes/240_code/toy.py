"""Curve certificates shared by the eight-bit note 240 experiments."""
from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from math import isqrt

Point = tuple[int, int]
Affine = Point | None


def require(ok: bool, data: object) -> None:
    if not ok:
        raise AssertionError(data)


def is_prime(n: int) -> bool:
    # The Hasse upper bound for all these fixtures is below 19 squared.
    if n >= 19**2:
        raise ValueError("outside the toy primality check")
    return n >= 2 and all(n == d or n % d != 0 for d in (2, 3, 5, 7, 11, 13, 17))


def on_curve(p: int, b: int, point: Point) -> bool:
    """Direct affine membership. No root finding or order calculation."""
    x, y = point
    return 0 <= x < p and 0 <= y < p and (y*y-x**3-b) % p == 0


class OrderMismatch(ValueError):
    """A candidate order did not certify this model."""


@dataclass(frozen=True)
class Toy:
    """Public data. The full curve has the given odd prime order."""
    p: int
    b: int
    order: int
    base: Point
    target: Point

    def __post_init__(self) -> None:
        if not (3 < self.p < 256 and is_prime(self.p) and 0 < self.b < self.p
                and (self.order-self.p-1)**2 <= 4*self.p
                and self.order > 3 and is_prime(self.order) and self.order != self.p):
            raise ValueError("expected the small prime-order CM demonstration")
        if self.base[0] == self.target[0]:
            raise ValueError("the rank-two net requires distinct abscissae")
        for point in (self.base, self.target):
            if not on_curve(self.p, self.b, point) or not point[1]:
                raise ValueError("invalid affine input")

        # The prime order of a nonidentity point divides the group order.
        # No larger multiple fits in the Hasse interval for these models.
        if (2*self.order <= self.p+1+isqrt(4*self.p)
                or multiple(self.p, self.base, self.order) is not None):
            raise OrderMismatch("uncertified toy order")


def add(p: int, left: Affine, right: Affine) -> Affine:
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y+v) % p == 0:
        return None
    slope = (3*x*x*pow(2*y, -1, p) if x == u
             else (v-y)*pow(u-x, -1, p)) % p
    X = (slope*slope-x-u) % p
    return X, (slope*(x-X)-y) % p


def multiple(p: int, base: Point, n: int) -> Affine:
    """Signed binary multiplication for the toy model."""
    x, y = base
    step = (x, -y % p) if n < 0 else base
    result: Affine = None
    for bit in bin(abs(n))[2:]:
        result = add(p, result, result)
        if bit == "1":
            result = add(p, result, step)
    return result


def smaller_root(p: int, value: int, nonsquare: int) -> int:
    """Tonelli-Shanks for a known nonzero square on a toy field."""
    odd = p-1
    height = 0
    while odd % 2 == 0:
        height += 1
        odd //= 2
    c = pow(nonsquare, odd, p)
    x = pow(value, (odd+1)//2, p)
    residue = pow(value, odd, p)
    while residue != 1:
        i = 1
        square = residue*residue % p
        while i < height and square != 1:
            square = square*square % p
            i += 1
        if i >= height:
            raise ValueError("invalid square or nonresidue")
        factor = pow(c, 1 << (height-i-1), p)
        c = factor*factor % p
        x = x*factor % p
        residue = residue*c % p
        height = i
    return min(x, p-x)


def first_points(p: int, b: int) -> tuple[Point, Point]:
    """Select two fixture inputs. Here b is already a quadratic nonresidue."""
    first = None
    for x in range(p.bit_length()):
        rhs = (x**3+b) % p
        if pow(rhs, (p-1)//2, p) == 1:
            point = (x, smaller_root(p, rhs, b))
            if first is not None:
                return first, point
            first = point
    raise ValueError("fixture abscissa budget exhausted")


def prime_orders(p: int) -> set[int]:
    """For a split toy prime use Cornacchia on p = u^2 + 3v^2."""
    for a in range(2, 2+p.bit_length()):
        omega = pow(a, (p-1)//3, p)
        if omega != 1:
            break
    else:
        raise ValueError("fixture noncube budget exhausted")
    # (2 omega + 1)^2 = -3. Euclidean descent takes logarithmically many steps.
    u, r = p, (2*omega+1) % p
    while u*u > p:
        u, r = r, u % r
    v = isqrt((p-u*u)//3)
    require(u*u+3*v*v == p, (p, u, v))
    traces = (2*u, u+3*v, u-3*v)
    return {m for t in traces for m in (p+1-t, p+1+t) if m != p and is_prime(m)}


def models(field: int | None = None) -> Iterator[Toy]:
    """One model for each prime order in the fixed eight-bit split-prime study."""
    # Cohort selection only. The verifier takes a single supplied model.
    lower, upper = 1 << 7, 1 << 8
    candidates = range(lower+(1-lower) % 6, upper, 6) if field is None else (field,)
    for p in candidates:
        if not lower <= p < upper or p % 6 != 1 or not is_prime(p):
            continue
        orders = prime_orders(p)
        seen: set[int] = set()
        for b in range(1, 1+4*p.bit_length()):
            if not orders:
                break
            # Equal sextic characters give isomorphic curves. A square or cube
            # gives rational three- or two-torsion, respectively.
            tag = pow(b, (p-1)//6, p)
            if tag in seen or pow(tag, 3, p) != p-1 or tag == p-1:
                continue
            seen.add(tag)
            base, target = first_points(p, b)
            for order in sorted(orders):
                try:
                    model = Toy(p, b, order, base, target)
                except OrderMismatch:
                    continue
                orders.remove(order)
                yield model
                break
        if orders:
            raise ValueError(f"fixture twist budget exhausted for p={p}, orders={orders}")
