"""Exact Laurent support of the Tate quotient. No field or point operations."""
from __future__ import annotations

from collections import Counter
from math import isqrt
from typing import Iterator, NamedTuple

Polynomial = dict[int, int]


def triangular(j: int) -> int:
    return j*(j-1)//2


def check(b: int, cutoff: int) -> None:
    if b < 1 or b % 2 == 0 or cutoff < 0:
        raise ValueError("expected an odd positive multiplier and nonnegative cutoff")


def quotient_rows(b: int, cutoff: int) -> Iterator[Polynomial]:
    """Independent check by formal division, one integer Laurent polynomial per t degree."""
    check(b, cutoff)
    history: list[Polynomial] = []
    # Theta at degree T_j is (-1)^j (Z^j-Z^(1-j)) for j >= 1.
    for n in range(cutoff+1):
        rhs: Counter[int] = Counter()
        for j in range(1, 1+(1+isqrt(1+8*n))//2):
            degree = triangular(j)
            sign = 1 if j % 2 == 0 else -1
            if degree == n:
                rhs[b*j] += sign
                rhs[b*(1-j)] -= sign
            if degree:
                for w, c in history[n-degree].items():
                    rhs[w+j] -= sign*c
                    rhs[w+1-j] += sign*c
        # Exact division by 1-Z. Zero total is the final divisibility check.
        row: Polynomial = {}
        total = 0
        for w in range(min(rhs, default=0), max(rhs, default=-1)+1):
            total += rhs[w]
            if total:
                row[w] = total
        if total:
            raise ArithmeticError("nonzero remainder in theta quotient")
        history.append(row)
        yield row


class Lead(NamedTuple):
    degree: int
    coefficient: int


def leading(b: int, w: int) -> Lead | None:
    """First nonzero term of [Z^w] H_b, or None for an identically zero coefficient."""
    check(b, 0)
    if b == 1:
        return Lead(0, 1) if w == 0 else None
    D = b*b-1
    h, u = divmod(w, D)
    j, r = divmod(u, b)
    if r == j-1:
        return None
    shift = h*(u+triangular(b))+D*triangular(h)
    if r < j-1:
        return Lead(shift+triangular(j)+1+r, (-1)**(j+1))
    return Lead(shift+triangular(j+1), (-1)**j)


class Support(NamedTuple):
    low: int
    high: int
    count: int

    @property
    def span(self) -> int:
        return self.high-self.low+1


def support(b: int, cutoff: int) -> Support:
    """Union through cutoff. Skip the missing class, then bisect monotone degrees."""
    check(b, cutoff)
    if b == 1:
        return Support(0, 0, 1)

    def exponent(i: int) -> int:
        return i+i//b

    def present(i: int) -> bool:
        first = leading(b, exponent(i))
        if first is None:
            raise ArithmeticError("index landed in the missing class")
        return first.degree <= cutoff

    left, right = b-1, b
    while present(right):
        left, right = right, 2*right
    while right > left+1:
        mid = (left+right)//2
        if present(mid):
            left = mid
        else:
            right = mid
    high = exponent(left)
    return Support(b-1-high, high, 2*(left+1)-b)


def theta_count(cutoff: int, squared: bool = False) -> int:
    """Count over the integers or in odd characteristic."""
    check(1, cutoff)
    if squared:
        return 2*isqrt(4*cutoff+3)+1
    return 2*((1+isqrt(1+8*cutoff))//2)


def shifted_count(b: int, cutoff: int, copies: int) -> int:
    """Union of the support translated by b*i for consecutive i."""
    if copies < 1:
        raise ValueError("empty translate list")
    Q = support(b, cutoff)
    if copies == 1:
        return Q.count
    if Q.span == b:
        return b*copies
    if Q.span < 2*b:
        raise ArithmeticError("unexpected overlap length")
    # Consecutive translates have disjoint missing congruence classes.
    def holes(lo: int) -> int:
        return (lo+b)//(b+1)-lo//(b+1)
    return Q.span+b*(copies-1)-holes(Q.low)-holes(Q.high-b+1)
