"""Integer bounds for Section 7 capacity and a separate leading clock proxy."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from dataclasses import dataclass
from math import comb, isqrt, log2, sqrt
from pathlib import Path
from typing import Iterator

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "240_code"))
from groups import ceil_div
from manuscript import Parameters, ceil_root
from shells import shell_bound


def minimum_degree(q: int, nodes: int) -> int:
    """Minimum extension of the *fixed* residue field for the given node list."""
    if q < 2 or nodes < 1:
        raise ValueError("positive node count and field size >= 2 required")
    degree = 1
    power = q
    while power <= nodes:
        degree += 1
        power *= q
    return degree


def shape(bits: int, axes: int, depth: int | None = None) -> Parameters:
    """Choose the least admissible g for d, using the same capacity rule as note 241."""
    if bits < 3 or axes not in (1, 2):
        raise ValueError("expected b >= 3 and one or two axes")
    n = bits+3
    a = ceil_root(n)
    if depth is None:
        depth = ceil_root(ceil_div(12*n, axes*(n-1).bit_length()))
    if depth <= 0:
        raise ValueError("positive d required")
    g = ceil_div(a, axes*depth)
    B = (1 << (2*ceil_div(n, 2*a)))+1
    return Parameters(n, a, depth, g, B, B**g)


@dataclass(frozen=True)
class Bound:
    axes: int
    params: Parameters
    rank: int
    ordinary: int
    quotient: int
    cutoff: int
    dimension: int
    variable: int
    exponent: int
    pairs: int
    nodes: int

    @property
    def degree(self) -> int:
        # All prime fields in this bucket have q >= 2^(bits-1)+1.
        return minimum_degree((1 << (self.params.n-4))+1, self.nodes)

    @property
    def clock_squared(self) -> int:
        # Square the maximum to compare integer proxies without floating-point ties.
        n, Y = self.params.n, self.params.Y
        return max(Y**20, Y**12*n**self.params.d)

    @property
    def normalized(self) -> float:
        n = self.params.n
        return log2(self.clock_squared)/(2*sqrt(n*log2(n)))


def bound(bits: int, axes: int, depth: int | None = None) -> Bound:
    """A simultaneous upper bound for all allowed centers, spheres and slope choices."""
    par = shape(bits, axes, depth)
    A, d, g, B, Y = par.a, par.d, par.g, par.B, par.Y
    multiplier = 10*A*B+2
    places = A
    while multiplier:
        multiplier //= B
        places += 1
    rank = axes*(places+g*(d-1)+d)
    radius = ceil_root(par.max_energy)
    mass = places*(B-1)+A*radius+1
    hc = 2*rank*mass
    hw = 2*rank*(2*axes*d*(Y-1)*mass+2)
    h0 = 4*axes*d-1
    clearing = h0*hw**2+(hc+2)**2*d*Y**2
    K = max(4*Y**2, 128*rank**2*(clearing+1))

    width = h0+3*d
    H = shell_bound(B, width)
    low = ceil_root(H)
    digit = isqrt(B-1)
    spill = ceil_div((1+digit)*ceil_root(2*H), B-1)
    # Each coordinate's required range divided by its own B^levels.
    tail = max(ceil_div(5*ceil_root(K), Y), ceil_div(4*K, Y**2),
               ceil_div(1+ceil_root(2*K), Y), ceil_div(B, 2),
               2+ceil_div(2*K, Y**2))
    high = ceil_root(width*(tail+spill)**2)
    C = max(1, radius, low, high, ceil_div(g*low+1+high, 2))
    angle = Y*(high+ceil_div((1+digit)*low, B-1))
    # For nu*k the two level counts add to 2g, even in the middle slices.
    exponent = (h0+2*d)*angle*(angle+1)//2+d*angle**2
    dimension = A+h0*(2*g+1)+d*(6*g+3)
    bases = 2+rank+rank*(rank+1)+(axes-1)
    pairs = bases*comb(dimension+2, 2)
    nodes = 1+exponent+3*K*pairs*(C*C+1)
    return Bound(axes, par, rank, hw, hc, K, dimension, C, exponent, pairs, nodes)


def candidates(bits: int, axes: int) -> Iterator[Bound]:
    """One undominated d per distinct g in the capacity rule."""
    # g=ceil(L/d)=floor((L-1)/d)+1. Jump over constant-g plateaus.
    L = ceil_div(ceil_root(bits+3), axes)
    d = 1
    while d <= L:
        yield bound(bits, axes, d)
        quotient = (L-1)//d
        if not quotient:
            break
        d = (L-1)//quotient+1


def optima(bits: int, axes: int) -> tuple[Bound, Bound]:
    """Minimize certified degree first, or displayed work first. Break ties by the other."""
    rows = list(candidates(bits, axes))
    return (min(rows, key=lambda r: (r.degree, r.clock_squared, r.params.d)),
            min(rows, key=lambda r: (r.clock_squared, r.degree, r.params.d)))


def leading_cost(z: float, axes: int) -> float:
    """Coefficient of sqrt(n log2 n) given z = log2(N)/sqrt(n log2 n) in the limit."""
    if z <= 0 or axes not in (1, 2):
        raise ValueError("expected positive normalized node size and one or two axes")
    return max(5*z, 3*z+1/(axes*z))


def report(first: int, last: int) -> None:
    for axes in (1, 2):
        previous = None
        print("axes bits min_degree best_d best_g proxy_degree proxy_d proxy_g proxy_c recipe_degree")
        volume: tuple[int, int, int] | None = None
        for bits in range(first, last+1):
            cap, speed = optima(bits, axes)
            recipe = bound(bits, axes)
            current = cap.degree, speed.degree, speed.params.g, recipe.degree
            size = (bits*cap.degree, bits, cap.degree)
            if volume is None or size < volume:
                volume = size
            if current != previous or bits == last:
                print(axes, bits, cap.degree, cap.params.d, cap.params.g,
                      speed.degree, speed.params.d, speed.params.g, f"{speed.normalized:.4f}",
                      recipe.degree)
                previous = current
        print("minimum coefficient storage (bits*degree, bits, degree)", volume)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("first", type=int, help="first field bit length")
    parser.add_argument("last", type=int, help="last field bit length, inclusive")
    args = parser.parse_args()
    if args.last < args.first:
        parser.error("empty range")
    report(args.first, args.last)
