"""Short-box bounds and exact substitution of the terminal equalities."""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

if __package__:
    from .midpoint import Grid, ceil_root
else:
    from midpoint import Grid, ceil_root

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "243_code"))
from windows import fifth_root, log_ceiling


@dataclass(frozen=True)
class Step:
    modulus: int
    cutoff: int
    radius: int

    def count(self, m: int) -> int:
        return (self.cutoff+1)*(1+(3**m-1)*(self.modulus*self.cutoff+1))


def step(m: int, radius: int) -> Step:
    """Keep the manuscript's T. Retain the exact two terms in its squared norm bound."""
    A = fifth_root(radius)
    A += A % 2
    T = A*A+1
    H = m*(4*T)**2//12
    num = T**3*H+2*m*radius**2+2*T*H
    den = m*T**2
    return Step(T, H, ceil_root((num+den-1)//den))


@dataclass(frozen=True)
class Reduction:
    grid: Grid
    steps: tuple[Step, ...]
    paths: int
    radius: int

    @property
    def added_dimension(self) -> int:
        return 2*self.grid.axes*len(self.steps)

    def terminal_bounds(self) -> tuple[int, int]:
        from math import isqrt
        d = self.grid.axes
        return (1+self.radius)**d, (1+isqrt(d*self.radius**2))**d

    def calls(self, scales: int, damping_nodes: int) -> tuple[int, int]:
        """Per Section 9 invocation, before counting any Gaussian internal work."""
        prefix = scales*damping_nodes*self.grid.nodes*4**self.grid.axes*self.paths
        low, high = self.terminal_bounds()
        return prefix*low, prefix*high


def reduce_box(grid: Grid, target: int) -> Reduction:
    """Stop at the chosen terminal radius or at the original depth certificate."""
    if target < 1:
        raise ValueError("positive target required")
    m, W = grid.axes, 2*grid.box
    paths = 1+m*grid.box**2
    num, den = log_ceiling(W), 1
    steps = []
    while W > target and num > den:
        layer = step(m, W)
        W = layer.radius
        paths *= layer.count(m)
        steps.append(layer)
        num *= 3
        den *= 5
    return Reduction(grid, tuple(steps), paths, W)


@dataclass(frozen=True)
class Pins:
    """Original coordinates in order k, v0, w0, v1, w1, ... (each a vector)."""
    size: int
    fixed: dict[int, int]

    def expand(self, free: tuple[int, ...]) -> tuple[int, ...]:
        if len(free) != self.size-len(self.fixed):
            raise ValueError("wrong free dimension")
        entries = iter(free)
        return tuple(self.fixed[i] if i in self.fixed else next(entries)
                     for i in range(self.size))


def pins(endpoints: tuple[int, ...], keep_y: tuple[tuple[bool, ...], ...],
         terminal: tuple[int, ...]) -> Pins:
    """True retains the old argument. Both branches selecting w use False."""
    m = len(endpoints)
    if len(terminal) != m or any(len(layer) != m for layer in keep_y):
        raise ValueError("inconsistent path")
    if any(u < 0 for u in terminal):
        raise ValueError("negative terminal vector")
    indices = list(range(m))
    for j, layer in enumerate(keep_y):
        for i, keep in enumerate(layer):
            if not keep:
                indices[i] = (2*j+2)*m+i
    return Pins(m*(1+2*len(keep_y)),
                {ix: terminal[i]+(endpoints[i] if ix < m else 0)
                 for i, ix in enumerate(indices)})
