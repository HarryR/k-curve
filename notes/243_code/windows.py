"""Integer counts inside Section 9, for one call with affine intervals."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt, prod


def log_ceiling(x: int) -> int:
    if x < 1:
        raise ValueError("positive integer required")
    return (x-1).bit_length()


def fifth_root(x: int) -> int:
    """Ceiling of the nonnegative fifth root."""
    if x < 0:
        raise ValueError("negative argument")
    lo, hi = -1, 1 << ((x.bit_length()+4)//5)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**5 < x:
            lo = mid
        else:
            hi = mid
    return hi


def scales(length: int, a0: int) -> int:
    return 1+2*log_ceiling(2*a0*length)


@dataclass(frozen=True)
class Schedule:
    axes: int
    a0: int
    groups: int
    damping_nodes: int
    reciprocal_nodes: int
    box: int
    steps: int
    radius: int
    paths: int

    @property
    def sign_terms(self) -> int:
        """Calls reaching the initial signed expansion of the short box."""
        return self.groups*self.damping_nodes*self.reciprocal_nodes*8**self.axes

    @property
    def added_dimension(self) -> int:
        return 2*self.axes*(1+2*self.steps)

    def gaussians(self) -> tuple[int, int]:
        """Bracket terminal vectors by cubes. No loop over vectors or frequencies."""
        m = 2*self.axes
        prefix = self.sign_terms*self.paths
        return (prefix*(self.radius+1)**m,
                prefix*(isqrt(m*self.radius**2)+1)**m)


def schedule(lengths: tuple[int, ...], precision: int, mass_bits: int) -> Schedule:
    """Use common short-box limit B0 over the reciprocal interpolation nodes."""
    d = len(lengths)
    if not d or min(lengths) < 1 or min(precision, mass_bits) < 0:
        raise ValueError("expected nonempty windows and nonnegative precision and mass bits")
    T = precision+mass_bits+d+32
    a0 = 1 << ((log_ceiling(4*T)+1)//2)
    groups = prod(scales(length, a0) for length in lengths)
    l0 = 1024*(precision+mass_bits+5*d+log_ceiling(groups)+32)
    P = 16*l0
    R = P+mass_bits+20*d+32
    J = 8*R**2
    l1 = 8*(P+mass_bits+log_ceiling((8*J)**d)+32)
    B0 = 64*J+5*l1
    m = 2*d
    W = 2*B0
    steps = 0
    numerator, denominator = log_ceiling(W), 1
    # Count the unpruned short-box expansion. Use note 242's unpadded periods
    # with the manuscript's full shell lengths at these inner levels.
    paths = 1+m*B0**2
    while numerator > denominator:
        A = fifth_root(W)
        A += A % 2
        modulus = A*A+1
        H = m*(4*modulus)**2//12
        # Empty subset has no correction constraint. Each other choice has one.
        paths *= (H+1)*(1+(3**m-1)*(modulus*H+1))
        W = fifth_root(40**5*W**3)
        numerator *= 3
        denominator *= 5
        steps += 1
    return Schedule(d, a0, groups, l0+1, l1+1, B0, steps, W, paths)
