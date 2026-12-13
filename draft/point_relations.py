"""Paired point and known-scalar operations on a marked cyclic CM line."""
from collections.abc import Callable

from .base import Point
from .curve import Curve

PointMap = Callable[[Curve, Point, Point], Point]
ScalarMap = Callable[[int, int, int, int], int]   # k_R(a, b, lambda, ell)


def neg(E: Curve, P: Point) -> Point:
    return None if P is None else (P[0], (-P[1]) % E.p)


# each: (input labels, point map, scalar map k_R(a, b, lambda, ell))
RELATIONS: dict[str, tuple[tuple[str, ...], PointMap, ScalarMap]] = {
    "neg":      (("P",),      lambda E, P, Q: neg(E, P),                    lambda a, b, L, n: (-a) % n),
    "dbl":      (("P",),      lambda E, P, Q: E.mul(2, P),                  lambda a, b, L, n: (2 * a) % n),
    "trp":      (("P",),      lambda E, P, Q: E.mul(3, P),                  lambda a, b, L, n: (3 * a) % n),
    "phi":      (("P",),      lambda E, P, Q: E.phi(P),                     lambda a, b, L, n: (L * a) % n),
    "tau":      (("P",),      lambda E, P, Q: E.tau(P),                     lambda a, b, L, n: ((1 - L) * a) % n),
    "rho":      (("P",),      lambda E, P, Q: E.rho(P),                     lambda a, b, L, n: ((2 - L) * a) % n),
    "sig":      (("P",),      lambda E, P, Q: E.sigma(P),                   lambda a, b, L, n: ((3 - L) * a) % n),
    "add":      (("P", "Q"),  lambda E, P, Q: E.add(P, Q),                  lambda a, b, L, n: (a + b) % n),
    "sub":      (("P", "Q"),  lambda E, P, Q: E.add(P, neg(E, Q)),          lambda a, b, L, n: (a - b) % n),
    "dbl_sub":  (("P", "Q"),  lambda E, P, Q: E.add(E.mul(2, P), neg(E, Q)), lambda a, b, L, n: (2 * a - b) % n),
    "dbl_add":  (("P", "Q"),  lambda E, P, Q: E.add(E.mul(2, P), Q),        lambda a, b, L, n: (2 * a + b) % n),
}

