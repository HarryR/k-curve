"""Independent contact check by division polynomials on the moving Weierstrass curve."""
from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

from sympy import Poly
from contact import column
from torus import Algebra, U, polynomial

NOTES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NOTES/"242_code"))
from blocks import Trial, mixed_plan, models
from annihilator import annihilator
from deformation import Series
from toy import Toy, multiple


def affine_error(p: int, b: int, m: int, x0: int, x1: int, y0: int, y1: int) -> Series:
    """x([m]R(S)) minus the proposed affine abscissa. Both y inputs denote abscissas."""
    if m <= 1 or not m % 2:
        raise ValueError("odd multiplier greater than one required")
    S = Series(p, [0, 1])
    X, Y = x0+(x1-x0)*S, y0+(y1-y0)*S
    a6 = S+(b-1)*S*S
    b2, b6, b8 = (1-S)**2, 4*a6, (1-S)**2*a6
    H = 4*X**3+b2*X**2+b6
    H2 = H*H

    @lru_cache(maxsize=None)
    def psi(j: int) -> Series:
        # Divide even-index polynomials by psi_2. Then H = psi_2^2.
        if j <= 2:
            return Series(p, [int(j > 0)])
        if j == 3:
            return 3*X**4+b2*X**3+3*b6*X+b8
        if j == 4:
            return 2*X**6+b2*X**5+10*b6*X**3+10*b8*X**2+b2*b8*X-b6*b6
        k = j//2
        if j % 2:
            left = psi(k+2)*psi(k)**3
            right = psi(k-1)*psi(k+1)**3
            return left-H2*right if k % 2 else H2*left-right
        return psi(k)*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2)

    return X-Y-H*psi(m-1)*psi(m+1)*psi(m)**-2


class Hit(NamedTuple):
    trace: int
    xi: int
    xi_m: int
    scale: int
    degree: int
    coefficient: int


def survivors(f: Poly, scale: Poly, c: Toy, m: int, order: int) -> tuple[Hit, ...]:
    """Factor only the surviving roots. Identify u with its inverse."""
    p = c.p
    endpoint = multiple(p, c.base, m)
    if endpoint is None:
        raise ValueError("infinite endpoint")
    output: dict[int, Hit] = {}
    for g, _ in f.factor_list()[1]:
        u = Algebra(g).generator
        def ground(r: Poly) -> int:
            if r.degree() > 0:
                raise ArithmeticError("expected an element of the base field")
            return int(r.nth(0)) % p

        tr = ground(polynomial(u+u.inverse()))
        if tr in output:
            continue
        x0 = ground(polynomial(column(u).xi))
        y0 = ground(polynomial(column(u**(m % order)).xi))
        d = ground(scale.rem(g))
        err = affine_error(p, c.b*d**3 % p, m, x0, c.base[0]*d % p, y0, endpoint[0]*d % p)
        degree = next((j for j, a in enumerate(err.a) if a), None)
        if degree is None:
            raise ArithmeticError("contact exceeds the independent check precision")
        output[tr] = Hit(tr, x0, y0, d, degree, err.a[degree])
    if 2*len(output) != f.degree():
        raise ArithmeticError("expected complete reciprocal pairs")
    return tuple(output[k] for k in sorted(output))
