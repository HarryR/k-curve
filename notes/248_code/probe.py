"""Independent fixed-index test of Tate reconstruction on the new pencil."""
from __future__ import annotations

import sys
from itertools import product
from pathlib import Path
from typing import NamedTuple

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from cutoff import models, weight
from deformation import DEGREE, Series, lift_parameter, theta
from nets import FixedNet
from toy import Point, Toy, smaller_root


class Chart(NamedTuple):
    gamma: Series
    s: Series
    a: Series
    b: Series


def chart(c: Toy, scale: int) -> Chart:
    p = c.p
    d = scale**2*pow(12, -1, p) % p
    A4, A6 = [0]*(DEGREE+1), [0]*(DEGREE+1)
    for j in range(1, DEGREE+1):
        for k in range(j, DEGREE+1, j):
            A4[k] -= 5*j**3
            A6[k] -= (5*j**3+7*j**5)//12
    a = Series(p, A4)-pow(48, -1, p)
    b = Series(p, A6)-pow(12, -1, p)*Series(p, A4)+pow(864, -1, p)
    gamma = Series(p, [scale])
    jac_inv = -scale*pow(4*(c.b+d**3), -1, p) % p

    def solve_s() -> Series:
        return 1+pow(3*d**2, -1, p)*gamma**4*a

    def linear_b(s: Series) -> Series:
        return 2*d**3+(c.b-2*d**3)*s

    for j in range(1, DEGREE+1):
        residual = linear_b(solve_s())-gamma**6*b
        gamma = gamma.change(j, -residual.a[j]*jac_inv)
    s = solve_s()
    if s.a[0] or not s.a[1] or any((linear_b(s)-gamma**6*b).a):
        raise ArithmeticError("invalid chart")
    return Chart(gamma, s, gamma**4*a, gamma**6*b)


def split_scale(c: Toy) -> int:
    """Only for the two-column check, avoiding extension arithmetic in the probe."""
    for g in range(1, 2*c.p.bit_length()+1):
        d = g*g*pow(12, -1, c.p) % c.p
        if all((x-d) % c.p and pow(x+2*d, (c.p-1)//2, c.p) == 1
               for x, _ in (c.base, c.target)):
            return g
    raise ValueError("no split chart in this probe's trial budget")


def branches(c: Toy, data: Chart, point: Point) -> tuple[tuple[Series, Series], ...]:
    p, (x, y) = c.p, point
    X = x*data.gamma**-2-pow(12, -1, p)
    xi = X.a[0]
    root = smaller_root(p, (1+4*xi) % p, c.b)
    start = (2*xi+1-root)*pow(2*xi, -1, p) % p
    u = lift_parameter(start, X)
    y0 = data.gamma.a[0]**3*start*(1+start)*pow(2*(1-start)**3, -1, p) % p
    ordinate = Series(p, [y0])
    rhs = x**3+x*data.a+data.b
    for j in range(1, DEGREE+1):
        ordinate = ordinate.change(j, (rhs-ordinate**2).a[j]*pow(2*y0, -1, p))
    plus = (y+ordinate)*(2*ordinate)**-1
    return ((u, plus), (u.inverse(), 1-plus))


def coefficients(s: Series, value: Series) -> tuple[int, ...]:
    result = []
    power = s**0
    for j in range(DEGREE+1):
        coeff = value.a[j]*pow(power.a[j], -1, s.p) % s.p
        result.append(coeff)
        value -= coeff*power
        power *= s
    return tuple(result)


def probe(c: Toy) -> list[tuple[str, int, int]]:
    """Compare coefficients past the cap and evaluation at S=1 to independent nets."""
    p = c.p
    data = chart(c, split_scale(c))
    unit = Series(p, [1])
    common = data.gamma
    for j in range(1, DEGREE+1):
        common *= (1-unit.shift(j))**3
    net = FixedNet(c, True)
    zero = Series(p, [])
    caps: dict[str, tuple[int, int]] = {}
    sums: dict[str, Series] = {}
    for (u, left), (v, right) in product(branches(c, data, c.base), branches(c, data, c.target)):
        U, V, UV = theta(u), theta(v), theta(u*v)

        def W(i: int, j: int) -> Series:
            a, b, h = i*i-i*j, j*j-i*j, i*j
            return (common**(a+b+h-1)*u**(i*(i-1)//2)*v**(j*(j-1)//2)
                    *U**-a*V**-b*UV**-h*theta(u**i*v**j))

        def add(name: str, value: Series, degree: int, expected: int) -> None:
            sums[name] = sums.get(name, zero)+left*right*value
            caps[name] = degree, expected % p

        for i, j in ((2, 0), (4, 0), (3, 2), (3, -2), (-2, -3), (6, 3)):
            add(f"W({i},{j})", W(i, j), weight((i, j))//4, net((i, j)))
        for m in (3, 5, 7):
            # W_(1,-1) equals a nonzero signed abscissa difference.
            C = W(m, -m)*W(1, -1)**-1
            qweight = (m*m-1)*(weight((1, -1))+1)
            target = net.quotient(m, (1, -1))
            add(f"C{m}", C, qweight//4, target)
            add(f"product{m}", C*W(3, 2), (qweight+weight((3, 2)))//4,
                target*net((3, 2)))
    checks = []
    for name, value in sums.items():
        cap, expected = caps[name]
        coeffs = coefficients(data.s, value)
        actual = max((i for i, a in enumerate(coeffs) if a), default=-1)
        if cap >= DEGREE or actual > cap or sum(coeffs[:cap+1]) % p != expected:
            raise ArithmeticError((c, name, cap, actual, expected, sum(coeffs) % p))
        checks.append((name, cap, actual))
    return checks


if __name__ == "__main__":
    for curve in models():
        print(curve.p, curve.b, probe(curve), flush=True)
