"""Bounded polynomial checks for the nine small nets in note 240."""
from __future__ import annotations

from itertools import product
from math import isqrt
from typing import NamedTuple

if __package__:
    from .degrees import Family
    from .toy import smaller_root
else:
    from degrees import Family
    from toy import smaller_root

# Weight of E_1^6 (x_2-x_1)^2 plus maximum seed weight (4^2-1).
BOUND = 6*6 + 2*2 + 15
DEGREE = BOUND + 5  # five extra coefficients check the clearing bound


class Series:
    """Fixed-length truncations. Each coefficient has a 24-bit slot."""
    __slots__ = ("p", "a", "packed")

    def __init__(self, p: int, coefficients: list[int]) -> None:
        self.p = p
        self.a = tuple(c % self.p for c in coefficients[:DEGREE+1])
        self.a += (0,)*(DEGREE+1-len(self.a))
        self.packed = sum(c << (24*i) for i, c in enumerate(self.a))

    def __add__(self, other: Series | int) -> Series:
        if isinstance(other, int):
            return Series(self.p, [self.a[0]+other, *self.a[1:]])
        if other.p != self.p:
            raise ValueError("mixed fields")
        return Series(self.p, [a+b for a, b in zip(self.a, other.a)])

    __radd__ = __add__

    def __neg__(self) -> Series:
        return Series(self.p, [-x for x in self.a])

    def __sub__(self, other: Series | int) -> Series:
        return self + (-other)

    def __rsub__(self, other: int) -> Series:
        return (-self) + other

    def __mul__(self, other: Series | int) -> Series:
        if isinstance(other, int):
            return Series(self.p, [a*other for a in self.a])
        if other.p != self.p:
            raise ValueError("mixed fields")
        # The 8-bit field bound gives (DEGREE+1)*(p-1)^2 < 2^24.
        value = self.packed*other.packed
        return Series(self.p, [(value >> (24*i)) & 0xffffff for i in range(DEGREE+1)])

    __rmul__ = __mul__

    def __pow__(self, n: int) -> Series:
        if n < 0:
            return self.inverse()**(-n)
        if n < 2:
            return Series(self.p, [1]) if n == 0 else self
        half = self**(n//2)
        return half*half if n % 2 == 0 else half*half*self

    def inverse(self) -> Series:
        c = pow(self.a[0], -1, self.p)
        out = [c]
        for n in range(1, DEGREE+1):
            out.append(-c*sum(self.a[j]*out[n-j] for j in range(1, n+1)) % self.p)
        return Series(self.p, out)

    def change(self, n: int, delta: int) -> Series:
        v = list(self.a)
        v[n] += delta
        return Series(self.p, v)

    def shift(self, n: int) -> Series:
        return Series(self.p, [0]*n + list(self.a))


def family(p: int, b: int) -> tuple[Series, Series, Series]:
    """Solve the five triangular Tate equations with S as a function of t."""
    a4, a6 = [0]*(DEGREE+1), [0]*(DEGREE+1)
    for j in range(1, DEGREE+1):
        for n in range(j, DEGREE+1, j):
            a4[n] -= 5*j**3
            a6[n] -= (5*j**3+7*j**5)//12
    zero = Series(p, [])
    g, w, r, z, s = Series(p, [1]), zero, zero, zero, zero

    def equations() -> tuple[Series, ...]:
        a = 1-s
        return (a+2*w-g, -w*a+3*r-w*w, r*a+2*z,
                -(z+r*w)*a+3*r*r-2*w*z-g**4*Series(p, a4),
                s+(b-1)*s*s+r**3-z*r*a-z*z-g**6*Series(p, a6))

    for n in range(1, DEGREE+1):
        e1, e2, e3, e4, e5 = (v.a[n] for v in equations())
        ds, dz = -e5, e4
        dr = -e3-2*dz
        dw = e2+3*dr
        dg = e1+2*dw-ds
        g, w, r, z, s = (g.change(n, dg), w.change(n, dw), r.change(n, dr),
                         z.change(n, dz), s.change(n, ds))
    if any(any(e.a) for e in equations()):
        raise ArithmeticError("Tate equations")
    return s, g, r


def tate_x(u: Series) -> Series:
    result = u*(1-u)**-2
    inverse = u.inverse()
    pos = neg = Series(u.p, [1])
    for k in range(1, DEGREE+1):
        pos, neg = pos*u, neg*inverse
        term = k*(pos+neg-2)
        for n in range(k, DEGREE+1, k):
            result += term.shift(n)
    return result


def lift_parameter(u0: int, x: Series) -> Series:
    p = x.p
    deriv = (1+u0)*pow(1-u0, -3, p) % p
    u = Series(p, [u0])
    for n in range(1, DEGREE+1):
        u = u.change(n, (x.a[n]-tate_x(u).a[n])*pow(deriv, -1, p))
    if tate_x(u).a != x.a:
        raise ArithmeticError("Tate abscissa")
    return u


def theta(u: Series) -> Series:
    out = Series(u.p, [])
    for j in range(-isqrt(2*DEGREE)-1, isqrt(2*DEGREE)+2):
        degree = j*(j-1)//2
        if degree <= DEGREE:
            term = (u**j).shift(degree)
            out += -term if j % 2 else term
    return out


def project_branch(s: Series, x: Series, y0: int, y_input: int, b: int) -> Series:
    """Compute the ordinate through y0 and its Lagrange weight."""
    y = Series(s.p, [y0])
    a = (1-s)*x
    rhs = x**3+s+(b-1)*s*s
    deriv_inv = pow(2*y0+a.a[0], -1, s.p)
    for n in range(1, DEGREE+1):
        y = y.change(n, -(y*y+a*y-rhs).a[n]*deriv_inv)
    other = -a-y
    return (y_input-other)*(y-other).inverse()


def to_s(t_series: Series, powers: list[Series]) -> tuple[int, ...]:
    """Triangular substitution using S(t)=-t+O(t^2)."""
    residual = t_series
    out = []
    for n, power in enumerate(powers):
        coefficient = residual.a[n]*pow(power.a[n], -1, power.p) % power.p
        out.append(coefficient)
        residual -= coefficient*power
    if any(out[BOUND+1:]):
        raise ArithmeticError("nonzero tail beyond seed degree bound")
    return tuple(out)


Seed = tuple[int, int]


class Expansion(NamedTuple):
    s: Series
    denominator: Series
    cleared: dict[Seed, Series]


def expand(model: Family) -> Expansion:
    """Compute the cleared Tate series, before any change back to S."""
    curve = model.curve
    p, b = curve.p, curve.b
    s, gamma, r = family(p, b)
    one = Series(p, [1])
    lam = one
    for i in range(1, DEGREE+1):
        lam *= (1-one.shift(i))**3
    options: list[list[tuple[Series, Series]]] = []
    xs = []
    for xi, (x1, y1) in zip(model.xi, (curve.base, curve.target), strict=True):
        # Solve xi*(1-u)^2=u. The second root is the reciprocal.
        root = smaller_root(p, (1+4*xi) % p, b)
        u0 = (2*xi+1-root)*pow(2*xi, -1, p) % p
        x = xi+(x1-xi)*s
        xs.append(x)
        u = lift_parameter(u0, (x-r)*gamma**-2)
        entries = []
        for t0, t in ((u0, u), (pow(u0, -1, p), u.inverse())):
            y0 = t0*t0*pow(1-t0, -3, p) % p
            entries.append((t, project_branch(s, x, y0, y1, b)))
        options.append(entries)
    x, other = xs
    clear = (((1-s)*x)**2+4*(x**3+s+(b-1)*s*s))**6*(other-x)**2
    seeds = {(i, 0): Series(p, []) for i in range(1, 5)}
    seeds.update({(i, -1): Series(p, []) for i in range(-2, 3)})
    for (u, left), (v, right) in product(*options):
        tu, tv, tuv = theta(u), theta(v), theta(u*v)
        for i, j in seeds:
            a1, a2, d = i*i-i*j, j*j-i*j, i*j
            w = ((gamma*lam)**(a1+a2+d-1) * u**(i*(i-1)//2) * v**(j*(j-1)//2)
                 * tu**(-a1) * tv**(-a2) * tuv**(-d) * theta(u**i*v**j))
            seeds[i, j] += left*right*w
    return Expansion(s, clear, {key: clear*value for key, value in seeds.items()})


def at_one_weights(s: Series, bound: int) -> tuple[int, ...]:
    """Weights on [t^j] G(S(t)) for a polynomial G of proven degree <= bound."""
    if not 0 <= bound < DEGREE:
        raise ValueError("need S(t) through one order beyond the polynomial bound")
    if s.a[0] or not s.a[1]:
        raise ValueError("the change of parameter must have order one")
    unit = Series(s.p, list(s.a[1:]))  # S(t)/t
    derivative = Series(s.p, [j*a for j, a in enumerate(s.a) if j])
    kernel = derivative*(1-s).inverse()*unit**(-bound-1)
    return kernel.a[bound::-1]


def at_one(expansion: Expansion) -> dict[Seed, int]:
    """Specialize all nine bounded nets by one linear functional over the field."""
    p = expansion.s.p
    weights = at_one_weights(expansion.s, BOUND)

    def project(series: Series) -> int:
        return sum(a*w for a, w in zip(series.a, weights)) % p

    denominator = project(expansion.denominator)
    if not denominator:
        raise ArithmeticError("singular endpoint")
    inverse = pow(denominator, -1, p)
    return {key: project(value)*inverse % p for key, value in expansion.cleared.items()}


def coefficients(expansion: Expansion) -> tuple[int, dict[Seed, tuple[int, ...]]]:
    """Recover all polynomial coefficients when their individual degrees are needed."""
    powers = [expansion.s**i for i in range(DEGREE+1)]
    denom = sum(to_s(expansion.denominator, powers)) % expansion.s.p
    if not denom:
        raise ArithmeticError("singular endpoint")
    return denom, {key: to_s(value, powers) for key, value in expansion.cleared.items()}


def reconstruct(model: Family) -> tuple[int, dict[Seed, tuple[int, ...]]]:
    """Return the common denominator at one and all nine cleared polynomials."""
    return coefficients(expand(model))
