"""Small exact check of the factored quotient in (Z/m)[t]/(t^N)."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt

from laurent import check, triangular


@dataclass(frozen=True)
class Series:
    modulus: int
    coefficients: tuple[int, ...]

    def __post_init__(self) -> None:
        if self.modulus < 2 or not self.coefficients:
            raise ValueError("expected modulus >= 2 and a positive series length")
        object.__setattr__(self, "coefficients", tuple(c % self.modulus for c in self.coefficients))

    def constant(self, c: int) -> Series:
        return Series(self.modulus, (c,)+(0,)*(len(self.coefficients)-1))

    def combine(self, other: Series, multiply: bool) -> Series:
        a, b = self.coefficients, other.coefficients
        if self.modulus != other.modulus or len(a) != len(b):
            raise ValueError("different rings")
        if multiply:
            return Series(self.modulus, tuple(sum(a[i]*b[k-i] for i in range(k+1))
                                              for k in range(len(a))))
        return Series(self.modulus, tuple(x+y for x, y in zip(a, b, strict=True)))

    def __add__(self, other: Series) -> Series:
        return self.combine(other, False)

    def __mul__(self, other: Series) -> Series:
        return self.combine(other, True)

    def scale_shift(self, c: int, k: int) -> Series:
        n = len(self.coefficients)
        if not 0 <= k <= n:
            raise ValueError("invalid shift")
        return Series(self.modulus, (0,)*k+tuple(c*x for x in self.coefficients[:n-k]))

    def inverse(self) -> Series:
        a = self.coefficients
        inv = pow(a[0], -1, self.modulus)
        out = [inv]
        for k in range(1, len(a)):
            out.append(-inv*sum(a[i]*out[k-i] for i in range(1, k+1)) % self.modulus)
        return Series(self.modulus, tuple(out))


def power_sum(z: Series, m: int) -> tuple[Series, Series]:
    """Return z^m and 1+...+z^(m-1) without dividing by 1-z."""
    if m < 0:
        raise ValueError("expected a nonnegative length")
    one = z.constant(1)
    p, s = one, z.constant(0)
    for bit in bin(m)[2:]:
        p, s = p*p, s*(one+p)
        if bit == "1":
            p, s = p*z, s+p
    return p, s


def regular(z: Series) -> Series:
    """J(z,t) = Theta(z,t)/(1-z), with the common zero already removed."""
    n = len(z.coefficients)
    inverse = z.inverse()
    result = factor = z.constant(1)
    for j in range(2, 1+(1+isqrt(1+8*(n-1)))//2):
        factor = factor*inverse
        term = factor*power_sum(z, 2*j-1)[1]
        result = result+term.scale_shift((-1)**(j+1), triangular(j))
    return result


def quotient(z: Series, b: int) -> Series:
    check(b, len(z.coefficients)-1)
    power, total = power_sum(z, b)
    return total*regular(power)*regular(z).inverse()
