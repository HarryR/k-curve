"""Prime-field Witt addition and the CM Frobenius calibration of note 166."""
from dataclasses import dataclass

from .frobenius_phase import FrobeniusPhase


def ghost_sum(m, depth, a, b):
    """Coordinates of [a]+[b] via the m-typical ghost polynomials.

    Requires prime m. Each ghost equation is evaluated over integers
    modulo m**(k+1), before dividing by m**k and reducing to F_m.
    """
    if depth < 1:
        raise ValueError("positive depth required")
    digits = []
    for k in range(depth):
        scale = m**k
        n = m*scale
        rest = pow(a, scale, n)+pow(b, scale, n)
        for i, digit in enumerate(digits):
            rest -= m**i * pow(digit, m**(k-i), n)
        digit, rem = divmod(rest % n, scale)
        if rem:
            raise ArithmeticError("nonintegral Witt addition coordinate")
        digits.append(digit)
    return tuple(digits)


def witt_digits(m, depth, x):
    """Teichmüller digits of an integer modulo m**depth, least first."""
    if depth < 1:
        raise ValueError("positive depth required")
    digits = []
    for k in range(depth, 0, -1):
        digit = x % m
        digits.append(digit)
        x = (x-pow(digit, m**(k-1), m**k))//m
    return tuple(digits)


@dataclass(frozen=True)
class WittCarry:
    """Additive carry in units of Fr-1, for one side of a paired lift."""
    side: FrobeniusPhase

    @property
    def modulus(self):
        return self.side.modulus//self.side.prime

    def coefficient(self, a, b):
        """C satisfying T(a)+T(b)-T(a+b)=(Fr-1)C mod m**d."""
        A = self.side
        m = A.prime
        gap = A.teich(a)+A.teich(b)-A.teich(a+b)
        return gap//m * pow((A.frobenius-1)//m, -1, self.modulus) % self.modulus

    def digits(self, a, b):
        return witt_digits(self.side.prime, self.side.depth-1, self.coefficient(a, b))

    def from_phase(self, total, j):
        """Convert relative displacement J to additive units for a nonzero sum."""
        A = self.side
        if total % A.prime == 0:
            raise ValueError("a zero sum has no relative phase")
        delta = pow(A.frobenius, j, A.modulus)-1
        return (A.teich(total)*(delta//A.prime)
                * pow((A.frobenius-1)//A.prime, -1, self.modulus)) % self.modulus
