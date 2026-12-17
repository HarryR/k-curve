"""Pointwise slope recovery and profile readings for note 240."""
from typing import NamedTuple, TypeAlias

Point: TypeAlias = tuple[int, int]


class Profile(NamedTuple):
    minus: int
    plus: int
    turn: int
    twice: int

    def slope(self, p: int, beta: int) -> int:
        """Note 82. Reduce the cross term divided by N(u)."""
        area = (self.plus - self.minus)//2
        energy = self.minus + area
        a = (energy + self.twice - self.turn)//2
        trace = 2*energy - self.turn - area - a
        return ((trace+area)//2 + area*beta)*pow(a, -1, p) % p


def recover(p: int, b: int, t: int, t2: int) -> Point:
    """Invert two valid radial slopes on an odd-order model, with x*y nonzero."""
    if not t % p or not t2 % p:
        raise ValueError("need nonzero slopes")
    c = t*pow(3, -1, p) % p
    m = t2*pow(c, -1, p) % p
    if (m-2)*(2*m-3) % p == 0:
        raise ValueError("singular slope pair")
    scale = b*pow(8*pow(c, 6, p)*(2*m-3), -1, p) % p
    r = (1-scale)*pow(m-2, -1, p) % p
    x = 4*c*c*(r+2) % p
    y = t*x % p
    if not x or not r or (y*y-x**3-b) % p or (2*r*r+(2+m)*r-1) % p:
        raise ValueError("inconsistent slope pair")
    return x, y
