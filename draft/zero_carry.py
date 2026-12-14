"""Prime-power closure of normalized triangles. Requires a prime m > 3."""
from itertools import permutations


def gap(m, r, depth=2):
    """1 + T(r) - T(1+r) modulo m**depth in integer units."""
    if depth < 1:
        raise ValueError("positive depth required")
    e = m**(depth-1)
    modulus = m*e
    return (1 + pow(r, e, modulus) - pow(1+r, e, modulus)) % modulus


def orbit(m, r):
    """All finite ratios obtained by reordering the edges."""
    return {b*pow(a, -1, m) % m for a, b, _ in permutations((1, r, -1-r)) if a % m}


def kind(m, r):
    """Classify the geometry of a ratio independently of its closure."""
    r %= m
    if r in (0, m-1):
        return 'degenerate'
    if (r*r+r+1) % m == 0:
        return 'cubic'
    if r in (1, m-2, (m-1)//2):
        return 'repeated'
    return 'generic'


def child_split(m, r, depth=2):
    """Return (sum, difference) of the two gaps using a centered triangle."""
    n = m**depth
    if depth < 1:
        raise ValueError("positive depth required")

    def T(x):
        return pow(x, n//m, n)

    a, b, two = T(r), T(r+1), T(2)
    total = 2-two + two*(1+a-b)
    difference = two*(a+b)-2*T(2*r+1)
    return total % n, difference % n


def ratio_from_gap_unit(m, depth, parent, unit):
    """Recover r from nonzero B(r) and U(r)=1+B(r)/T(1+r).

    Inputs are compatible residues modulo m**depth. A zero gap supplies
    no such ratio. Opposite edges have no relative unit.
    """
    if depth < 2:
        raise ValueError("need depth at least two")
    n = m**depth
    a, b = parent % n, (unit-1) % n
    if not a or not b or a % m or b % m:
        raise ValueError("need nonzero gap and nontrivial principal unit")
    while a % m == b % m == 0:
        a //= m
        b //= m
    if not a % m or not b % m:
        raise ValueError("incompatible valuations")
    return (a*pow(b, -1, m)-1) % m
