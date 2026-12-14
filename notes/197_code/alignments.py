"""Exact collinearity of the nested viewer markers. Run python3 -m notes.197_code.alignments."""
from sympy import Poly, expand, factor, gcd, symbols

z = symbols('z')


def marker(radius, longitude, tube):
    """200 times (X+iY, X-iY, iZ) for z=exp(i theta), tube radius 7R/100."""
    radial = radius*(200 + 7*(z**tube + z**(-tube)))
    return (radial*z**longitude, radial*z**(-longitude),
            7*radius*(z**tube - z**(-tube)))


def difference(A, B):
    return tuple(a-b for a, b in zip(A, B))


def minor(u, v, j, k):
    # Longitude + absolute tube frequency <= 29. Clear both factors'
    # negative exponents and discard any powers of z since |z| = 1.
    p = Poly(expand(z**58*(u[j]*v[k]-u[k]*v[j])), z)
    return p.exquo(Poly(z**p.terms()[-1][0][0], z))


def check(radii, folded):
    period, tubes = (208, (1, -1, 1)) if folded else (624, (3, 13, 16))
    C, F, E = [marker(*args) for args in zip(radii, (1, 16, 13), tubes)]
    u, v = difference(F, C), difference(E, C)
    above = minor(u, v, 0, 1)
    space = gcd(gcd(above, minor(u, v, 1, 2)), minor(u, v, 2, 0))
    expected = (z**2-1)*((z**2-z+1)*(7*z**2+200*z+7) if folded else 1)
    assert space.monic() == Poly(expected, z).monic()
    grid = Poly(z**period-1, z)
    assert gcd(space, grid) == Poly(z**2-1, z)
    assert gcd(above, grid) == Poly(z**(2 if folded else 6)-1, z)
    print(radii, 'period', period, '3D factors', factor(space.primitive()[1].as_expr()),
          'integer steps', (0, period//2))


if __name__ == '__main__':
    for radii in ((624, 48, 39), (880, 578, 286)):
        for folded in (False, True):
            check(radii, folded)
