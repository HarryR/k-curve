"""The cyclotomic 4-torus T = (Z[zeta_12] (x) R)/Z[zeta_12], a rank-4 SIBLING of
the rank-2 curve that counts fixed points by the SAME law: power a map, subtract
it from the identity, take the norm.

Z[zeta_12] is the compositum Z[omega].Z[i] (12 = lcm(4,6), phi(12) = 4), the
honest rank-4 home where the hexagonal (mu_6) and square (mu_4) symmetries sit
together inside mu_12 -- the 4-vs-6 reconciliation the D_4/Hurwitz square-metric
lift could not provide. The minimal polynomial is Phi_12(x) = x^4 - x^2 + 1.

The automorphism is multiplication by the unit U = 1 + zeta. Its fixed-point
group is

    Fix_T(U^n) = L/(1 - U^n)L,   #Fix = N(1 - U^n) = |det of mult-by-(1-U^n)|,

the exact analogue of the curve's #E(F_{p^n}) = N(1 - pi^n). The structure is the
Smith normal form of that 4x4 integer matrix (here, unlike the rank-2 cyclic
curve module, several invariant factors can be nontrivial).
"""
from __future__ import annotations

from itertools import combinations, product
from math import gcd
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from .gauss import GaussFrame, Zi

# A 4x4 integer matrix (rows of 4 ints).
Matrix = list[list[int]]

# Phi_12 reduction: x^4 = x^2 - 1,  x^5 = x^3 - x,  x^6 = -1.
_PHI12 = (1, 0, -1, 0, 1)   # 1 - x^2 + x^4 (ascending), for reference


class Z12:
    """An element c0 + c1*z + c2*z^2 + c3*z^3 of Z[zeta_12] (z = zeta_12)."""

    __slots__ = ("c",)

    def __init__(self, c0: int = 0, c1: int = 0, c2: int = 0, c3: int = 0):
        self.c = (c0, c1, c2, c3)

    @classmethod
    def from_omega(cls, a: int, b: int) -> "Z12":
        """Embed a + b*omega in Z[omega] into Z[zeta_12] via omega = zeta^2 - 1."""
        return cls(a - b, 0, b, 0)

    @classmethod
    def from_gauss_coords(cls, g0: Zi, g1: Zi) -> "Z12":
        """Reconstruct g0 + g1*zeta from the Gaussian basis {1, zeta}."""
        return cls(g0.a - g1.b, g1.a, g1.b, g0.b)

    @classmethod
    def from_gauss_frame(cls, frame: GaussFrame) -> "Z12":
        """Recover a torus element from its exact Gaussian frame."""
        return cls.from_gauss_coords(*frame.vector)

    def __add__(self, o: "Z12") -> "Z12":
        return Z12(*(a + b for a, b in zip(self.c, o.c)))

    def __sub__(self, o: "Z12") -> "Z12":
        return Z12(*(a - b for a, b in zip(self.c, o.c)))

    def __mul__(self, o: "Z12") -> "Z12":
        p = [0] * 7                                   # product, degree <= 6
        for i, a in enumerate(self.c):
            if a:
                for j, b in enumerate(o.c):
                    p[i + j] += a * b
        # reduce mod Phi_12, highest powers first
        p[0] -= p[6]; p[6] = 0                         # x^6 = -1
        p[3] += p[5]; p[1] -= p[5]; p[5] = 0           # x^5 = x^3 - x
        p[2] += p[4]; p[0] -= p[4]; p[4] = 0           # x^4 = x^2 - 1
        return Z12(p[0], p[1], p[2], p[3])

    def __pow__(self, e: int) -> "Z12":
        if e < 0:
            raise ValueError("negative exponents are unsupported for Z12")
        r, base = ONE12, self
        while e:
            if e & 1:
                r = r * base
            base = base * base
            e >>= 1
        return r

    def mul_matrix(self) -> Matrix:
        """4x4 integer matrix of multiplication-by-self on the basis 1,z,z^2,z^3
        (columns = self*z^j). det = field norm N(self)."""
        z = Z12(0, 1, 0, 0)
        cols = [self, self * z, self * (z * z), self * (z * z * z)]
        return [[cols[j].c[i] for j in range(4)] for i in range(4)]

    def norm(self) -> int:
        return abs(_det4(self.mul_matrix()))

    def gauss_coords(self) -> "tuple[Zi, Zi]":
        """Coordinates (g0, g1) in the Z[i]-module basis {1, zeta}: self = g0 + g1*zeta,
        using zeta^2 = 1 + i*zeta, zeta^3 = i. Exact. The Q(i)/crossing view (note 52)."""
        from .gauss import z12_to_gauss
        return z12_to_gauss(self.c)

    def gauss_frame(self) -> "GaussFrame":
        """The faithful Q(i)-direction frame of this torus element (its Z[i]-slope's
        canonical CF word + Gaussian content). dlog-free; frames the crossing direction,
        does not realise the crossing (notes 29, 32)."""
        from .gauss import GaussFrame
        return GaussFrame.from_z12(self.c)

    def __eq__(self, o: object) -> bool:
        return isinstance(o, Z12) and self.c == o.c

    def __hash__(self) -> int:
        return hash(self.c)

    def __repr__(self) -> str:
        return f"Z12{self.c}"


ZERO12 = Z12()
ONE12 = Z12(1)
ZETA12 = Z12(0, 1, 0, 0)


class Torus:
    """The 4-torus with automorphism U = 1 + zeta_12 (overridable)."""

    def __init__(self, U: Optional[Z12] = None):
        self.U = U if U is not None else ONE12 + ZETA12

    def displacement(self, n: int) -> Z12:
        """1 - U^n, whose lattice L/(.)L is the fixed-point group of U^n."""
        return ONE12 - self.U ** n

    def _finite_displacement(self, n: int) -> Z12:
        displacement = self.displacement(n)
        if displacement == ZERO12:
            raise ValueError("the iterate fixes the entire torus")
        return displacement

    def fix_order(self, n: int) -> int:
        """#Fix_T(U^n) = N(1 - U^n) when the fixed-point group is finite."""
        return self._finite_displacement(n).norm()

    def fix_structure(self, n: int) -> tuple[int, ...]:
        """Nontrivial invariant factors of the finite fixed group. () means trivial."""
        d = _smith_invariant_factors(self._finite_displacement(n).mul_matrix())
        return tuple(x for x in d if x != 1)

    # --- the prime-by-prime mechanism of fix_order (residue orders of U) ------
    def _residue_data(self, p: int) -> list[tuple[int, int, int]]:
        """Per prime P of Z[zeta_12] over p: (residue-field degree, ramification
        multiplicity, multiplicative order of U in O/P). From the factorisation of
        Phi_12 mod p; U is read as the polynomial self.U.c in zeta."""
        from sympy.polys.galoistools import gf_factor, gf_pow_mod, gf_rem
        from sympy.polys.domains import ZZ
        from sympy import factorint
        phi = [1, 0, -1, 0, 1]                      # Phi_12 = x^4 - x^2 + 1, high->low
        _, facs = gf_factor(phi, p, ZZ)
        u = [self.U.c[3], self.U.c[2], self.U.c[1], self.U.c[0]]   # U in t=zeta, high->low
        data = []
        for g, mult in facs:
            d = len(g) - 1
            base = gf_rem(u, g, p, ZZ)
            if base in ([], [0]):                   # U == 0 mod P: U is not a unit there
                continue
            e = p ** d - 1                          # |residue-field units|
            order = e
            for q in factorint(e):
                while order % q == 0 and gf_pow_mod(base, order // q, g, p, ZZ) == [1]:
                    order //= q
            data.append((d, mult, order))
        return data

    def unit_residue_orders(self, p: int) -> tuple[int, ...]:
        """The multiplicative orders of U in the residue fields O/P, one per prime
        P over p (the distinct irreducible factors of Phi_12 mod p). The mechanism
        of divisibility:

            p | fix_order(n)  <=>  n is divisible by one of these orders.

        p = 3 is the ramified prime: a single order 8 = |F_9^*|, so U = 1 + zeta is
        a PRIMITIVE ROOT of the residue field F_9 (and 3 | fix_order(n) iff 8 | n).
        A split prime like 13 gives several orders ({2,3,4,12})."""
        return tuple(sorted({o for _, _, o in self._residue_data(p)}))

    def fix_order_valuation(self, p: int, n: int) -> int:
        """v_p(fix_order(n)) -- exact. It is 0 unless some order in
        unit_residue_orders(p) divides n; then a lifting-the-exponent in that
        order. At the RAMIFIED prime 3 the lift is doubled:

            v_3(fix_order(n)) = 0            (8 does not divide n)
                              = 2 + 4*v_3(n/8)   (8 | n),

        the e=2 correction -- the k-curves shadow of 'Frobenius breaks at 3'."""
        if p < 2:
            raise ValueError("the valuation base must be at least 2")
        f = self.fix_order(n)
        k = 0
        while f % p == 0:
            f //= p
            k += 1
        return k


# --- integer linear algebra --------------------------------------------------
def _det4(m: Matrix) -> int:
    """Exact determinant by Bareiss elimination, including minors of the 4x4 matrix."""
    a = [row[:] for row in m]
    n, prev, sign = len(a), 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:                              # pivot swap
            for i in range(k + 1, n):
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def _smith_invariant_factors(m: Matrix) -> list[int]:
    """Smith invariant factors from the gcd of minors at each size.

    The product of the first k factors is the kth determinantal divisor.
    Enumerating minors is small and predictable for the torus's 4x4 matrix.
    """
    rows, cols = len(m), len(m[0])
    factors = []
    previous = 1
    for rank in range(1, min(rows, cols) + 1):
        divisor = 0
        row_sets = combinations(range(rows), rank)
        col_sets = combinations(range(cols), rank)
        for row_indices, col_indices in product(row_sets, col_sets):
            minor = [[m[i][j] for j in col_indices] for i in row_indices]
            divisor = gcd(divisor, _det4(minor))
            if divisor == previous:
                break
        if divisor == 0:
            break
        factors.append(divisor // previous)
        previous = divisor
    return factors
