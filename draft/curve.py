"""The Curve context: field F_p = Z[omega]/(pi_E), the lift xi, and the forward
group law.

pi_E is the canonical (Frobenius) Eisenstein associate, pi_E = a + f*omega with
4p = t^2 + 3 f^2, t = p + 1 - #E. The order #E is curve metadata (public), not a
point's scalar / discrete log.
"""
from __future__ import annotations

from math import gcd, isqrt
from typing import TYPE_CHECKING, Optional

from .eisenstein import Eis, ONE, UNITS, eis_gcd

if TYPE_CHECKING:
    from .base import Point
    from .coordinate import Coordinate
    from .extension import ExtensionCurve
    from .quarter_turn import QuarterTurnTwist
    from .torus import Torus


def eisenstein_prime(p: int) -> Eis:
    """A primary Eisenstein prime pi (a = 2, b = 0 mod 3) with N(pi) = p, for
    p = 1 mod 3. Cornacchia on x^2 + 3y^2 = p (sqrt(-3) = 1 + 2w), then the
    primary unit-associate. O(polylog p)."""
    from sympy.ntheory import sqrt_mod
    if p % 3 != 1:
        raise ValueError("need p = 1 mod 3")
    r = int(sqrt_mod(-3, p))
    a0, a1 = p, r
    while a1 * a1 > p:
        a0, a1 = a1, a0 % a1
    x = a1
    y2, rem = divmod(p - x * x, 3)
    y = isqrt(y2)
    if rem or y * y != y2:
        raise ValueError(f"Cornacchia failed for p={p}")
    return Eis(x + y, 2 * y).primary_associate()        # (x + y*sqrt(-3))


def j0_order(p: int, b: int) -> int:
    """#E(F_p) for y^2 = x^3 + b, p = 1 mod 3, by the sextic-character closed form
    (Ireland & Rosen, A Classical Introduction to Modern Number Theory, Ch. 18
    Sec. 3, Thm 4; Gauss via Jacobi sums):

        #E = p + 1 + Tr(conj(chi) . pi),   chi = (4b/pi)_6 in mu_6,

    with pi primary. One modular sqrt + one modexp -- full cryptographic size,
    no scan. (Cross-checked against the brute Curve.toy count and secp256k1.)"""
    return _j0_order_from_primary(eisenstein_prime(p), b)


def _j0_order_from_primary(pi: Eis, b: int) -> int:
    """Same order formula when the primary prime over p is already known."""
    p = pi.norm()
    r = (-pi.a * pow(pi.b, -1, p)) % p                   # w -> r in Z[w]/pi = F_p
    z = pow(4 * b % p, (p - 1) // 6, p)
    chi = next(u for u in UNITS if (u.a + u.b * r) % p == z)
    return p + 1 + (chi.conj() * pi).trace()             # Tr(c + dw) = 2c - d


def _sextic_nonresidue(p: int) -> int:
    """A g that is neither a square nor a cube mod p, so it generates
    F_p^* / (F_p^*)^6 -- enough for the six sextic twists, without factoring p-1."""
    h2, h3 = (p - 1) // 2, (p - 1) // 3
    g = 2
    while pow(g, h2, p) == 1 or pow(g, h3, p) == 1:
        g += 1
    return g


def _module_structure(m: Eis) -> tuple[int, int]:
    """Group structure of the cyclic Z[omega]-module Z[omega]/(m) as invariant
    factors (d1, d2), d1 | d2, d1*d2 = N(m). This is the Smith normal form of
    multiplication-by-m, [[A,-B],[B,A-B]] for m = A+B*omega: the gcd of the
    entries is d1 = gcd(A,B) and the determinant is N(m) (Lenstra, CM structure
    of elliptic curves). For a curve point group m = 1 - u^n pi^n."""
    d1 = gcd(m.a, m.b)
    if d1 == 0:                                  # m = 0: the whole torus
        return (0, 0)
    return (d1, m.norm() // d1)


def _rational_torsion_x_count(pi: Eis, m: int, n: int) -> int:
    """Count rational roots of psi_m for odd m and psi_m/y for even m."""
    if m < 1 or m % pi.norm() == 0:
        raise ValueError("torsion index must be positive and prime to the characteristic")
    if n < 1:
        raise ValueError("extension degree must be positive")
    modulus = Eis(m)
    frobenius = pow(pi, n, modulus)
    fixed = eis_gcd(modulus, frobenius - ONE).norm()
    negated = eis_gcd(modulus, frobenius + ONE).norm()
    # The intersection is the rational m-torsion fixed by negation. Its
    # contribution cancels when counting orbits on the union by Burnside.
    excluded = 1 if m % 2 else eis_gcd(Eis(2), frobenius - ONE).norm()
    return (fixed + negated) // 2 - excluded


# SEC 2 prime Koblitz ("k1") curves
CURVES = {
    "secp160k1": dict(
        p=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFAC73, b=7,
        Gx=0x3B4C382CE37AA192A4019E763036F4F5DD4D7EBB,
        Gy=0x938CF935318FDCED6BC28286531733C3F03C4FEE,
        n=0x0100000000000000000001B8FA16DFAB9ACA16B6B3),
    "secp192k1": dict(
        p=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFEE37, b=3,
        Gx=0xDB4FF10EC057E9AE26B07D0280B7F4341DA5D1B1EAE06C7D,
        Gy=0x9B2F2F6D9C5628A7844163D015BE86344082AA88D95E2F9D,
        n=0xFFFFFFFFFFFFFFFFFFFFFFFE26F2FC170F69466A74DEFD8D),
    "secp224k1": dict(
        p=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFE56D, b=5,
        Gx=0xA1455B334DF099DF30FC28A169A467E9E47075A90F7E650EB6B7A45C,
        Gy=0x7E089FED7FBA344282CAFBD6F7E319F7C0B0BD59E2CA4BDB556D61A5,
        n=0x010000000000000000000000000001DCE8D2EC6184CAF0A971769FB1F7),
    "secp256k1": dict(
        p=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F, b=7,
        Gx=0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
        Gy=0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
        n=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141),
}


def _prime_factors(m: int) -> set[int]:
    fs, d = set(), 2
    while d * d <= m:
        while m % d == 0:
            fs.add(d)
            m //= d
        d += 1
    if m > 1:
        fs.add(m)
    return fs


def _roots_of_unity(p: int, m: int) -> list[int]:
    """The m-th roots of unity in F_p as [zeta^0, ..., zeta^(m-1)] for a
    primitive m-th root zeta. Requires m | p-1."""
    qs = _prime_factors(m)
    for g in range(2, p):
        z = pow(g, (p - 1) // m, p)
        if z != 1 and all(pow(z, m // q, p) != 1 for q in qs):
            return [pow(z, k, p) for k in range(m)]
    raise ValueError(f"no primitive {m}-th root of unity mod {p}")


def frobenius_from_orders(p: int, order: int) -> Eis:
    """Oriented pi with norms p and order for pi and pi-1 (note 130).

    This checks the CM norm equations. Primality and curve model checks
    belong to the caller.
    """
    t = p + 1 - order
    d = 4*p - t*t
    if d <= 0:
        raise ValueError("expected a nonreal CM period")
    f = isqrt(d // 3)
    if 3*f*f != d or (t+f) % 2:
        raise ValueError("not a j=0 CM curve with this (p, order)")
    return Eis((t+f)//2, f)


class Curve:
    def __init__(self, p: int, b: int, order: int, name: Optional[str] = None):
        self.p, self.b, self.order, self.name = p, b, order, name

        self.pi = frobenius_from_orders(p, order)
        self.t = self.pi.trace()
        self.beta = (-self.pi.a) * pow(self.pi.b, -1, p) % p   # omega mod pi_E
        self._rootcache = {}

    # ---- Dirichlet / power-residue characters on the field side -----------
    def chi(self, e: int, m: int) -> int:
        """The m-th power-residue (Dirichlet) character of e in F_p, as the
        curve-independent index k with e^((p-1)/m) = zeta_m^k (0 <= k < m);
        -1 for e == 0. m=2 is the quadratic residue bit, m=3 the cubic, m=6 the
        sextic character. These are multiplicative (chi(omega e)=chi(omega)chi(e))
        -- the field-side norm-shell / sector label; dlog-free. Requires m | p-1
        (true for m in {2,3,6} on a j=0 curve, since p = 1 mod 6)."""
        p = self.p
        if (p - 1) % m:
            raise ValueError(f"no order-{m} character: {m} does not divide p-1")
        e %= p
        if e == 0:
            return -1
        roots = self._rootcache.get(m)
        if roots is None:
            roots = self._rootcache[m] = _roots_of_unity(p, m)
        return roots.index(pow(e, (p - 1) // m, p))

    @classmethod
    def named(cls, name: str) -> "Curve":
        c = CURVES[name]
        return cls(c["p"], c["b"], c["n"], name)

    @classmethod
    def toy(cls, p: int, b: int) -> "Curve":
        """A small test curve, counted by brute quadratic-character sum in O(p).
        Toy-only -- kept as an independent cross-check of the closed form j0.
        Use Curve.j0 at scale."""
        if p % 3 != 1:
            raise ValueError("need p = 1 mod 3 for a j=0 curve")
        if p > 10 ** 7:
            raise ValueError("toy point-counting is O(p); use Curve.j0 at scale")

        def leg(a):
            a %= p
            return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)

        order = 1 + p + sum(leg(x * x * x + b) for x in range(p))
        return cls(p, b, order)

    @classmethod
    def j0(cls, p: int, b: int) -> "Curve":
        """A j=0 curve y^2 = x^3 + b, order by the closed form j0_order -- one
        modular sqrt + one modexp, so full cryptographic size (no scan)."""
        return cls(p, b, j0_order(p, b))

    # ---- the field <-> lattice bridge --------------------------------------
    def lift(self, e: int) -> Eis:
        """xi(e): the minimal-norm Eisenstein representative of e mod pi_E."""
        return Eis(e % self.p) % self.pi

    def ev(self, z: Eis) -> int:
        """Evaluate a + b*omega back to F_p: a + b*beta."""
        return (z.a + z.b * self.beta) % self.p

    def lift_carry(self, x: int, y: int) -> Eis:
        """The base-pi carry of coordinate addition: xi(x) + xi(y) = xi(x+y) +
        kappa*pi_E, kappa in {0} u mu_6. So F_p addition of lifts is add-then-
        subtract-the-nearest-pi; GLV (x -> beta x) is carry-free. Returns kappa."""
        return (self.lift(x) + self.lift(y)).round_div(self.pi)

    # ---- the forward group law (explicit; never used to search a dlog) -----
    def add(self, P: Point, Q: Point) -> Point:
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
            return None
        if P == Q:
            lam = 3 * P[0] * P[0] % p * pow(2 * P[1], -1, p) % p
        else:
            lam = (Q[1] - P[1]) * pow((Q[0] - P[0]) % p, -1, p) % p
        xr = (lam * lam - P[0] - Q[0]) % p
        return (xr, (lam * (P[0] - xr) - P[1]) % p)

    def mul(self, k: int, P: Point) -> Point:
        R, neg, k = None, k < 0, abs(k)
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R if not (neg and R) else (R[0], (-R[1]) % self.p)

    def phi(self, P: Point) -> Point:
        """The GLV endomorphism [omega]: (x, y) -> (beta x, y)."""
        return None if P is None else ((self.beta * P[0]) % self.p, P[1])

    # ---- the field zero-test, in the lattice (no evaluation) ---------------
    def is_field_zero(self, z: Eis) -> bool:
        """Whether an Eis lattice element reduces to 0 in F_p, i.e. pi_E | z.
        (EisFp precomputes the small pi-multiples in a box to avoid even this
        division; our lifts are canonical, so a divisibility test is enough.)"""
        return self.pi.divides(z)

    # ---- closed-form small Eisenstein endomorphisms (dlog-free, no net) -----
    # Direct rational maps on (x, y); tau = 1-w, rho = 2-w, sigma = 3-w
    # (Xu-Yu-Han-Lu, Props 3.1-3.3). An alternative to Net.endomorphism for the
    # small multipliers -- pure field arithmetic, no group law at all.
    def tau(self, P: Point) -> Point:
        """[1 - w] P."""
        if P is None:
            return None
        x, y = P
        p, b = self.p, self.b
        if x % p == 0:
            return None
        omb = (1 - self.beta) % p
        x3 = pow(x, 3, p)
        inv = lambda t: pow(t % p, -1, p)
        xn = (x3 + 4 * b) * inv(omb * omb * x * x) % p
        yn = y * (x3 - 8 * b) % p * inv(pow(omb, 3, p) * x3) % p
        return (xn, yn)

    def rho(self, P: Point) -> Point:
        """[2 - w] P."""
        if P is None:
            return None
        x, y = P
        p, bt = self.p, self.beta
        x3, y2 = pow(x, 3, p), y * y % p
        f1, f2 = 1 + 3 * bt, 2 + bt
        den = (4 * y2 - 3 * (1 - bt) * x3) % p
        if not den or not y:
            return self.add(self.mul(2, P), self.mul(-1, self.phi(P)))
        xn = x * (-27 * x3 * x3 - 12 * f1 * f2 * x3 * y2 + 16 * f1 * y2 * y2) % p
        yn = y * (-81 * f1 * f2 * x3 * x3 * x3 + 756 * bt * x3 * x3 * y2
                  - 144 * f1 * x3 * y2 * y2 + 64 * y2 * y2 * y2) % p
        inv = lambda t: pow(t % p, -1, p)
        return (xn * inv(pow(bt, 4, p) * den * den) % p,
                yn * inv(pow(bt, 6, p) * pow(den, 3, p)) % p)

    def sigma(self, P: Point) -> Point:
        """[3 - w] P."""
        if P is None:
            return None
        x, y = P
        p, b, bt = self.p, self.b, self.beta
        den = ((4 + 3 * bt) * pow(x, 6, p) + 4 * (5 - 6 * bt) * b * pow(x, 3, p)
               + 16 * b * b) % p
        if not den or not y:
            return self.add(self.mul(3, P), self.mul(-1, self.phi(P)))
        xn = (bt * pow(x, 16, p) + (-336 - 199 * bt) * b * pow(x, 13, p)
              + (-480 - 1400 * bt) * b * b * pow(x, 10, p)
              + (-720 - 2672 * bt) * pow(b, 3) * pow(x, 7, p)
              + (-1344 - 1216 * bt) * pow(b, 4) * pow(x, 4, p)
              + (-768 + 256 * bt) * pow(b, 5) * x) % p
        yn = (-pow(x, 24, p) + (298 + 756 * bt) * b * pow(x, 21, p)
              + (-18649 - 1944 * bt) * b * b * pow(x, 18, p)
              + (-65396 - 26892 * bt) * pow(b, 3) * pow(x, 15, p)
              + (-36016 - 38016 * bt) * pow(b, 4) * pow(x, 12, p)
              + (69568 - 62208 * bt) * pow(b, 5) * pow(x, 9, p)
              + (76544 - 103680 * bt) * pow(b, 6) * pow(x, 6, p)
              + (13312 - 55296 * bt) * pow(b, 7) * pow(x, 3, p)
              - 4096 * pow(b, 8)) % p
        inv = lambda t: pow(t % p, -1, p)
        return (xn * inv(y * y % p * (den * den % p)) % p,
                yn * inv(pow(y, 3, p) * pow(den, 3, p)) % p)

    # ---- points ------------------------------------------------------------
    def on_curve(self, P: Point) -> bool:
        if P is None:
            return True
        x, y = P
        return (y * y - x * x * x - self.b) % self.p == 0

    def point(self, x: int, y: int) -> "Coordinate":
        from .coordinate import Coordinate
        if not self.on_curve((x, y)):
            raise ValueError("point is not on the curve")
        return Coordinate.from_xy(self, (x, y))

    def generator(self) -> "Coordinate":
        if self.name is None:
            raise ValueError("no named generator for a toy curve")
        c = CURVES[self.name]
        return self.point(c["Gx"], c["Gy"])

    def all_points(self) -> list[tuple[int, int]]:
        if self.p > 200_000:
            raise ValueError("scan is only feasible on toy curves")
        return [(x, y) for x in range(self.p) for y in range(self.p)
                if (y * y - x * x * x - self.b) % self.p == 0]

    # --- extension-field arithmetic from the Frobenius (no scan, no dlog) -----
    # Points over F_{p^n} are ker(1 - pi^n); counting is "power pi, subtract from
    # 1, take the norm". All of this lives in Z[omega] at the pi level: no field
    # coordinates are computed, so it is cheap at any n and any curve size.
    def order_over(self, n: int) -> int:
        """#E(F_{p^n}) = N(1 - pi_E^n)."""
        return (ONE - self.pi ** n).norm()

    def group_structure(self, n: int = 1) -> tuple[int, int]:
        """E(F_{p^n}) as invariant factors (d1, d2), d1 | d2, d1*d2 = #E.
        Cyclic iff d1 = 1 (our named prime-order curves, at n = 1)."""
        return _module_structure(ONE - self.pi ** n)

    def rational_torsion_x_count(self, m: int, n: int = 1) -> int:
        """Count E[m] abscissae in F_{p^n}, for m prime to p.

        For even m the count excludes the abscissae of E[2], in keeping
        with the division polynomial convention. The ordinates may be
        defined over a larger field.
        """
        return _rational_torsion_x_count(self.pi, m, n)

    def twists(self) -> list["Twist"]:
        """The six sextic twists as Frobenius-level Twist objects (u in mu_6).
        u = 1 is this curve; the others have Frobenius u*pi_E, norm still p."""
        return [Twist(self, u) for u in UNITS]

    def twist(self, b_prime: int) -> "Twist":
        """Forward map (partner to Twist.weierstrass): the Frobenius-level Twist of
        the j=0 curve y^2 = x^3 + b_prime over the SAME F_p.

        The six twists y^2 = x^3 + b*g^i are the sextic-character rotations of this
        curve's Frobenius: as b' runs through the classes of F_p^*/(F_p^*)^6, pi_E is
        rotated through mu_6 (the finite part of the CM Hecke Grossencharacter -- see
        draft/notes/25_grossencharacter-explicit.md). The sextic class of b'/b is
        chi(b',6) - chi(b,6) mod 6; here we return the matching Twist by its order
        (j0_order is closed-form, so this is dlog-free and scan-free)."""
        n = j0_order(self.p, b_prime % self.p)
        for t in self.twists():
            if t.order == n:
                return t
        raise ValueError(f"{b_prime} is not a sextic twist of this curve")

    def over(self, n: int) -> "ExtensionCurve":
        """The same curve realized over F_{p^n} (toy-scale coordinate work)."""
        from .extension import ExtensionCurve
        return ExtensionCurve(self, n)

    def quarter_turn_twist(self, d: tuple[int, int] | None = None) -> QuarterTurnTwist:
        """Realize the twist from note 29. The optional nonsquare is in the F_{p²} basis."""
        from .quarter_turn import QuarterTurnTwist
        return QuarterTurnTwist(self, d)

    def annihilator(self) -> Eis:
        """The generator pi_E - 1 of the ideal that kills the whole group:
        (pi_E - 1) P = O for every P in E(F_p). Norm = #E. This is the GLV
        reduction lattice -- the group-side (E = Z[omega]/(pi_E - 1)) partner of
        the field-side modulus pi_E (F_p = Z[omega]/(pi_E))."""
        return self.pi - ONE

    def glv_reduce(self, k: int) -> tuple[int, int]:
        """SCALAR SIDE -- the one operation here that takes a known scalar k.

        Returns the short GLV pair (k1, k2) with [k]P = [k1]P (+) [k2]phi(P) for
        every P, and |k1|, |k2| ~ sqrt(#E) (the remainder lands in the hexagonal
        Voronoi cell, E(k1,k2) <= #E / 3). This is Xu-Yu-Han-Lu / Brown-Myers-
        Solinas reduction (IACR ePrint 2024/1906).

        It is the SAME Eis.round_div that lifts a field element -- taken modulo
        pi_E - 1 (the group side) instead of pi_E (the field side). The modulus is
        the whole difference, and it is exactly the barrier: round_div mod pi_E is
        dlog-free navigation (the lift); round_div mod pi_E - 1 needs the scalar k
        and lives on the angular / dlog side. Here for the unification, not the
        dlog-free core."""
        alpha = self.pi - ONE
        q = Eis(k).round_div(alpha)
        r = Eis(k) - q * alpha                    # r = k1 + k2*omega
        return r.a, r.b

    def glv_lambda(self) -> int:
        """The GLV eigenvalue lambda = omega mod (pi_E - 1): phi = [omega] acts on
        E(F_p) = Z[omega]/(pi_E - 1) as multiplication by lambda, with
        lambda^2 + lambda + 1 = 0 mod #E. The SCALAR-side shadow of omega,
        complementary to beta = omega mod pi_E on the field side."""
        a = self.pi - ONE
        return (-a.a * pow(a.b, -1, self.order)) % self.order

    def scalar_frame(self, k: int):
        """A scalar k as a Frame in the SAME space P^1(Z[omega]) as a point's frame.
        GLV-reduce k to its short representative r = k mod (pi_E - 1) = k1 + k2*omega,
        then take the slope (r : 1). Points (via their coordinate lift) and scalars
        (via this) share the navigation of P^1(Z[omega]): the same Move acts on both,
        and the CM action glv = [omega] is omega-multiplication on both -- realising
        x -> beta x on a point and k -> lambda k on a scalar. The one thing NOT
        shared is the link between a point's slope and its own scalar's slope: that
        map is the discrete log (the barrier). SCALAR SIDE (takes a known k)."""
        from .frame import Frame
        k1, k2 = self.glv_reduce(k)
        return Frame.from_vector(self, Eis(k1, k2), ONE)

    def scalar_ev(self, r: Eis) -> int:
        """LOWER a Z[omega] representative back to a scalar in Z/#E:
        r = a + b*omega  |->  a + b*lambda  (mod #E), lambda = glv_lambda. The exact
        scalar-side dual of ev (which lowers to F_p by a + b*beta mod p); it inverts
        scalar_frame (scalar_ev of its rep == k mod #E). dlog-free -- an evaluation.
        It does NOT turn a point's frame into the point's scalar: that map is the
        discrete log (lowering a point's lift here gives the scalar-evaluation of its
        x-coordinate, an unrelated number)."""
        return (r.a + r.b * self.glv_lambda()) % self.order

    def torus(self) -> "Torus":
        """The rank-4 cyclotomic shadow of this curve: the Z[zeta_12]-torus with
        automorphism U = pi_E (embedded via Z[omega] <= Z[zeta_12]). Because pi_E
        lives in Z[omega], 1 - pi_E^n is sigma_7-stable for every n, so the torus
        fixed-point group is the curve's point group DOUBLED and
            fix_order(n) = N_{zeta12}(1 - pi^n) = (#E(F_p^n))^2
        -- the norm-tower relation [Q(zeta12):Q(omega)] = 2 made into a graph edge."""
        from .torus import Torus, Z12
        return Torus(Z12.from_omega(self.pi.a, self.pi.b))

    def __repr__(self) -> str:
        tag = self.name or f"toy(p={self.p}, b={self.b})"
        return f"Curve({tag}, pi_E={self.pi} [canonical], beta=0x{self.beta:x})"


class Twist:
    """A sextic twist of a j=0 curve at the Frobenius level: Frobenius u*pi_E for
    a unit u in mu_6. N(u*pi_E) = p, so u*pi_E is a genuine curve order over F_p
    (#E' = 1 + p - tr(u*pi_E)). This carries the arithmetic (counts, group
    structure over any F_{p^n}); it does NOT build the twisted Weierstrass
    equation y^2 = x^3 + b' (which needs a non-6th-power b'/b and gives nothing
    the Frobenius does not). The six twists have 6/gcd(n,6) distinct orders over
    F_{p^n} -- the mu_6 twist phase advanced by the extension degree."""

    def __init__(self, curve: "Curve", u: Eis):
        self.curve, self.u = curve, u
        self.pi = u * curve.pi

    @property
    def order(self) -> int:
        return self.order_over(1)

    def order_over(self, n: int) -> int:
        return (ONE - self.pi ** n).norm()

    def group_structure(self, n: int = 1):
        return _module_structure(ONE - self.pi ** n)

    def rational_torsion_x_count(self, m: int, n: int = 1) -> int:
        """Count the twist's rational torsion abscissae as in Curve."""
        return _rational_torsion_x_count(self.pi, m, n)

    def common(self, other: "Twist", n: int = 1) -> int:
        """Number of points fixed by BOTH this twist and `other` over F_{p^n}:
        ker(1 - u^n pi^n) cap ker(u^n - v^n) = N(gcd(1 - u^n pi^n, u^n - v^n)),
        all in Z[omega], no scan (the twists' shared torsion). For adjacent phases
        (u - v a unit) this is 1; for 120 deg / 180 deg it is 3 or 4 when the
        matching congruence holds. (Same twist -> its whole order.)"""
        pi_n = self.curve.pi ** n
        a = ONE - (self.u ** n) * pi_n
        d = self.u ** n - other.u ** n
        return eis_gcd(a, d).norm()

    def weierstrass(self) -> "Curve":
        """The concrete F_p twist curve y^2 = x^3 + b' matching this Frobenius-level
        twist: the b' = b * g^i whose order (closed form j0_order) equals self.order.
        Since chi is multiplicative and g generates F_p^*/(F_p^*)^6, i <-> unit is a
        bijection, so exactly one matches. Full cryptographic size (no scan)."""
        p, b = self.curve.p, self.curve.b
        g = _sextic_nonresidue(p)
        for i in range(6):
            bp = (b * pow(g, i, p)) % p
            n = j0_order(p, bp)
            if n == self.order:
                return Curve(p, bp, n)
        raise ValueError("no sextic twist matches this order (check p, b)")

    def __repr__(self) -> str:
        return f"Twist(u={self.u}, pi={self.pi}, order={self.order})"
