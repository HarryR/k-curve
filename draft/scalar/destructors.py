"""The destructor set: ways to take an element of F_ell = Z/#E apart.

Every destructor has the uniform signature `(F: ScalarField, x: int) -> result`, so
the SAME function maps over a scalar k and over each of a point's labels (s_x, s_y)
-- one representation for both sides (notes 11-12), no per-coordinate topograph.

Grouped by the structure each one uses:

  additive / CM-lattice (the "visible affine skeleton" of blind_ops):
      glv_digits   -- k = k1 + k2*lambda, the short GLV pair
      cf_address   -- Stern-Brocot / Euclid continued fraction of x/ell over Z

  multiplicative (F_ell^*, order ell-1):
      characters   -- power-residue chi_m for m | ell-1 (sector labels)
      tower_digits -- Pohlig-Hellman CRT digits across ell-1 = prod q^e

  interaction of the two laws (P^1(F_ell), the anharmonic / Moebius structure):
      involutions  -- the S_3 orbit {x,1-x,1/x,...} + its j-invariant label
      psl2_cycle   -- orbit length + regime of x under a fixed PSL2(F_ell) move

`blind_ops` showed every dlog-blind point op is affine q = a*p + r with a in
<lambda>*{+-1}: the additive group is exactly what blind ops move within. The
multiplicative / Moebius destructors reach past that affine skeleton -- the richer
feature/target families for the coupling explorer.
"""
from __future__ import annotations

from math import gcd
from typing import Any, NamedTuple, Optional

from .field import ScalarField


# ---- additive / CM-lattice -------------------------------------------------
def glv_digits(F: ScalarField, x: int) -> Optional[tuple[int, int]]:
    """The short GLV pair (k1, k2) with x == k1 + k2*lambda mod ell. Needs the
    curve (for the pi-1 reduction lattice); None if built bare from ell."""
    if F.curve is None:
        return None
    return F.curve.glv_reduce(x % F.ell)


def cf_address(F: ScalarField, x: int) -> tuple[int, ...]:
    """Euclid / Stern-Brocot continued-fraction partial quotients of x/ell over Z.
    Finite (ell is fixed), length O(log ell); the run-lengths are the CW address."""
    a, b = x % F.ell, F.ell
    out: list[int] = []
    while b:
        out.append(a // b)
        a, b = b, a % b
    return tuple(out)


# ---- multiplicative --------------------------------------------------------
def characters(F: ScalarField, x: int,
               orders: Optional[tuple[int, ...]] = None) -> dict[int, int]:
    """Power-residue characters chi_m(x) for each m in `orders` (default: the prime
    divisors of ell-1). chi_m(x) is the index k in [0,m) with
    x^((ell-1)/m) = zeta_m^k; -1 for x == 0. The scalar-side twin of Curve.chi --
    multiplicative sector labels, dlog-free (one modexp each)."""
    if orders is None:
        orders = tuple(sorted(F.factors))
    x %= F.ell
    out: dict[int, int] = {}
    for m in orders:
        if (F.ell - 1) % m:
            raise ValueError(f"no order-{m} character: {m} does not divide ell-1")
        if x == 0:
            out[m] = -1
            continue
        out[m] = F.roots_of_unity(m).index(pow(x, (F.ell - 1) // m, F.ell))
    return out


class Tower(NamedTuple):
    digits: dict[int, int]   # {q^e: dlog_g(x) mod q^e}
    order: int               # multiplicative order of x in F_ell^*
    log: int                 # full discrete log base generator


def tower_digits(F: ScalarField, x: int) -> Optional[Tower]:
    """Pohlig-Hellman: the discrete log d = dlog_g(x), its CRT digits d mod q^e
    across ell-1 = prod q^e (the tower-of-cycles position), and the multiplicative
    order of x. None for x == 0. Feasible when ell-1 is smooth."""
    x %= F.ell
    if x == 0:
        return None
    d = F.log(x)
    n = F.ell - 1
    digits = {q ** e: d % q ** e for q, e in F.factors.items()}
    order = n // gcd(d, n)
    return Tower(digits=digits, order=order, log=d)


# ---- interaction of the two laws (P^1(F_ell)) ------------------------------
INF = ScalarField.INF  # None


class Involution(NamedTuple):
    orbit: tuple[Any, ...]   # the S_3 orbit of x (ints, with None = infinity)
    size: int                # orbit size: 6 generic, 3 or 2 or 1 at special pts
    rep: Any                 # canonical representative (min, infinity last)
    j: Any                   # the S_3 invariant j = 256 (t^2-t+1)^3 / (t^2 (t-1)^2)


def involutions(F: ScalarField, x: int) -> Involution:
    """The anharmonic S_3 orbit of x on P^1(F_ell) under <1-t, 1/t> -- the six
    values where additive (1-t) meets multiplicative (1/t) -- with its j-invariant
    label. Degenerate orbits are exactly the j-special fibres:
        {0, 1, inf}         -> j = inf   (the group-law breakpoints)
        {-1, 1/2, 2}        -> j = 1728
        roots of t^2-t+1    -> j = 0      (the CM / Eisenstein pair)."""
    ell = F.ell
    x %= ell

    def inv(t):      # 1/t
        return INF if t == 0 else (INF if t is INF else pow(t, -1, ell))

    def comp(t):     # 1 - t
        return INF if t is INF else (1 - t) % ell

    seen, orbit = set(), []
    frontier = [x]
    while frontier:
        t = frontier.pop()
        key = ("inf" if t is INF else t)
        if key in seen:
            continue
        seen.add(key)
        orbit.append(t)
        frontier += [inv(t), comp(t)]

    # canonical ordering: ints ascending, infinity last
    orbit_sorted = tuple(sorted(orbit, key=lambda t: (t is INF, t if t is not INF else 0)))
    rep = orbit_sorted[0]

    # j-invariant (constant on the orbit); inf when t in {0,1,inf}
    if x in (0, 1):
        j: Any = INF
    else:
        num = (256 * pow((x * x - x + 1) % ell, 3, ell)) % ell
        den = (pow(x, 2, ell) * pow((x - 1) % ell, 2, ell)) % ell
        j = INF if den == 0 else num * pow(den, -1, ell) % ell

    return Involution(orbit=orbit_sorted, size=len(orbit_sorted), rep=rep, j=j)


class Cycle(NamedTuple):
    regime: str              # elliptic / parabolic / hyperbolic over F_ell
    length: int              # orbit length of x under the move (its period)
    fixed: bool              # whether x is a fixed point of the move


def psl2_cycle(F: ScalarField, x: int, move=None) -> Cycle:
    """Orbit length (period) of x on P^1(F_ell) under a fixed Moebius move, plus the
    move's regime. The infinite SB/CW tree degenerates over a field; what survives
    is this finite cycle structure -- the dynamical / tower-of-cycles coordinate.
    Default move: a generic hyperbolic element, whose periods vary with the point."""
    if move is None:
        move = F.DEFAULT_MOVE
    regime = F.regime(move)
    start = x % F.ell
    t = F.moebius(move, start)
    length = 1
    while not (t == start or (t is INF and start is INF)):
        t = F.moebius(move, t)
        length += 1
        if length > F.ell + 1:        # guard: P^1 has ell+1 points
            break
    return Cycle(regime=regime, length=length, fixed=(length == 1))


DESTRUCTORS = {
    "glv_digits": glv_digits,
    "cf_address": cf_address,
    "characters": characters,
    "tower_digits": tower_digits,
    "involutions": involutions,
    "psl2_cycle": psl2_cycle,
}


def destructure(F: ScalarField, x: int) -> dict[str, Any]:
    """Run every destructor on x and flatten into one feature dict -- a feature row
    for the coupling explorer, computable identically on a scalar and on a point's
    labels (s_x, s_y)."""
    row: dict[str, Any] = {}
    gd = glv_digits(F, x)
    if gd is not None:
        row["glv_k1"], row["glv_k2"] = gd
    row["cf_len"] = len(cf_address(F, x))
    for m, k in characters(F, x).items():
        row[f"chi_{m}"] = k
    tw = tower_digits(F, x)
    row["mul_order"] = 0 if tw is None else tw.order
    if tw is not None:
        for qe, dig in tw.digits.items():
            row[f"tower_{qe}"] = dig
    iv = involutions(F, x)
    row["s3_size"] = iv.size
    row["s3_rep"] = -1 if iv.rep is INF else iv.rep
    row["s3_j"] = -1 if iv.j is INF else iv.j
    cy = psl2_cycle(F, x)
    row["psl2_regime"] = cy.regime
    row["psl2_len"] = cy.length
    return row
