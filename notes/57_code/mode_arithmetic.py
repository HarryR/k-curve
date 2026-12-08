"""Note 57: the l-adic cross-family invariant of the modes, and the vanishing-mode
classifier (advisor-supplied). Two parts, both self-contained (no curve / no pairing --
these are facts about the characteristic-zero period A_j(zeta_l^a), its l-adic leading
digit, and its reduction mod p).

Part 1 -- the leading ramified digits (at pi = zeta_l - 1, residue field F_l):
    B_1(a)/pi    = 3a,   B_2(a)/pi^2 = (3/2) a^2,   (B_0(a)-3)/pi^3 = (1/2) a^3   (mod pi).
  The valuation of each nontrivial mode is CONSTANT in a; the leading residue remembers
  a, a^2, a^3. The trace's first nonconstant digit a^3 is a COMPLETE CM-orbit label
  (a^3 = b^3 <=> b in a<h>), the same equivalence as note 35 by a different mechanism.
  Consequence: B_1(a) != 0 in char 0 (valuation exactly 1), so any observed mode ZERO is
  a reduction-prime phenomenon (Part 2), NOT an l-adic vanishing. And it is NOT a point
  oracle: the pairing gives a residue at p, not the l-adic (ramified-at-l) leading digit
  -- returning that digit would return a/3 = the discrete log.

Part 2 -- the vanishing classifier. F_j(X) = sum_r eta^{-jr} X^{h^r mod l}
  (h = p^{k/3} mod l). A_j(zeta^a) = F_j(zeta^a), so the mode vanishes exactly where
  gcd(F_j, Phi_l) over F_p does. Recovers note 39's level-19, char-7 vanishing of A_1
  (only p=7 is exceptional, one CM orbit) from the polynomial gcd ALONE.

Run:  python3 draft/notes/57_code/mode_arithmetic.py
"""
from math import comb

import sympy
from sympy import Poly, cyclotomic_poly, symbols

X = symbols("X")


# ---- Part 1: l-adic leading digits (over F_l) --------------------------------------- #
def leading_digits_ok(ell: int, h: int) -> bool:
    """eta == h (mod pi); leading coeff of B_j at pi^d is sum_r h^{-jr} C(a h^r, d)."""
    hr = [pow(h, r, ell) for r in range(3)]
    inv2 = pow(2, -1, ell)

    def lead(a, j, d):
        return sum(pow(h, (-j * r) % (ell - 1), ell) * comb(a * hr[r], d) for r in range(3)) % ell

    for a in range(1, ell):
        if lead(a, 1, 1) != (3 * a) % ell:                 # B_1 / pi = 3a
            return False
        if lead(a, 2, 2) != (3 * a * a * inv2) % ell:       # B_2 / pi^2 = (3/2) a^2
            return False
        if lead(a, 0, 1) or lead(a, 0, 2):                  # trace: d=1,2 vanish
            return False
        if lead(a, 0, 3) != (pow(a, 3, ell) * inv2) % ell:  # (B_0 - 3)/pi^3 = (1/2) a^3
            return False
    # a^3 is a complete CM-orbit label
    orbit = lambda a: frozenset((a * hr[r]) % ell for r in range(3))
    by_cube: dict = {}
    for a in range(1, ell):
        by_cube.setdefault(pow(a, 3, ell), set()).add(a)
    return all(frozenset(s) == orbit(min(s)) for s in by_cube.values())


# ---- Part 2: the vanishing-mode classifier ------------------------------------------ #
def _order3_h(p: int, ell: int) -> int:
    k = 1
    while pow(p, k, ell) != 1:
        k += 1
    assert k % 3 == 0, (p, ell, k)
    return pow(p, k // 3, ell)


def vanishing_degree(p: int, ell: int, j: int) -> int:
    """deg gcd(F_j, Phi_l) over F_p = (3) x (# CM orbits on which mode j vanishes). Needs
    p = 1 mod 3 (so a cube root eta exists) and ord_l(p) divisible by 3."""
    eta = next(r for r in range(2, p) if pow(r, 3, p) == 1)
    h = _order3_h(p, ell)
    hr = [pow(h, r, ell) for r in range(3)]
    einv = pow(eta, p - 2, p)
    coeff: dict = {}
    for r in range(3):
        coeff[hr[r]] = (coeff.get(hr[r], 0) + pow(einv, r, p)) % p
    Fj = Poly({(e,): c for e, c in coeff.items()}, X, modulus=p)
    return Fj.gcd(Poly(cyclotomic_poly(ell, X), X, modulus=p)).degree()


def exceptional_primes(ell: int, j: int, bound: int) -> list:
    """Reduction primes p (p=1 mod3, 3|ord_l(p)) where mode j has a vanishing orbit."""
    out = []
    for p in sympy.primerange(5, bound):
        if p == ell or p % 3 != 1 or pow(p, 1, ell) == 1:
            continue
        k = 1
        while pow(p, k, ell) != 1:
            k += 1
        if k % 3:
            continue
        d = vanishing_degree(p, ell, j)
        if d:
            out.append((p, d))
    return out


def main() -> None:
    for ell, h in [(13, 9), (19, 7)]:                       # h = p^{k/3} mod l (order 3)
        assert leading_digits_ok(ell, h)
    print("Part 1: leading digits 3a, (3/2)a^2, (1/2)a^3 verified (l=13,19); "
          "a^3 = complete CM-orbit label (= note 35) -> B_1(a) != 0 in char 0 (valuation 1)")

    exc = exceptional_primes(19, 1, 400)
    assert exc == [(7, 3)], exc                             # ONLY p=7, one vanishing orbit
    assert vanishing_degree(7, 19, 1) == 3
    print(f"Part 2: level 19, mode A_1 -> exceptional reduction primes (p<400): {exc}")
    print("  => recovers note 39's char-7 vanishing of A_1 (one CM orbit) from gcd(F_1,Phi_19)/F_7 "
          "ALONE -- no curve, no pairing; the zero is reduction-at-7 divisibility, not l-adic.")


if __name__ == "__main__":
    main()
