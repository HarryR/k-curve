"""Net representation: the point's own elliptic net (algebraic sigma).

W_k = psi_k(P) = sigma(kz)/sigma(z)^{k^2} in F_p. The seeds are polynomials in the
coordinates, so the whole sequence is built from (x, y) -- no scalar, no dlog, no
group law. The group law becomes the multiplicative sigma recurrence, so scalar
multiples read off the net directly:

    x([k]P) = x - W_{k-1} W_{k+1} / W_k^2 ,   W_k = 0  <=>  [k]P = O.

The Net owns its W cache and exposes the net values, point multiples, and the full
Z[omega]-endomorphism action (which uses the net for multiples and the curve's
forward group law only to mix P and phi(P))."""
from __future__ import annotations

from typing import TYPE_CHECKING, Optional

from .base import Element

if TYPE_CHECKING:
    from .base import Point
    from .curve import Curve

_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in _SMALL:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _SMALL:                      # Miller-Rabin (deterministic < 3.3e24)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _prime_factors(n: int) -> list[int]:
    """Distinct prime factors of #E (curve metadata). Prime #E (the standard
    case) returns in one step; trial division is the toy fallback for composite."""
    if _is_prime(n):
        return [n]
    fs, d = set(), 2
    while d * d <= n:
        while n % d == 0:
            fs.add(d)
            n //= d
        d += 1
    if n > 1:
        fs.add(n)
    return sorted(fs)


class Net(Element):
    def __init__(self, curve: "Curve", P: Point):
        self.curve = curve
        self.P = P                 # the point (x, y), or None for O
        self._W: Optional[dict[int, int]] = None   # lazily-built net cache {k: W_k}
        self._W2inv: Optional[int] = None

    @classmethod
    def from_xy(cls, curve: "Curve", P: Point) -> "Net":
        return cls(curve, P)

    def xy(self) -> Point:
        return self.P

    def net(self) -> "Net":
        return self

    # ---- the elliptic net W_k ----------------------------------------------
    def _seed(self) -> None:
        if self._W is not None:
            return
        if self.P is None:
            raise ValueError("the identity O has no finite net")
        x, y = self.P
        p, b = self.curve.p, self.curve.b
        self._W = {0: 0, 1: 1,
                   2: (2 * y) % p,
                   3: (3 * x**4 + 12 * b * x) % p,
                   4: (4 * y * (x**6 + 20 * b * x**3 - 8 * b * b)) % p}
        self._W2inv = pow(self._W[2], -1, p)

    def W(self, k: int) -> int:
        """W_k in F_p, by the doubling recurrence; memoised, O(log k)."""
        self._seed()
        W, p = self._W, self.curve.p
        if k in W:
            return W[k]
        if k < 0:
            W[k] = (-self.W(-k)) % p
            return W[k]
        n = k // 2
        if k % 2:
            v = (self.W(n + 2) * pow(self.W(n), 3, p)
                 - self.W(n - 1) * pow(self.W(n + 1), 3, p)) % p
        else:
            v = (self.W(n) * (self.W(n + 2) * pow(self.W(n - 1), 2, p)
                              - self.W(n - 2) * pow(self.W(n + 1), 2, p))
                 * self._W2inv) % p
        W[k] = v
        return v

    def values(self, kmax: int) -> list[int]:
        return [self.W(k) for k in range(kmax + 1)]

    def order(self) -> int:
        """ord(P), from #E and its factorisation -- NOT by scanning multiples.
        ord(P) | #E; peel each prime factor q while [e/q]P = O (W_{e/q} = 0).
        For the standard prime-order curves this returns #E in one step. The
        factorisation of #E is public curve metadata, never a point's dlog."""
        if self.P is None:
            return 1
        e = n = self.curve.order
        for q in _prime_factors(n):
            while e % q == 0 and self.W(e // q) == 0:
                e //= q
        return e

    # ---- scalar multiples, straight from the net (no group law) ------------
    def point_multiple(self, k: int) -> Point:
        """[k]P recovered from the net:
            x([k]P) = x - W_{k-1} W_{k+1} / W_k^2
            y([k]P) = (W_{k+2} W_{k-1}^2 - W_{k-2} W_{k+1}^2) / (4 y W_k^3).
        Returns None for [k]P = O."""
        if self.P is None or k == 0:
            return None
        p, (x, y) = self.curve.p, self.P
        s = -1 if k < 0 else 1
        k = abs(k)
        Wk = self.W(k)
        if Wk == 0:
            return None
        inv = lambda a: pow(a % p, -1, p)
        xk = (x - self.W(k - 1) * self.W(k + 1) * inv(Wk * Wk)) % p
        yk = ((self.W(k + 2) * self.W(k - 1) ** 2 - self.W(k - 2) * self.W(k + 1) ** 2)
              * inv(4 * y * pow(Wk, 3, p))) % p
        return (xk, (s * yk) % p)

    # ---- the full Z[omega]-endomorphism action -----------------------------
    def endomorphism(self, a: int, c: int) -> "Net":
        """Apply [a + c*omega] in End(E) = Z[omega]. Multiples [a]P, [c]P come
        from the net; phi gives the omega-twist; the curve's group law is used
        only for the single forward mix. Generalises glv ([0,1]) and negate
        ([-1,0]). Forward, never a discrete log."""
        if self.P is None:
            return self
        A = self.point_multiple(a)
        B = self.curve.phi(self.point_multiple(c))
        return Net(self.curve, self.curve.add(A, B))

    def eisenstein_divide(self, a: int, c: int) -> "Net":
        """Apply [a + c*omega]^{-1} = [conj] then [1/N]; N^{-1} is taken mod #E
        (curve metadata), never a point's dlog. Inverts endomorphism(a, c)."""
        if self.P is None:
            return self
        n = self.curve.order
        N = a * a - a * c + c * c
        inv = pow(N % n, -1, n)
        # conj(a + c*omega) = (a - c) + (-c)*omega
        conjP = self.curve.add(self.point_multiple(a - c),
                               self.curve.phi(self.point_multiple(-c)))
        return Net(self.curve, Net(self.curve, conjP).point_multiple(inv))

    def __repr__(self) -> str:
        return f"Net(P={self.P})"
