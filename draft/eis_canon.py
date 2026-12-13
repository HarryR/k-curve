"""Canonical (prefix-closed) Eisenstein continued-fraction addressing of P^1(Z[w]).

The plain nearest-integer CF (topograph.cf_word) is suffix-closed, not prefix-closed:
the CF of a convergent need not equal the truncation, so ~15% of nodes have a
non-canonical prefix and the slope tree is not a clean tree. The map word->point is
many-to-one (its fibre is the cusp stabiliser mu_6 |x Z[w]), so a canonical choice is
needed; the defect is NOT a boundary tie, so no tweak of the forward map repairs it.

Fix (the reversal trick): run the nearest-integer algorithm on the DENOMINATORS,
backward. A word [a0; a1, ..., an] with convergent denominators q_k (q_0=1, q_-1=0)
is CANONICAL iff rho_k := q_{k-1}/q_k lies in the half-open Voronoi hexagon H for all
k>=1 -- equivalently the reversed tail is the nearest-integer expansion of
q_n/q_{n-1}. Reversal turns Euclid's suffix property into the prefix property. H is a
fundamental domain for Z[w] by TRANSLATION; its interior+edge part H_0 is rotation-
invariant, which is what makes "parent" a function of the point (not of the unit
representative of the denominators). The finite non-invariant part (midpoints/
vertices) is consulted only at k=1, where rho_1 = c1 - c0 is an honest number.
Ties on the hexagon boundary:
  * open edge (can occur for any k>=2): keep the remainder r1 with cross(r1, r2) > 0
    (rotation-invariant);
  * midpoint/vertex (only at k=1, N(a1) in {3,4}): fix a1 in A1_SMALL.

Proof of existence, uniqueness and prefix-closure (no stabiliser census needed):
draft/notes/01_canonical-cf-proof.md.

Ported from experiments/eis-canon/eis_canonical.py (response 1), which verifies:
round-trip, agreement with an independent brute parent-recursion, ALL prefixes
canonical, a 218985-word uniqueness census, and idempotent canonicalisation; it also
holds on crypto-size slopes (word length ~log_3 N).

NOTE: the canonical word is NOT cf_word(slope); its convergents are not the
nearest-integer convergents. Slope and point recovery (fold) are unchanged.
"""
from __future__ import annotations

from typing import Optional

from .eisenstein import Eis, ZERO, ONE, UNITS

# A slope / homogeneous pair (p, q) of Eis, and a 2x2 CF-fold (A, B, C, D).
Vec = tuple[Eis, Eis]
Fold = tuple[Eis, Eis, Eis, Eis]
IDENTITY_FOLD: Fold = (ONE, ZERO, ZERO, ONE)

A1_SMALL = {Eis(2, 0), Eis(0, 2), Eis(-2, -2), Eis(1, -1), Eis(-1, 1)}   # 2, 2w, 2w^2, +-tau


def _cross(x: Eis, y: Eis) -> int:
    return x.a * y.b - x.b * y.a                     # sign of Im(conj(x) * y)


def _exact_div(x: Eis, y: Eis) -> Eis:
    n = y.norm()
    c = x * y.conj()
    return Eis(c.a // n, c.b // n)


def _nearest(al: Eis, be: Eis) -> list[tuple[Eis, Eis]]:
    """All q minimising N(al - q*be), as (q, rem); length 1, 2 (edge) or 3 (vertex)."""
    n = be.norm()
    num = al * be.conj()
    c0 = (2 * num.a + n) // (2 * n)
    d0 = (2 * num.b + n) // (2 * n)
    best, out = None, []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            q = Eis(c0 + i, d0 + j)
            r = al - q * be
            nr = r.norm()
            if best is None or nr < best:
                best, out = nr, [(q, r)]
            elif nr == best:
                out.append((q, r))
    return out


def _rdiv(al: Eis, be: Eis) -> Eis:
    return _nearest(al, be)[0][0]


def _cf_word(al: Eis, be: Eis) -> list[Eis]:
    w = []
    while be != ZERO:
        q = _rdiv(al, be)
        w.append(q)
        al, be = be, al - q * be
    return w


def fold_step(fold: Fold, digit: Eis) -> Fold:
    """Append one digit to an exact fold without repeating earlier steps."""
    a, b, c, d = fold
    return a * digit + b, a, c * digit + d, c


def _fold(word: list[Eis]) -> Fold:
    """Product of [[a,1],[1,0]]; returns (A, B, C, D) = [[A,B],[C,D]].
    Slope = (A, C); previous convergent = (B, D)."""
    fold = IDENTITY_FOLD
    for digit in word:
        fold = fold_step(fold, digit)
    return fold


def _gcd(x: Eis, y: Eis) -> Eis:
    while y != ZERO:
        x, y = y, x - _rdiv(x, y) * y
    return x


# --------------------------------------------------------------- canonical address
def _finish(bs: list[Eis], X: Vec, Y: Vec) -> list[Eis]:
    """Chain ended at X = V_0 (unit denominator), Y = V_-1 = (eps, 0). Untwist units."""
    q0, eps = X[1], Y[0]
    mu = _exact_div(eps, q0)
    word = [_exact_div(X[0], q0)]
    for k, b in enumerate(reversed(bs), start=1):
        word.append(b * mu if k % 2 == 0 else _exact_div(b, mu))
    return word


def _descend(X: Vec, Y: Vec, bs: list[Eis], drop: bool) -> Optional[list[Eis]]:
    """Vector Euclid on (X, Y) with canonical ties. X = b*Y + R at every step."""
    while Y[1] != ZERO:
        cands = _nearest(X[1], Y[1])
        if len(cands) == 2 and _cross(cands[0][1], cands[1][1]) != 0:
            (q1, r1), (q2, r2) = cands
            b = q1 if _cross(r1, r2) > 0 else q2
        elif len(cands) == 1:
            b = cands[0][0]
        else:                                        # midpoint / vertex: decided by a1
            for b, _ in cands:
                R = (X[0] - b * Y[0], X[1] - b * Y[1])
                w = _descend(Y, R, bs if drop else bs + [b], False)
                if w is not None and (w[1].norm() > 4 or w[1] in A1_SMALL):
                    return w
            return None
        R = (X[0] - b * Y[0], X[1] - b * Y[1])
        if not drop:
            bs = bs + [b]
        drop = False
        X, Y = Y, R
    return _finish(bs, X, Y)


def address(p: Eis, q: Eis) -> list[Eis]:
    """Canonical word of the slope p/q. One xgcd + one Euclid run, O(log N(q))."""
    if q == ZERO:
        return []
    g = _gcd(p, q)
    v = (_exact_div(p, g), _exact_div(q, g))
    _, B, _, D = _fold(_cf_word(*v))                 # any Farey neighbour of v
    return _descend((B, D), v, [], True)


def child_ok(M: Fold, a: Eis, depth: int) -> bool:
    """Is word+[a] canonical, given M = _fold(canonical word) of length `depth`?
    O(1): only digits of norm 3, 4 can ever fail."""
    if depth == 0:
        return True
    if a.norm() < 3:
        return False
    if depth == 1:
        return a.norm() > 4 or a in A1_SMALL
    if a.norm() > 4:
        return True
    A, B, C, D = M
    r1, qn = C, C * a + D                             # rho = r1 / qn
    for u in UNITS:
        r2 = r1 - u * qn
        d = r2.norm() - r1.norm()
        if d < 0 or (d == 0 and _cross(r1, r2) <= 0):
            return False
    return True


def is_canonical(word: list[Eis]) -> bool:
    M: Fold = (ONE, ZERO, ZERO, ONE)
    for k, a in enumerate(word):
        if not child_ok(M, a, k):
            return False
        M = _fold(word[:k + 1])
    return True
