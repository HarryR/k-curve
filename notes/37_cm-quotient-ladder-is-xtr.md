# An `ω`-ladder? The `y`-line has no clean Montgomery step — XTR is the ladder

> **Verified** (`toy(7,3)`: `E: y²=x³+3` over `F_7`, `#E=ℓ=13`, `k=12`). Follows the
> `[m]`-descends-to-both-coordinates remark in note
> [36](36_cm-orbit-quotient-is-the-y-line.md): is the degree-`m²` map on the `y`-line a
> Montgomery-style ladder, the geometric twin of XTR's recurrence? Runnable:
> [37_code/cm_quotient_ladder.py](37_code/cm_quotient_ladder.py).

## Answer

The CM quotient `E/⟨ω⟩=P¹_y` has a clean **doubling** map and a cubic relating the three
CM-sums, but **no clean Montgomery differential addition**: because the orbit has order 3,
the single difference `y(A−B)` pins `y(A+B)` only *generically* (where the three
difference-values are distinct), unlike the order-2 Kummer line where it always does. The
coordinate that carries a globally clean `O(log m)` ladder is the **XTR trace `S`**, and
the structural reason is that `S_n=Tr(t^n)` is a power-sum sequence of a *fixed* cubic, so
it satisfies a linear recurrence. **The efficient ladder on this quotient is XTR, on `S`
— not on `y`.**

## What the `y`-line *does* give

- **Doubling descends, single-valued.** Since `[2]` commutes with `[ω]`,
  `y(P)↦y([2]P)` is a well-defined degree-4 rational map on `P¹_y` (verified over all 4
  `y`-classes).
- **The three CM-sums form a cubic in `(y(A),y(B))`.** Replacing `A,B` by orbit-mates
  permutes `{A+ω^kB}`, so the multiset `{y(A+ωᵏB): k=0,1,2}` depends only on
  `(y(A),y(B))` (verified) — its elementary symmetric functions are the coefficients of a
  cubic, the order-3 analogue of Montgomery's biquadratic.

## Why there is no clean differential addition

On the **Kummer** line `E/⟨−1⟩` (order 2) the ladder works because `{P+Q, P−Q}` are the
**two roots of one quadratic** in `x(A),x(B)`, and `x(A−B)` always selects the other root
— `x(A+B)` is a *global, low-degree* function of `(x(A),x(B),x(A−B))`.

On the **CM** line `E/⟨ω⟩` (order 3) the three sums `{y(A+ωᵏB)}` and three differences
`{y(A−ωᵏB)}` live in **two different cubics**, matched only by the orbit index `k`. So

```
y(A+B) = F(y(A), y(B), y(A−B))   is single-valued  ⟺  {y(A−ωᵏB): k} are distinct
```

(verified: single-valued on 32/36 keys, and the 4 collisions are *exactly* the keys where
two difference-values coincide — configurations of the form `y(B)=y(A−B)`). The
disambiguation that is automatic and global for `⟨−1⟩` becomes **generic-only and
index-based** for `⟨ω⟩`: there is no faithful order-3 analogue of "the other root of the
same quadratic." A differential addition exists as a correspondence off a proper bad
locus, but not as the clean Montgomery step.

## Where the clean ladder lives: XTR on `S`

Use the relative XTR setup of [Note 35](35_decisional-orbit-fingerprint.md).
With pairing value `t`, trace `s`, and marked order-three action `σ`,
the trace `S_n=S([n]P)=Tr(t^n)` is the **power-sum sequence of
the cubic** `X³−sX²+ι(s)X−1`, with roots `t,σ(t),σ²(t)`.
Write `c^q=ι(c)` for the XTR involution in the formulas below.
Newton's identities give the linear recurrence

```
S_n = s·S_{n−1} − s^q·S_{n−2} + S_{n−3} ,     S₀=3, S₁=s, S₂=s²−2s^q,
```

and the triple `(S_{n−1},S_n,S_{n+1})` steps in `O(1)` via XTR's double-and-add (all
verified):

```
c_{2n}   = c_n² − 2·c_n^q
c_{2n+1} = c_{n+1}·c_n − c₁·c_n^q + c_{n−1}^q
c_{2n−1} = c_{n−1}·c_n − c₁^q·c_n^q + c_{n+1}^q
```

So scalar multiplication on the CM quotient takes `O(log m)` operations in the fixed
trace field — Lenstra–Verheul's
algorithm exactly. The reason `S` linearizes and `y` does not: `S` is the trace of a
Galois orbit that scales **multiplicatively** under `[n]` (`t↦t^n`), so `[n]` becomes
exponentiation handled by a Lucas-type linear recurrence; the `y`-coordinate is an
unrelated genus-0 coordinate on which `[m]` is a genuine degree-`m²` map with no linear
structure and only a generically-defined pseudo-addition.

## Takeaway

The "geometric twin of XTR" question resolves in XTR's favour: the compressed `⟨ω⟩`
quotient is real and carries `[m]`, but its efficient ladder is the trace-coordinate
(torus/XTR) one, not a `y`-line Montgomery ladder. The `y`-line offers doubling and the
direct degree-`m²` map; the order-3 CM automorphism obstructs the clean differential
addition that makes the order-2 Kummer ladder work. This is consistent with practice —
the standard fast compressed arithmetic for the `j=0`/trace setting is XTR and the
algebraic tori `T_n`, not an automorphism-quotient ladder.

## Reproducible example

```python
from draft import Curve, TorsionNavigator
from collections import defaultdict

E = Curve.toy(7, 3); p, ell = E.p, E.order; q = p * p     # y^2=x^3+3 /F_7, #E=ell=13, k=12
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; Q = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); beta = F.embed(z3)
psi = lambda P: None if P is None else (beta * P[0], P[1])
scal = lambda T, P: next(t for t in range(ell) if EC.mul(t, P) == T)
lam = scal(psi(g1), g1)
pt = {a: EC.mul(a, g1) for a in range(ell)}; yv = lambda P: None if P is None else P[1]
S = lambda n: (lambda t: t + t**lam + t**(lam*lam % ell))(nav.weil(pt[n % ell], Q)) if n % ell else F.embed(3)

# y-line doubling is single-valued; diff-add collides exactly where differences repeat
da = defaultdict(set); distinct = {}
for a in range(1, ell):
    for c in range(1, ell):
        Sp, Dm = pt[(a+c) % ell], pt[(a-c) % ell]
        if Sp is None or Dm is None: continue
        key = (yv(pt[a]), yv(pt[c]), yv(Dm)); da[key].add(yv(Sp))
        dv = [yv(pt[(a - pow(lam, k, ell)*c) % ell]) for k in range(3)]
        distinct[key] = distinct.get(key, True) and len({str(x) for x in dv}) == 3
assert all(len(da[k]) == 1 for k in da if distinct[k])         # distinct diffs => single-valued
assert all(not distinct[k] for k in da if len(da[k]) > 1)      # collisions only where they repeat

# the clean ladder: XTR double-and-add + linear recurrence on S
s = S(1)
for n in range(1, ell):
    assert S(2*n)   == S(n)**2 - F.embed(2)*S(n)**q
    assert S(2*n+1) == S(n+1)*S(n) - s*S(n)**q + S(n-1)**q
    assert S(2*n-1) == S(n-1)*S(n) - (s**q)*S(n)**q + S(n+1)**q
assert all(S(n) == s*S(n-1) - (s**q)*S(n-2) + S(n-3) for n in range(3, 2*ell))
print("y-line: doubling yes, Montgomery diff-add order-3-obstructed; clean ladder = XTR on S")
```
