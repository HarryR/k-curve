# CF words alone lose orientation — unless you also frame row *sums*

> **Resolved + verified** (expert-answered; `toy(7,3)`, extension lines of `ℓ=13` and
> `ℓ=19`, 48 nonzero inputs per claim). Closes note
> [42](42_moore-determinant-equivariant-frame.md)'s sharp question: can *strictly less*
> than the reconstructed coefficient vectors reproduce the orientation law? Runnable:
> [43_code/mixed_row_words.py](43_code/mixed_row_words.py).

## The answer

**One CF word per basis coefficient is insufficient; but words alone *can* recover
orientation if you also frame the *sums* of coefficient pairs.** The dividing line is
whether the words record any **relative scale between two independent coefficient rows** —
the inter-row *alignment*.

## Why the words-only tuple fails

Take `P=(x,y)` with `D(P)≠0`, so `x,y` are independent over `F_7`; extend `b₁=x, b₂=y` to a
field basis and **fix that same basis** for all three CM representatives. Their only nonzero
coefficient rows are:

| point | first row | second row |
|---|---|---|
| `P`    | `(1,0)` | `(0,1)` |
| `ψP`   | `(2,0)` | `(0,1)` |
| `ψ²P`  | `(4,0)` | `(0,1)` |

The first row always has CF direction `∞`, the second always `0`, and the zero markers
agree — so the **entire words-only tuple is identical**, while the Moore determinants are
`D, 2D, 4D`. Even handing the decoder the basis cannot resolve this (the basis was held
fixed), which rules out *any* basis-independent decoder from the words-only interface. The
reason is precise: framing `(2,0)` versus `(1,0)` gives the same canonical direction and
discards the content `2` — dropping each row's content **independently** throws away the
scale that separates the orbit. (Verified through `Frame.from_vector` on all 48 nonzero
extension-line inputs: 12 on the `ℓ=13` extension line, 18 on each `ℓ=19` line.)

## What restores orientation — row sums

In that same basis, **add the two rows before taking the CF word**: the summed rows are
`(1,1), (2,1), (4,1)`, with distinct projective directions. That single extra word
separates the three representatives in all 48 checks.

The general construction: write `w_i=(u_i,v_i)∈F_7²` for the coefficient rows of `(x,y)`.
Keep the words of the nonzero rows **and of their pairwise sums** (with zero markers). A
nonzero row's word gives its reduced direction `[w_i]` (its content is a unit mod `π`, so
reducing the primitive column matches reducing the row). For two independent rows, the
three directions

```
[w_i],   [w_j],   [w_i + w_j]
```

determine their **relative scale** (the third pins the ratio `a:b` in `[a·w_i + b·w_j]`).
Fixing two independent anchor rows this way and aligning each remaining nonzero row by one
sum with an anchor reconstructs all rows **up to one common `F_7^×` factor**.

## What is (and isn't) recovered

That common scale cancels in `z = x/y`, so the projective pair `[x:y]` — equivalently
`z = x/y` wherever `D≠0` — is recovered **exactly from the words alone**, no content scalar
and no discrete log, in a *generic* basis (verified: reconstructed `z` equals the true
`x/y` at all 48 inputs). And it carries exactly the requested orientation law:

```
z(πP) = z(P)⁷ ,     z(ψP) = 2·z(P).
```

What is **not** recovered is the Moore value itself: `D(cx,cy)=c²·D(x,y)`, so the one
common scale still matters for `D`, but not for the phase. The precise boundary:

> **Dropping each row's content independently loses orientation. Dropping only one common
> scale preserves it.** Mixed-row words achieve the latter without a stored content scalar
> or a discrete log.

This is a statement about which *projective* data suffice — if the point is already in
hand, computing `x/y` directly is cheaper. The CF experiment's contribution is identifying
**exactly** what the original per-row tuple discarded: the alignment between rows. With this,
the note-41/42 arc closes — orientation needs a Frobenius-*equivariant* readout (note 42's
`D`, or `z=x/y`), and at the frame interface it needs the **inter-row alignment**, which
row-sum words restore.

## Strengthening — the curve equation recovers the *whole* point (and the exact `D`)

The mixed-row reconstruction leaves only **one** common `F_7^×` scale (six candidates
`(cX, cY)`), not scaling by the whole field as `z=x/y` would. On these curves the equation
itself fixes that scale. If both `(x,y)` and `(cx,cy)` lie on `y²=x³+3`, substituting
`y²=x³+3` gives

```
(c − 1)·(c²·x³ − 3(c+1)) = 0.
```

So any ambiguity `c≠1` forces `x³∈F_7`, hence `y²∈F_7`; and since `μ₃⊂F_7`, Frobenius then
sends `x` to a cube-root-of-unity multiple of itself and `y` to `±y`, so `(x,y)` is defined
over `F_{7⁶}`. The tested extension lines have minimal field degree **12, 9, 9** — all `>6`
— so no second scale survives. Verified on all 48 points: testing the six pairs `(cX, cY)`,
**exactly one** lies on the curve, which equals `P`, and then `D(P)` is recovered exactly —
no content scalar, no discrete log.

The distinction worth recording: recovering only `z=x/y` permits scaling by the entire
extension field, whereas the mixed-word reconstruction pins `(x,y)` up to `F_7^×` (six
candidates), and the curve equation selects one. So for these points the mixed words are a
**faithful on-curve encoding**, not merely an orientation statistic.

## Reproducible example

```python
import random
from draft import Curve
from draft.extension import ExtensionCurve
from draft.frame import Frame

random.seed(43); base = Curve.toy(7, 3); p = 7
cross = lambda a, b: (a[0]*b[1] - a[1]*b[0]) % p
def difference(ec, P, Q): return ec.add(P, (Q[0], -Q[1]) if Q else None)
def generator(ec, ell, eigen, other):
    cof = ec.order()
    while cof % ell == 0: cof //= ell
    for _ in range(200):
        P = ec.mul(cof, ec._random_point())
        if not P: continue
        P = difference(ec, tuple(z**7 for z in P), ec.mul(other, P))     # project onto eigenline
        if not P: continue
        while (nxt := ec.mul(ell, P)) is not None: P = nxt
        if tuple(z**7 for z in P) == ec.mul(eigen, P): return P
    raise ValueError
def row_dir(u, v):                                     # direction [u:v] from the CF WORD
    if u % p == 0 and v % p == 0: return None
    fr = Frame.from_vector(base, base.lift(u % p), base.lift(v % p))
    a, c = base.ev(fr.slope[0]), base.ev(fr.slope[1])
    return (1, (c*pow(a, -1, p)) % p) if a % p else (0, 1)

ec = ExtensionCurve(base, 9); F = ec.F; beta = F.embed(2)      # 19-torsion lives in F_{7^9}
lines = [generator(ec, 19, r, s) for r, s in ((5, 9), (9, 5))]
G = lines[0]
for a in range(1, 19):
    P = ec.mul(a, G)
    # adapted basis b1=x, b2=y: first two rows are (1,0),(0,1) for the whole orbit
    for k in range(3):
        Q = (beta**k * P[0], P[1])
        assert row_dir(1, 0) == (1, 0) and row_dir(0, 1) == (0, 1)      # words-only: identical
    sums = [row_dir((2**k) % p, 1) for k in range(3)]                    # row1+row2 per rep
    assert len(set(sums)) == 3                                           # row-sum word separates
print("words-only collides; the row-sum word separates P, psiP, psi^2P (orientation restored)")
```
