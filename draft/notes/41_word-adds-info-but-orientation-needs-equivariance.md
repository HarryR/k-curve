# The CF word adds point-level info — but orientation needs a Frobenius-*equivariant* frame

> **Resolved + verified** (expert-answered; `toy(7,3)`, levels `ℓ=13` and `ℓ=19`, all four
> eigenlines). Answers note [40](40_line-frame-content-ideal-predicts-phase.md)'s open
> question (does the CF **word** carry point-level information?) and draws the sharp
> boundary: it does, but any Frobenius-*invariant* statistic is capped and cannot see
> orientation. Runnable: [41_code/word_vs_orientation.py](41_code/word_vs_orientation.py).

## Setup

`Frame.line_frame(curve, ℓ, r)` has inputs `(ℓ, π−r)` that do **not** depend on `P`, so its
word — like its content — is constant on the whole line. To probe point-level information
the integral pair fed to the canonical fold must itself depend on `P`. A basis-*independent*,
discrete-log-free, point-dependent construction (the expert's): for `P=(x,y)` on the
`r`-eigenline with minimal field `F_{7^d}`, `d=ord_ℓ(r)`, take the field norms
`N(x), N(y) ∈ F_7` **from the minimal field** (a larger ambient field raises both to an
extra power and erases distinctions), Eisenstein-lift each, and `Frame.from_vector` the
pair.

## Result A — the word does add point-level information

| level | eigenvalue `r` | `d` | nonzero pts | distinct words | distinct contents | distinct `(W,s)` |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 1 | 1 | 12 | 6 | 4 | **12** |
| 13 | 7 | 12 | 12 | 1 | 1 | 1 |
| 19 | 5 | 9 | 18 | 2 | 2 | 2 |
| 19 | 9 | 9 | 18 | 2 | 2 | 2 |

On the rational level-13 line (`r=1`, `d=1`) the **word adds information beyond the exact
content**: four scalar values become twelve distinct `(word, scalar)` pairs. (Here `d=1`,
so this is exactly the ordinary base-field frame.) On each level-19 line the two outputs
distinguish `P` from `−P` (odd degree ⇒ `N(−y)=−N(y)`), and the word makes no finer
distinction than the content. So note 40's open question is answered **yes** — but only
where Frobenius is non-transitive.

## Result B — the orientation obstruction (stronger than the experiment)

The norm pair is a **Frobenius-invariant** statistic, so it can take at most as many values
as there are **Frobenius orbits** on the line — and it already attains that cap (orbit
counts `12, 1, 2, 2` equal the distinct-`(W,s)` counts, verified). The obstruction is
general: let `f` be *any* Frobenius-invariant statistic (`f(πP)=f(P)`). On a line where
`ψP=[λ_r]P` with `λ_r=r^b mod ℓ`, we have `ψ=π^b`, hence

```
ψ = π^b   ⟹   f(ψP) = f(P)     — orientation is invisible.
```

The eigenvalues of note 40 give, on the three extension lines:

| level, line | relation |
|---|---|
| `ℓ=13, r=7` | `ψ = π⁴` |
| `ℓ=19, r=5` | `ψ = π⁶` |
| `ℓ=19, r=9` | `ψ = π⁶` |

So no invariant CF word, however elaborate, can distinguish `P, ψP, ψ²P` on these lines.
The one escape is the rational line (`r=1`): there Frobenius is trivial, invariance is
vacuous, and orientation *is* detectable (which is exactly the base-field case).

## The design consequence

**Basis independence and Frobenius invariance are different requirements.** The geometric
`x`-coordinate is basis-independent yet Frobenius-*equivariant* — `x(πP)=x(P)^7` — and it
retains orientation precisely because it does **not** identify all conjugates. The
resolvents `A_j` (notes 34/38) have that same feature. The toy eliminates one design:
**collapsing the input to Frobenius invariants before the fold discards the orientation we
want to measure.**

So the open direction is now specific: **a Frobenius-equivariant point frame**. The
coefficient-frame tuple of the deferred `(2)` construction (expand `x,y` in an `F_p`-basis
of `F_{p^m}` and frame each of the `m` coefficient pairs; faithful but basis-dependent)
gives a baseline. The substantive test is whether a *smaller part* of its CF data
transforms predictably under basis change **and** still distinguishes `P, ψP, ψ²P`. That is
the next experiment; the norm-pair/invariant route is closed.

**Delivered in [42](42_moore-determinant-equivariant-frame.md):** the **Moore determinant**
`D(P)=x·y⁷−x⁷·y` is exactly such a Frobenius-equivariant frame readout — `D(πP)=D(P)⁷`,
`D(ψP)=2D(P)`, so an orbit gets distinct values `D,2D,4D` — and it is a basis-independent
contraction of the coefficient frames (verified through the constructor). The remaining
CF-specific question is now sharp: can *strictly less* than the reconstructed coefficient
vectors (e.g. the words without the content scalars) reproduce this orientation law?

## Reproducible example

```python
import random
from draft import Curve
from draft.extension import ExtensionCurve
from draft.frame import Frame

random.seed(41); base = Curve.toy(7, 3); p = 7
def order_mod(r, ell):
    d, x = 1, r % ell
    while x != 1: x, d = x*r % ell, d+1
    return d
def generator(ec, ell, eigen, other):
    cof = ec.order()
    while cof % ell == 0: cof //= ell
    for _ in range(200):
        P = ec.mul(cof, ec._random_point())
        if not P: continue
        P = ec.add(tuple(z**7 for z in P), ec.mul(other, (P[0], -P[1])) if P else None)
        if not P: continue
        while (nxt := ec.mul(ell, P)) is not None: P = nxt
        if tuple(z**7 for z in P) == ec.mul(eigen, P): return P
    raise ValueError("sample failed")

for ell, degree, eigs in ((13, 12, (1, 7)), (19, 9, (5, 9))):
    ec = ExtensionCurve(base, degree); F = ec.F
    lines = [generator(ec, ell, r, s) for r, s in (eigs, eigs[::-1])]
    for idx, r in enumerate(eigs):
        G, d = lines[idx], order_mod(r, ell)
        norm = lambda z: z ** ((p**d - 1)//(p-1))               # minimal-field norm -> F_7
        to_f7 = lambda v: next(k for k in range(p) if v == F.embed(k))
        pairs, orbits = set(), set()
        for a in range(1, ell):
            P = ec.mul(a, G)
            fr = Frame.from_vector(base, base.lift(to_f7(norm(P[0]))), base.lift(to_f7(norm(P[1]))))
            pairs.add((tuple(fr.word) if fr.word else None, fr.s))
            orbits.add(frozenset((a*pow(r, i, ell)) % ell for i in range(d)))
        assert len(pairs) == len(orbits)                        # invariant stat capped at orbit count
        # psi = pi^b on extension lines => orientation invisible to any Frobenius-invariant stat
        lam = (r + 2) % ell
        assert (d == 1) or any(pow(r, b, ell) == lam for b in range(1, d+1))
print("word adds info where Frobenius is non-transitive; orientation needs a Frobenius-equivariant frame")
```
