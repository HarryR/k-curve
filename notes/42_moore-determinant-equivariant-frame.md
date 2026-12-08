# The Moore determinant: a Frobenius-equivariant frame that resolves CM orientation

> **Resolved + verified** (expert-answered; `toy(7,3)`, levels `ℓ=13` and `ℓ=19`, all four
> eigenlines). Delivers the Frobenius-*equivariant* frame that note
> [41](41_word-adds-info-but-orientation-needs-equivariance.md) showed was required, and
> realizes it as a basis-independent readout of the coefficient frames (the deferred `(2)`
> construction). No change to `ExtensionCurve`. Runnable:
> [42_code/moore_determinant.py](42_code/moore_determinant.py).

## The statistic

For an affine point `P=(x,y)`, take the determinant of the coordinate pair against its
Frobenius conjugate — a **Moore determinant**:

```
D(P) = det [[x, y], [x⁷, y⁷]] = x·y⁷ − x⁷·y.
```

It satisfies two exact covariance laws on the marked curve (`ψ(x,y)=(2x,y)`, verified for
every tested point):

```
D(πP) = D(P)⁷      (Frobenius-equivariant)
D(ψP) = 2·D(P)     (η = 2, the CM action)
```

So wherever `D(P)≠0`, the three CM representatives take **distinct** values `D, 2D, 4D` —
`D` resolves orientation, exactly what no Frobenius-*invariant* statistic can (note 41).
Its failure locus is explicit: `D(P)=0` iff `x,y` are linearly dependent over `F_7`.

## What the toy test found

| level | eigenvalue `r` | nonzero pts | distinct `D` | `D=0` | span dim over `F_7` |
|---:|---:|---:|---:|---:|---:|
| 13 | 1 | 12 | 1 | 12 | 0 |
| 13 | 7 | 12 | **12** | 0 | 2 |
| 19 | 5 | 18 | **18** | 0 | 3 |
| 19 | 9 | 18 | **18** | 0 | 3 |

The rational line (`r=1`) is the expected negative control: Frobenius fixes both
coordinates, so `D≡0`. On each extension line this one value is **injective** — including
both level-19 lines, where a single target resolvent failed (note 39). The injectivity is
an exhaustive toy observation; only the covariance and the vanishing criterion are general.

## Why it is a readout of the coefficient frames

Choose any `F_7`-basis `b_i` of the coordinate field and write `x=Σ u_i b_i`,
`y=Σ v_i b_i`. Then

```
D(P) = Σ_{i<j} (u_i v_j − u_j v_i)·(b_i b_j⁷ − b_i⁷ b_j),
       └── minor of two coefficient pairs ──┘ └── basis contribution ──┘
```

This pins down exactly what "transforms predictably under basis change" means: changing the
basis changes the minors and the basis contributions, but their contraction is the **same
field element**; applying Frobenius to the *point* instead gives its 7th power. Those are
precisely the two operations note 41 needed to separate.

Verified **through the actual frame constructor**: for each nonzero coefficient pair we
Eisenstein-lift and `Frame.from_vector`, recover the vector (zero marker for a zero pair),
and form the contraction. It equals `x·y⁷−x⁷·y` at all **60 nonzero line inputs** per basis
(both the polynomial basis and a sheared/reversed one). This establishes a basis-independent
readout of the coefficient frames. It does **not** yet show the CF *words alone* suffice —
the contraction used the reconstructed vectors, including their content scalars.

## The dimension benchmark

On both level-19 lines `ψ=π⁶`, so a nonzero value obeys `D^{7⁶}=2D` and `D^{7⁹}=D`:
Frobenius must have an **order-9 eigenvalue** on the span of the iterates of `D`, and since
`ord_9(7)=3`, that span needs at least **3 dimensions** over `F_7`. The observed values
attain this lower bound (span dim 3). This is a sharp, testable minimality claim for a
nonzero Frobenius-equivariant linear output carrying this phase — narrower than "smallest
possible encoding."

## The sharp remaining question

The Moore determinant is the baseline: a working control, a known failure locus
(`x,y` dependent over `F_7`), and a dimension benchmark. The CF-specific question is now
exactly stated:

> **Can a statistic computed from *strictly less* than the reconstructed coefficient
> vectors — e.g. the CF words without the content scalars — reproduce this orientation law
> under basis change?**

That is the next experiment; `D` gives it a benchmark to beat.

**Answered in [43](43_words-need-row-alignment.md):** one word per row is insufficient (it
drops each row's content independently, losing the inter-row alignment), but adding the
words of **row sums** recovers the projective pair `[x:y]` up to one common scale — hence
`z=x/y` with the orientation law — using no content scalar and no dlog. The Moore value `D`
itself still needs the one common scale (`D(cx,cy)=c²D`).

## Reproducible example

```python
import random
from draft import Curve
from draft.extension import ExtensionCurve

random.seed(42); base = Curve.toy(7, 3); p = 7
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

D = lambda P: P[0]*P[1]**p - P[0]**p*P[1]              # Moore determinant x y^7 - x^7 y
for ell, degree, eigs in ((13, 12, (1, 7)), (19, 9, (5, 9))):
    ec = ExtensionCurve(base, degree); F = ec.F; beta = F.embed(2)
    lines = [generator(ec, ell, r, s) for r, s in (eigs, eigs[::-1])]
    for idx, r in enumerate(eigs):
        G = lines[idx]; vals = []
        for a in range(1, ell):
            P = ec.mul(a, G); d = D(P); vals.append(d)
            assert D((P[0]**p, P[1]**p)) == d**p           # D(pi P) = D(P)^7
            assert D((beta*P[0], P[1])) == beta*d          # D(psi P) = 2 D(P)
        # injective on extension lines, identically zero on the rational line (r=1)
        assert (len(set(vals)) == ell-1) != (r == 1)
print("Moore determinant D=x y^7-x^7 y: Frobenius-equivariant, resolves CM orientation")
```
