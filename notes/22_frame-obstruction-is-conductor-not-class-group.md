# Bridge #1: the frame obstruction is a conductor, not a class group (Picard trivial)

> **Verified** (computed). Tests whether note 04's frame-recursion obstruction connects
> to `tmp/statements_only/ClassGroupsAndFields.lean`. Answer: **no** — it is a
> conductor / non-domain phenomenon with *trivial* Picard group, not a class-group
> invariant.

## The ring

Note 04 stops the frame recursion at `R⊗_Z R` with `R = Z[ω]`:
$$R\otimes R \;\cong\; R[t]/(t^2+t+1)\;\cong\;\{(x,y)\in R\times R : x\equiv y \bmod \pi\},\qquad \pi = 1-\omega,\ N(\pi)=3.$$
This is a **non-maximal order** of index 3 in the maximal order `O_max = R×R`, inside the
**split étale algebra** `Q(ω)⊗Q(ω) ≅ Q(ω)×Q(ω)` — not a field, and **not a domain**:
`(π,0)·(0,π) = 0` with both factors in `O`. Its conductor is `𝔣 = πR×πR` (the ramified
prime over 3, non-principal — note 04).

## The computation

`ClassGroupsAndFields` bounds `#Cl(𝓞_K)[ℓ]` for number **fields** `K` (maximal orders).
The frame ring is neither a field nor maximal, so the relevant invariant is the Picard
group `Pic(O)`, computed by the order class-number formula (Neukirch I.12.12):
$$|\mathrm{Pic}(O)| = \frac{h(O_{\max})\cdot |(O_{\max}/\mathfrak f)^\times|}{[O_{\max}^\times : O^\times]\cdot |(O/\mathfrak f)^\times|}.$$
With `h(O_max)=1`, `(O_max/𝔣)^× = (F_3^×)^2` (order 4), `(O/𝔣)^× = `diagonal `F_3^×`
(order 2), and `[O_max^×:O^×] = 36/18 = 2` (because `μ₆ → F_3^×` is surjective with
kernel `μ₃`, so `O^× = {(u,v)∈μ₆² : u≡v mod π}` has order 18):
$$|\mathrm{Pic}(R\otimes R)| = \frac{1\cdot 4}{2\cdot 2} = 1.$$

## Reading it

The Picard group is **trivial**. So note 04's "not a PID" is correct but is **not** a
class-group statement: `O` fails to be a PID because it is **not a domain** (zero
divisors) and its **conductor ideal `𝔣` is non-invertible** — the ramified-3 conductor is
what blocks single-scalar content extraction (the frame needs a Euclidean *domain* with
`gcd`, which the split order is not). There is no nontrivial ideal class here.

**Bridge #1 is a near-miss.** The "class-group territory" intuition does not land:
`ClassGroupsAndFields` is about `Cl` of number fields (maximal orders), while the frame
obstruction is the **conductor / non-invertibility** of a non-maximal order in a split
algebra — a finer, local invariant that is trivial at the Picard level. The corpus
statement supplies no leverage here.

One internal coherence worth noting: the conductor prime is `π = 1-ω`, `N(π)=3` — the
**ramified prime over 3**, which is exactly the anomalous prime of the torus thread
(notes 06–07: residue field `F_9`, `U` a primitive root, the doubled-LTE valuation). The
frame and the torus trip over the *same* prime, even though neither is governed by
`ClassGroupsAndFields`.

## Reproducible example

```python
from draft.eisenstein import Eis

pi = Eis(1, -1)                                   # 1 - omega, N(pi) = 3
assert pi.norm() == 3
mu6 = [Eis(1,0), Eis(-1,0), Eis(0,1), Eis(0,-1), Eis(-1,-1), Eis(1,1)]
red3 = lambda z: (z.a + z.b) % 3                  # R -> F_3  (omega |-> 1)

# O = {(x,y): red3(x)==red3(y)} is NOT a domain
assert (pi * Eis(0), Eis(0) * pi) == (Eis(0), Eis(0))     # (pi,0)*(0,pi) = 0

# order class-number formula  ->  Pic(R (x) R) = 1
O_units = sum(1 for u in mu6 for v in mu6 if red3(u) == red3(v))   # = 18
idx = 36 // O_units                                               # [O_max^x:O^x] = 2
pic = 1 * ((3 - 1) * (3 - 1)) // (idx * (3 - 1))                   # = 1
assert O_units == 18 and idx == 2 and pic == 1
print("Pic(Z[w](x)Z[w]) = 1  (trivial): the frame obstruction is conductor, not class group")
```

## Scope

Exact (finite computation). The upshot for the Lean corpus: the frame side does **not**
import anything from `ClassGroupsAndFields`; its obstruction is a trivial-Picard
conductor fact. The genuine corpus contact remains the torus's Frobenius/Hecke zeta
(note 21) and, prospectively, the regulator/height bridge #2.
