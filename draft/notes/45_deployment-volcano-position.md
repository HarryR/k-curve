# Where the deployment curves sit in their volcanoes — direction B, bounded

> **Verified** (BN254, BLS12-381, secp256k1, from `family.py` + known parameters).
> Anchors the isogeny direction to the *real* curves instead of a generic `j≠0` toy
> (note [44](44_f13-isogeny-volcano.md)), and **bounds** direction B: at these curves there
> is no horizontal class-group action. Runnable:
> [45_code/deployment_volcano_position.py](45_code/deployment_volcano_position.py).

## The question, on-target

The volcano toy (note 44) necessarily wandered into `j≠0` curves. The curves we actually
care about — BN254, BLS12-381 (pairing-friendly) and secp256k1 (SEC-2) — are all **`j=0`,
CM by the maximal order `O_K=Z[ω]` (disc `−3`)**. So the right question isn't a generic
volcano; it's **where each real curve's Frobenius sits**, and what isogeny structure that
leaves available at deployment.

## Frobenius conductors

For a `j=0` ordinary curve with Frobenius trace `t`,
```
4p − t² = 3·f² ,    f = conductor of Z[π] inside O_K
```
and `f` measures how deep the Frobenius reaches below the crater: the `ℓ`-volcano has height
`v_ℓ(f)`, so a descending `ℓ`-isogeny (leaving the `j=0` / disc-`−3` locus, to a curve of
smaller endomorphism order and `j≠0`) exists exactly when `ℓ∣f`. Verified `4p−t²=3f²` for
all three, with:

| curve | `f` factorization |
|---|---|
| **BN254** | `59 · (127-bit prime)` |
| **BLS12-381** | `11 · 31 · 503 · 10177 · 64223 · 859267 · 52437899 · 24305087161 · (64-bit prime)` |
| **secp256k1** | `3 · 79 · 349 · 2698097 · (large prime)` |

(The runnable version verifies the CM identity and extracts the `≤10⁶` factors by trial
division — the cheaply-accessible descending volcanoes; the full factorizations above are
recorded from an offline factor.)

## The bound on direction B

`Cl(O_K)=Cl(Z[ω])` is **trivial** (`h(−3)=1`). The horizontal (ideal-class) action at the
crater is the class-group action — but with class number 1 it **fixes the curve**: there is
no horizontal graph of distinct `j=0` curves to walk, i.e. **no CSIDH-style action here**.
The only `ℓ`-isogenies that leave the `j=0` locus are the **descending** ones at `ℓ∣f`, and
those go to curves of smaller endomorphism order outside the project's target.

So, anchored to the deployment curves, the oriented-isogeny / ring-class-group direction
gives **no new horizontal handle** — which is the between-curves echo of the within-curve
dlog-opacity of notes 28–43. The whole CM structure that makes these curves special
(`j=0`, the GLV endomorphism `[ω]`, class number 1) is exactly what makes their crater a
single vertex. This reinforces the note-22 bridge to `ClassGroupsAndFields`: the triviality
of `Cl(Z[ω])` is doing the work in both places.

## What remains genuinely between-curves

- The **descending** edges at `ℓ∣f` are real but exit the `j=0` locus (and isogenies are a
  well-studied subject); the small accessible primes (`59`; `11,31,503,…`; `3,79,349`) are
  their only cheap entrances. Note 44's mechanism (the elementary 2-isogeny, the transport
  criterion `aH⊆H`) is how one would compute them if a specific descent mattered.
- A still-open, on-target micro-question: does the smoothness of `f` (notably BLS12-381's,
  with eight small factors) interact with anything deployment-relevant — e.g. the
  small-subgroup / cofactor structure, or the GLV decomposition? Left as a flagged
  curiosity, not pursued.

## Reproducible example

```python
import draft.family as fam
from math import isqrt

def frob_conductor(p, t):
    assert p % 3 == 1 and (4*p - t*t) % 3 == 0
    f = isqrt((4*p - t*t) // 3)
    assert 3*f*f == 4*p - t*t                       # 4p - t^2 = 3 f^2 (CM disc -3 f^2)
    return f
def small_primes(f, bound=10**6):
    out, d, m = [], 2, f
    while d <= bound and d*d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0: m //= d
        d += 1 if d == 2 else 2
    return out

bn = fam.BN254; u = fam.SEEDS["BN254"]
assert small_primes(frob_conductor(bn.prime(u), bn.trace(u))) == [59]
p = 2**256 - 2**32 - 977
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
assert small_primes(frob_conductor(p, p + 1 - n)) == [3, 79, 349]
print("j=0 deployment curves sit at the crater; Cl(Z[w])=1 => no horizontal action; "
      "descending ell-isogenies only at ell | f (BN254: 59; secp256k1: 3,79,349)")
```
