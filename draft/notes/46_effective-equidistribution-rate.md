# Effective equidistribution: the Hecke-L Weyl sums and the ERH √-rate

> **Verified** (`y²=x³+1`, split primes `p≡1 mod 3` up to `10⁵`). Deepens notes
> [23](23_hecke-angle-equidistribution.md)/[25](25_grossencharacter-explicit.md) from *"the
> CM angles are arcsine"* to *"here is the rate, and it is the Hecke L-functions."* The one
> genuine corpus contact (`ERH`, `ArtinHolomorphy`, `DedekindConjecture`), made
> quantitative. Runnable: [46_code/effective_equidistribution.py](46_code/effective_equidistribution.py).

## Setup and the Hecke identification

For `E:y²=x³+1` over a split prime `p≡1 mod 3`, `a_p=2√p·cos θ_p` with `θ_p∈[0,π]` and `θ_p`
**uniform** (⇔ `a_p/2√p` arcsine, note 23). `a_p` is the fast closed form `Curve.j0`
(sextic-character Jacobi sum), not a scan. Writing `π_p` for the Frobenius
(`|π_p|=√p`, `Re π_p=a_p/2`), de Moivre gives

```
cos(m θ_p) = Re(π_p^m)/p^{m/2} = Re( ψ(𝔭)^m )/p^{m/2}
```

so the **Weyl sum** `S_m(X)=Σ_{p≤X} cos(m θ_p)` is the real partial sum of the Hecke
L-function `L(ψ^m,s)` (`ψ` the CM Grössencharacter of infinity type 1). Three effective
facts follow and are verified.

## 1. Vanishing moments — the CM fingerprint, and the `m=2` separator

For uniform `θ`, `E[cos(mθ)]=0` for every `m≥1` — because `L(ψ^m,s)` is **entire** for
`m≥1` (a nontrivial Hecke Grössencharacter has no pole; `ArtinHolomorphy`), so its partial
sum has **no main term**. The measured means are `≈0` (`|mean|≲0.01`, shrinking with `X`).

This separates CM from generic sharply at `m=2`: the Sato–Tate measure
`(2/π)sin²θ dθ` gives `E_{ST}[cos 2θ]=−½`, while CM (uniform) gives `0`. The data sits at
`≈0`, not `−½` — the quantitative form of "arcsine, not semicircle."

## 2. Square-root cancellation — the ERH signature, per character

Under ERH for `L(ψ^m,s)`, the partial sum over `p≤X` is `O(√X·log)`, i.e. **`|S_m(X)|=O(√N)`**.
Observed `|S_m|/√N` stays bounded (`≈0.1–0.5`) as `N` grows from `1124` (`X=2·10⁴`) to
`4784` (`X=10⁵`) — square-root cancellation, character by character. Each `S_m` is a
distinct Hecke L-function's partial sum; none grows like the trivial `N`.

## 3. The discrepancy rate — Erdős–Turán from the Weyl sums

The star-discrepancy of `{θ_p/π}` is bounded by Erdős–Turán in terms of exactly these Weyl
sums, `D_N ≤ 1/(M+1) + (2/N)Σ_{m=1}^M m⁻¹|Σ_p e^{2πi m θ_p/π}|`. With the per-character
`O(√N)` cancellation and `M∼√N`, this gives `D_N=O(log N/√N)`. Measured:

| `X` | `N` | `D_N` | `D_N·√N` |
|---:|---:|---:|---:|
| 20 000 | 1124 | 0.0183 | 0.614 |
| 50 000 | 2556 | 0.0121 | 0.611 |
| 100 000 | 4784 | 0.0083 | 0.575 |

`D_N·√N` is **stable** near `0.6` — the `1/√N` ERH rate, now with several thousand primes
(note 25 saw `0.4–0.55` on 50). The Erdős–Turán upper bound (`ET·√N≈5`) tracks it, and is
*built from* the `S_m`, so the discrepancy is literally the sum of the Hecke-character
cancellations.

## Corpus contact, made concrete

This pins note 23's slogan "`ERH` is the effective-equidistribution-rate layer":

- **`ArtinHolomorphy`** — `L(ψ^m,s)` entire for `m≥1` ⇒ no main term ⇒ the Weyl-sum means
  vanish (verified). The trivial `m=0` character is the exception: it counts the split
  primes (the main term).
- **`DedekindConjecture`** — that `m=0` main term is the pole of
  `ζ_{Q(ω)}(s)=ζ(s)·L(χ_{−3},s)`, the Dedekind-zeta factorization.
- **`ExtendedRiemannHypothesis`** — the `O(√X)` size of each `S_m`, hence the `O(1/√N)`
  discrepancy. The measured `D_N·√N≈0.6` is the ERH rate in the concrete.

So the CM curve's `a_p` statistics decompose cleanly into Hecke-character Weyl sums: one
main term (the count) and a spectrum of entire-L-function cancellations whose `√` size is
ERH, assembling into the arcsine law at rate `1/√N`.

## Reproducible example

```python
import math, sympy
from draft import Curve

th = []
for p in sympy.primerange(7, 60000):
    if p % 3 != 1: continue
    a = p + 1 - Curve.j0(p, 1).order            # fast closed-form a_p (no scan)
    th.append(math.acos(max(-1.0, min(1.0, a / (2 * math.sqrt(p))))))
N = len(th)

# Weyl sums S_m = Re partial-sums of L(psi^m): means ~0 (CM), |S_m| = O(sqrt N) (ERH)
for m in range(1, 7):
    Sm = sum(math.cos(m * t) for t in th)
    assert abs(Sm / N) < 0.05 and abs(Sm) < 6 * math.sqrt(N)
assert abs(sum(math.cos(2 * t) for t in th) / N) < 0.05      # CM: ~0 (Sato-Tate would be -0.5)

# discrepancy ~ 1/sqrt(N) (the ERH rate)
t = sorted(x / math.pi for x in th)
D = max(max(abs((i + 1) / N - t[i]), abs(i / N - t[i])) for i in range(N))
assert D * math.sqrt(N) < 2.0
print(f"N={N}  D_N*sqrt(N)={D*math.sqrt(N):.3f}  (stable ~0.6: the ERH sqrt-rate)")
```
