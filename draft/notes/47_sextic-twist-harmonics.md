# The sextic layer: how the six twists act on the Hecke-angle Weyl spectrum

> **Verified** (`y²=x³+g^j`, `j=0..5`; split primes to `3·10⁴`). Completes the arc notes
> [23](23_hecke-angle-equidistribution.md) → [25](25_grossencharacter-explicit.md) →
> [46](46_effective-equidistribution-rate.md): the order-6 **finite part** of the
> Grössencharacter `ψ`, read directly off the twist action on the Weyl sums. Runnable:
> [47_code/sextic_twist_harmonics.py](47_code/sextic_twist_harmonics.py).

## The six twists are a μ₆ rotation of the Frobenius angle

For a split prime `p≡1 mod 3` and a sextic non-residue `g`, the six twists `y²=x³+g^j`
multiply the Frobenius by the sextic residue character `χ=(4·/π)₆∈μ₆` (this is the
`Curve.j0` closed form, `#E=p+1+Tr(χ̄·π)`). As `j` runs `0..5`, `χ` runs through all of
`μ₆`, so the twists **rotate the Frobenius angle through the full μ₆**:

```
a_p^{(j)} = 2√p · cos(α_p + k(j)·π/3),   {k(j)} = {0,…,5}  (a permutation).
```

The six normalized traces are therefore a single μ₆ orbit of cosines. Verified pointwise:
`a_p^{(j+3)} = −a_p^{(j)}` (the quadratic subtwist, `k↦k+3` is `×(−1)`), so the six values
are three `±` pairs and take at most three distinct magnitudes — the three μ₆ cosine
magnitudes `|cos(α+kπ/3)|`, `k=0,1,2`.

## The sextic selection rule on the Weyl spectrum

The `m`-th Chebyshev Weyl sum `S_m^{(j)} = Σ_p T_m(a_p^{(j)}/2√p) = Σ_p cos(m(α_p+k(j)π/3))`
(the real partial sum of `L(ψ^m,s)` for the `j`-th twist, note 46) obeys a clean rule:

```
6 ∣ m   ⇒   S_m^{(j)} is INDEPENDENT of j    (cos(m(α+kπ/3)) = cos(mα))
6 ∤ m   ⇒   (1/6) Σ_j S_m^{(j)} = 0          (geometric sum of 6th roots vanishes)
```

Verified exactly (to `10⁻⁶`): `m=6` has twist-spread `0` (identical across all six twists)
and a nonzero value (`≈−6.03`, itself an honest `O(√N)` Weyl sum); `m=1..5, 7` are
twist-sensitive (large spread) yet their twist-average is `0`.

This *is* the order-6 finite part of `ψ`: the Hecke power `ψ^m` has trivial sextic part — it
is "geometric," insensitive to the twist — exactly when `6∣m`; otherwise the sextic
character rotates it, and summing over the μ₆ orbit annihilates it. The twist action
diagonalizes the Weyl spectrum into the one twist-invariant harmonic per six and the
twist-covariant remainder.

## The equidistribution rate is twist-invariant

Every twist is itself a `j=0` CM curve, so each is arcsine-equidistributed at the ERH
`1/√N` rate (note 46) — the rate holds across the whole μ₆ orbit, not just the base curve.
The finite-`N` discrepancy constant `D_N·√N` splits by cosine-magnitude class:

| twist `j` | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| `D_N·√N` | 0.62 | 1.00 | 1.39 | 0.62 | 1.00 | 1.39 |

The `j↔j+3` mirror is the `±` pairing (negation `θ↦π−θ` preserves the discrepancy). The
three distinct constants are the three cosine-magnitude classes — an artifact of the real
`arccos`-folding (which loses the sign of the angle); the exactly-twist-invariant object is
the magnitude of the *complex* Hecke Weyl sum `|Σ_p e^{imα_p}|`, which the rotation `α↦α+kπ/3`
preserves by construction. So: **rate twist-invariant, finite-`N` constant class-dependent.**

## The completed arc

- **Note 23** — the CM angles are arcsine (not Sato–Tate): `L(E,s)=L(ψ,s)` for a CM
  Grössencharacter.
- **Note 25** — `ψ` explicit: infinity type `(1,0)`, finite part the sextic residue
  character; the six twists realize its μ₆ orbit.
- **Note 46** — the *rate*: the Weyl sums are the Hecke `L(ψ^m)` partial sums, `O(√N)` (ERH),
  giving `D_N=O(1/√N)`; the `m=2` moment separates CM (`0`) from Sato–Tate (`−½`).
- **Note 47** (this) — the *sextic symmetry* of that spectrum: `S_m` twist-invariant iff
  `6∣m`, else twist-averaging to zero — the order-6 finite part made quantitative.

Together: the CM `a_p` statistics are a main term (the split-prime count, `m=0`) plus a Hecke
spectrum of entire-`L` Weyl sums of ERH `√`-size, and the sextic twist acts on that spectrum
as the μ₆ character, fixing exactly the `6∣m` harmonics.

## Reproducible example

```python
import math, sympy
from draft import Curve
from draft.curve import _sextic_nonresidue

rows = []
for p in sympy.primerange(7, 30000):
    if p % 3 != 1: continue
    g = _sextic_nonresidue(p)
    rows.append((p, [p + 1 - Curve.j0(p, pow(g, j, p)).order for j in range(6)]))
N = len(rows)
cheb = lambda m, x: math.cos(m * math.acos(max(-1.0, min(1.0, x))))

assert all(a[j + 3] == -a[j] for _, a in rows for j in range(3))     # mu_6 orbit (3 +/- pairs)
for m in range(1, 8):
    S = [sum(cheb(m, a[j] / (2 * math.sqrt(p))) for p, a in rows) for j in range(6)]
    if m % 6 == 0:
        assert max(abs(S[j] - S[0]) for j in range(6)) < 1e-6        # twist-INVARIANT
    else:
        assert abs(sum(S) / 6) < 1e-6                                # twist-AVERAGE = 0
print("sextic rule: S_m twist-invariant iff 6|m, else twist-average 0 (order-6 finite part of psi)")
```
