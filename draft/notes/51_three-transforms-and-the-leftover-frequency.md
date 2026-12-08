# The three Fourier transforms, and the one leftover frequency

> **Synthesis** (reproducible core verified on `toy(7,3)`, the deployment-degree toy;
> [51_code/three_transforms.py](51_code/three_transforms.py)). The **transforms**
> companion to note [49](49_moves-in-the-frequency-domain.md) (which classified the
> **moves**). Unifies the Heisenberg/Weil face (notes
> [33](33_weil-representation-fourier-crossing.md)/[34](34_cm-orbit-fourier-capability.md)),
> the CM-resolvent/XTR face (notes [35](35_decisional-orbit-fingerprint.md)/[38](38_quotient-survival-orientation-levels.md)),
> and the Hecke-angle/μ₆ face (notes [46](46_effective-equidistribution-rate.md)/[47](47_sextic-twist-harmonics.md)/[48](48_mu6-dft-bridges-per-point-to-sextic.md)).

## The three transforms

Across the corpus there are exactly **three Fourier transforms**, each over a different
group, each built piecemeal. Named together:

| | transform | group / frequency axis | diagonalizes | status |
|---|---|---|---|---|
| **α** | Heisenberg / Weil `W` over `E[ℓ]` | `G₂` (momentum); `W` swaps `G₁↔G₂` | translation vs modulation (the Lagrangian pair) | notes 33–34 |
| **β** | CM order-3 resolvent | `⟨ψ⟩≅Z/3`; `A_0,A_1,A_2` | the CM action `ψ=[ω]` on the orbit `{P,ψP,ψ²P}` | notes 34–38 (`A_0=S`, XTR trace) |
| **γ** | Hecke angle / μ₆ | `μ₆` (CM units) and the angle `θ_p` | the sextic-unit action; per point the projection channels | notes 46–48 |

Note 48 is already the shared **μ₆ rung** between α (the per-point coordinate projection)
and γ (the per-ensemble Hecke spectrum): the projection channels `u, s_x, s_y` are the
pure μ₆ harmonics, and the one un-pinned channel (the content's μ₆ phase) is what γ's
sextic character `χ₆` normalizes globally.

## The unifying principle

> **Each transform diagonalizes the small abelian action it has, and the discrete log is
> the leftover regular-representation frequency that none of them resolves.**

Concretely, on the scalar line `G₁ ≅ Z/ℓ` (verified, `ℓ=13`):

- **β** — `ψ=[λ]` (order 3) partitions the line into orbits `{a, λa, λ²a}`; the resolvent
  `A_0 = S(P)` (the XTR trace) is an **orbit invariant**. It resolves the `(ℓ−1)/3`
  orbits but leaves the scalar free `3`-fold inside its orbit.
- **γ** — the μ₆ CM-unit action; its **μ₆-average** `(1/6)Σ_i g^i` keeps only the
  invariant channel (the `u`-line) and annihilates `s_x, s_y, content` (note 48's rule =
  note 47's `6∣m` survivor, per point). It resolves the μ₆ cosets, not the scalar.
- **α** — the pairing deposits the scalar as the **exponent** `ζ^a ∈ μ_ℓ` (note 19). A
  multiplicative character of order `m` is **constant on `μ_ℓ`** (blind to `a`) unless
  `ℓ ∣ m`; every cheap/smooth character (including the order-6 μ₆ one) is coprime to `ℓ`,
  hence blind. The one character that separates all `ℓ` values of `a` has order divisible
  by `ℓ` — evaluating it *is* the discrete log.

So all three resolve a **finite** action — orders `3`, `6`, and the coprime-character
group — and the scalar sits at the **order-`ℓ` frequency**, orthogonal to the entire
cheap spectrum. The three transforms are three ways of diagonalizing *everything except*
that one frequency; the dlog is not a wall added on top, it is the single harmonic the
available symmetry leaves undetermined.

## How this pairs with note 49

Note 49 classified the **moves** (the `GL₂(Z[ω])`/torus generators) by eigenvalue
modulus: root-of-unity (μ₆, periodic), `√p` (Frobenius, Hecke rotation), hyperbolic
(Pell, regulator), plus the CF descent (transfer-operator continuum). This note
classifies the **transforms** (the harmonic analyses) by which abelian action they
diagonalize. The two are dual views of the same frequency-domain program:

- moves **α**-side: `W` is the metaplectic element; the `D₆`/CM generators are its
  root-of-unity moves;
- moves **γ**-side: the Frobenius move's rotation angle `arg(π)` is the Hecke frequency
  whose μ₆ symmetry is γ's sextic character;
- the Pell/CF pieces (note 49) are the **dynamical** frequencies with no finite-group
  transform — the genuinely continuous part, where note 49's open CF-transfer-operator
  computation lives.

## Scope

The reproducible core is the *scalar-line shadow* of each transform (orders 3, 6, and a
surrogate field `F_79 ⊃ μ_13` for the character-blindness), kept cheap and exact; the
full α/β transforms over `F_{p^k}` are in the note 33/34/35 code. No new capability —
this is the capstone that names the three transforms as one family and states the
"dlog = leftover frequency" principle precisely. The wall is exactly where notes 19/32
put it: reading the order-`ℓ` frequency.

## Reproducible code

[51_code/three_transforms.py](51_code/three_transforms.py) — verifies, on `toy(7,3)`:
β's order-3 orbit partition of the scalar line; γ's μ₆-average selection rule (survive
iff invariant); and α's character-blindness (order `m` coprime to `ℓ` is constant on
`μ_ℓ`, only `ℓ∣m` separates = the dlog).

> **End-note (expert correction — "leftover frequency" is loose).** Two sharpenings of
> the α-side wording:
>
> 1. **Not "one frequency."** `μ_ℓ≅Z/ℓ` (prime) has **`ℓ−1`** nontrivial characters, all
>    of order `ℓ`; characters of order coprime to `ℓ` restrict to `μ_ℓ` trivially. The
>    real distinction the experiments show is **character *evaluation* vs *index
>    extraction*** — a pairing lets you *evaluate* an order-`ℓ` character on `ζ^a`
>    (produce a field element), but the hard output is the **integer index** `a` relative
>    to a generator. "The dlog is the one leftover frequency" should read "the dlog is
>    index extraction," not "a missing character."
> 2. **Embedding degree does not imply a smooth cofactor.** `k=ord_ℓ(p)=12` gives
>    `ℓ∣p^k−1`, but it does **not** imply `(p^k−1)/ℓ` is smooth; the earlier "cheap
>    transforms live on the smooth cofactor, dlog on the single large prime" overstated.
>    The defensible statement is the eval/extract split above (and that `μ₆`/order-3 etc.
>    are coprime-to-`ℓ` characters, hence blind to `a`), with no smoothness claim.
