# The mode dynamics under `[m]`: compression XOR orientation

> **Probed + verified** (`toy(7,3)`, `k=12`, all `m`, several base points;
> [56_code/mode_ladder.py](56_code/mode_ladder.py)). Candidate-1 from the MO scan: how the
> full oriented triple `(A_0,A_1,A_2)` (note [55](55_aligned-trace-product.md)) evolves
> under `[m]`. Result: a clean trade-off, no new operator, no missing locus for the index.

## The setup

With `t=e(P,Q)`, scalar mult sends `[m]P → t^m`, so

```
A_j([m]P) = A_j(t^m) = Σ_r η^{−jr} (σ^r t)^m,   σ: t ↦ t^{p^{k/3}},
```

a **weighted power sum** of the orbit roots `{t, σt, σ²t}`. Those roots are the roots of
the orbit cubic `X³ − S·X² + S^q·X − 1` (note 35), and *every* weighted power sum of a
cubic's roots satisfies that cubic's linear recurrence. Three consequences, all verified.

## (1) There is an oriented ladder — the same recurrence, three seeds

All three modes obey the **same** order-3 recurrence

```
u_m = S·u_{m−1} − S^q·u_{m−2} + u_{m−3},
```

the XTR recurrence of `trace_ladder`, differing only in their seeds
(`(A_j(O), A_j(P), A_j([2]P))`). So the full oriented triple `(A_0,A_1,A_2)([m]P)` does
close into an `O(log m)` ladder — orientation propagates, not just the trace. The
candidate-1 question "do the nontrivial modes close into a ladder?" is **yes**.

## (2) …but it is just `t`-powering — no compression, no new operator

Inverse finite Fourier gives `t = (A_0 + A_1 + A_2)/3` (verified): the three modes
**repackage `t=e(P,Q)` exactly**. So the oriented ladder is equivalent to powering `t` in
`F_{p^k}` and re-taking modes — same `O(log m)`, same full field, no win. It is **not** a
new efficient operator, and (consistent with note 55's "three modes are redundant for
storage") shipping a `modes_ladder` method would only repackage `t↦t^m`. Nothing added to
`draft/`.

## (3) The real finding: compression XOR orientation

Why the ladder compresses for `A_0` but not for `A_1,A_2` — the `σ`-eigenstructure
(`σ = Gal(F_{p^k}/F_{p^{k/3}})`, order 3):

| mode | `σ`-behaviour | field | role |
|---|---|---|---|
| `A_0 = S` (trace) | **invariant** (`σA_0=A_0`) | `F_{p^{k/3}}` (compressed) | the XTR trace |
| `A_1` | eigenvector `σA_1=η·A_1` | full `F_{p^k}` | orientation |
| `A_2` | eigenvector `σA_2=η²·A_2` | full `F_{p^k}` | orientation |

The native `[m]` dynamic is **one recurrence across all three `σ`-eigencomponents**, but
only the **invariant** component (the trace) lands in the small field `F_{p^{k/3}}`. The
**orientation is exactly the `σ`-non-invariant eigencomponent**, so carrying it costs the
full `F_{p^k}`. Hence:

> **Compression and orientation are complementary.** You get a cheap, compressed `[m]`
> dynamic on the `σ`-invariant part (the trace, in `F_{p^{k/3}}`) **or** the full
> orientation (in `F_{p^k}`), never both cheaply. The information "lost" in the trace
> compression is precisely the `σ`-eigencomponent, recoverable only at full-field cost.

## MO reading — what the forum told us

Candidate 1 was the trace quotient as a near-faithful shared space (the modes retain the
orbit orientation), probed with the native origin operation `[m]`. The forum answered
precisely:

- the native `[m]` dynamic **is** cheap and closed on this space (one shared recurrence);
- the **lossy** part of the projection (orientation) is a single, named object — the
  `σ`-eigencomponent — and it is the exact obstruction to compression;
- there is **no missing locus for the index**: recovering `a` from the modes = recovering
  it from `t` = the discrete log (`t=(ΣA_j)/3`).

So candidate 1 closes: a clean structural characterization (compression XOR orientation
via the `σ`-grading), not a new operator and not a crack. It sharpens note 55 from the
dynamical side and tells the additive-structure inquiry where to aim — the `σ`-eigen /
Gauss-sum layer, not the recurrence (which is already fully understood).

## Reproducible code

[56_code/mode_ladder.py](56_code/mode_ladder.py) — the shared recurrence on all three
modes (every `m`, several `P`), the inverse-Fourier repackaging `t=(A_0+A_1+A_2)/3`, and
the `σ`-eigenstructure (`A_0` invariant in `F_{p^{k/3}}`, `A_1/A_2` eigenvectors in
`F_{p^k}`).

> **End-note (advisor — the clean algebraic form + three corrections to the closing
> pointer).**
>
> **The operator is a `Z/3` convolution.** Writing `A(t)=(A_0,A_1,A_2)` and the scaled
> cyclic convolution `(a⋆b)_j=⅓Σ_i a_i b_{j−i}`, the DFT sends pointwise product to
> convolution: **`A(tu)=A(t)⋆A(u)`** (verified, full triple, 169 pairs), so
> `A(t^m)=A(t)^{⋆m}` (binary-exp from `A(1)=(3,0,0)`, verified all `m`). Note 55's
> `trace_of_sum` is exactly the **`j=0` slice** `(A(t)⋆A(u))_0`. This is the clean form of
> the "same recurrence, three seeds" finding above (`B(2)=B(1)⋆B(1)`); one companion-matrix
> exponentiation over `F_{p^{k/3}}` advances all three. Net: **orientation is initial data,
> and its evolution is linear over the trace field** — the same compression-XOR-orientation
> conclusion.
>
> **Corrections to "aim at the σ-eigen / Gauss-sum layer":**
> 1. **The Gauss-period connection is `ℓ`-adic (the *index* field `F_ℓ`), not the `p`-adic
>    sextic of note 25.** `A_j(ζ_ℓ^a)=Σ_r η^{−jr}ζ_ℓ^{a h^r}` (`h=p^{k/3} mod ℓ`) is a
>    weighted Gaussian period of an additive character of **`F_ℓ`** over the orbit
>    `⟨h⟩⊂F_ℓ^×`; a Gross–Koblitz evaluation here is **`ℓ`-adic**. Note 25's sextic Jacobi
>    sum is over **`F_p`**, describes the fixed Frobenius `a_p=π+π̄`, and cannot determine
>    these pointwise modes. Conflating `F_p` and `F_ℓ` overstates the link — and the period
>    **retains `a`**, so it is no index shortcut.
> 2. **`γ` (Euler–Mascheroni) has no role in the finite mode law** — it enters only an
>    archimedean `Γ′(1)/Γ(1)=−γ` when differentiating an `L`-gamma-factor, which note 46's
>    Weyl sums do not select; Morita `Γ_p`'s log-derivative is a separate `p`-adic object.
> 3. **The Abel/Schröder/Kneser route answers a different question.** `a↦ζ_ℓ^a` is an
>    isomorphism *between two groups*, not a self-map, so it has no intrinsic iterate;
>    Frobenius *is* a self-map on `μ_ℓ`, but the index law `L(t^p)=pL(t)`, `L(tu)=L(t)+L(u)`,
>    `L(ζ_ℓ)=1` uniquely *specifies* the dlog without giving an algorithm (Teichmüller
>    doesn't help — the `p`-adic log vanishes on prime-to-`p` roots). And the mode
>    recurrence needs **no division by `1−t^j`**, so it has none of Schröder linearisation's
>    resonance structure; note 07's tower is a separate motif.
