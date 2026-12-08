# SafeCurves ↔ `draft/`: which criterion each structure touches

> **Synthesis** (profile computed in [58_code/safecurves_map.py](58_code/safecurves_map.py)).
> A defensive audit relating the package to the SafeCurves criteria
> ([safecurves.cr.yp.to](https://safecurves.cr.yp.to/)), pulling the concrete argument for
> each from the notes. The headline: **SafeCurves' two ECDLP-*structural* criteria —
> `disc` and `transfer` — are exactly the two dials this whole corpus lives on**, and our
> results say those forbidden structures buy *features*, not breaks.

## The map

SafeCurves has eight criteria: four about ECDLP hardness (`rho`, `transfer`, `disc`,
`rigid`) and four implementation-side (`ladder`, `twist`, `complete`, `ind`).

| criterion | what it tests | `draft/` structure that touches it | notes | for our `j=0` curves |
|---|---|---|---|---|
| **`rho`** | large prime subgroup; Pollard-ρ ≥ 2¹⁰⁰ | we use prime order `ℓ=#E`; the `μ₆` automorphism gives the standard `√\|Aut\|=√6` ρ-speedup | 09, 15 | **pass** (prime order); `μ₆` is a known ≈2.45× constant, not an exponent change |
| **`transfer`** | no additive (`#E≠p`) or multiplicative (MOV: large embedding degree) transfer | **our entire pairing/`G_T` layer *is* the MOV transfer**: `e(P,Q)∈μ_ℓ⊂F_{p^k}`, computable iff `k` small; CMTrace/XTR live in `F_{p^k}` | 19, 26–27, 31, 34, 51 | **pairing curves fail** (`k=12`, by design); **secp256k1 passes** (`k` huge) |
| **`disc`** | CM field discriminant `\|D\|>2¹⁰⁰` | **every curve here is `D=−3`** (`j=0`), the smallest; this *is* the source of `μ₆`, GLV, the frame, the torus `Z[ζ₁₂]`, the CM-orbit trace | 04, 11, 20, 30, 35, 45, 52 | **all fail `disc`** — the structure we study is exactly what `disc` excludes |
| **`rigid`** | fully explained generation, no manipulation entropy | base-point provenance: the halving/decomposition audit; the smallest-abscissa / canonical-CF frame is a *rigid* generator rule | 04, 12 | our frame gives a **rigid** base-point rule; the SEC 2 Koblitz base points *fail* `rigid` (opaque constant) |
| **`ladder`** | Montgomery single-coord constant-time ladder | the `x`-line Kummer `E/⟨−1⟩` and the `⟨ω⟩` `y`-line single-coordinate arithmetic (the `F_k` / Lattès maps) | 36, 37 | short-Weierstrass `j=0` has single-coord maps but not the clean Montgomery form (secp256k1 fails) |
| **`twist`** | quadratic twist also strong | the **six sextic twists** and their orders; the quadratic twist `E'` (order `p+1+a_p`) and its Weil restriction | 25, 29, 47 | computable from `Curve.twists()`; the sextic family must be checked twist-by-twist |
| **`complete`** | complete addition formulas | implementation-side; our structure is the characteristic-0 lattice, not the field addition law | — | orthogonal to our structure |
| **`ind`** | indistinguishable point encoding (Elligator) | the frame/`μ₆`-DFT is a canonical point *encoding*, tangential to the Elligator map | 48 | tangential |

## The synthesis: `disc` and `transfer` are our two dials

Everything this package can do reduces to turning two knobs that SafeCurves pins shut:

- **the `disc` dial — the CM discriminant.** `D=−3` is the *entire* reason the toolkit exists: it gives the finite unit group `μ₆` (note 20), the GLV endomorphism (11), the norm-Euclidean `Z[ω]` frame (04), the cyclotomic torus `Z[ζ₁₂]` (52), and the CM-orbit trace (35). SafeCurves' `disc` criterion forbids exactly this, on conservative grounds ("the extra endomorphism makes the analysis delicate"), **with no known attack**.
- **the `transfer` dial — the embedding degree `k`.** Small `k` is what makes the pairing, `G_T`, and the XTR trace *computable at all* (notes 26–27, 34, 51); it is also precisely what the MOV/`transfer` criterion forbids. BN254/BLS12 (`k=12`) fail `transfer` by design — pairing-friendliness *is* a controlled `transfer` failure, which is why those curves are used for pairings, not for raw ECDLP.

So the corpus is, read through this lens, a **detailed map of what the two SafeCurves-forbidden structures actually buy** — and the consistent verdict across every note is that they buy **navigation and efficiency, not a discrete-log break**:

- the coordinate projection and pairing are dlog-opaque in every efficiently-computable character (15–19, 51, 56, 57);
- the small-disc CM image is an **abelian Cartan**, never the Full `GL₂` of a generic curve (note 30) — the extra structure is *constraining*, and it's why the projection only ever sees `μ₆`;
- `Cl(Z[ω])=1`, so there is no horizontal-isogeny handle either (note 45).

That is mild empirical support that `disc` is a **conservative-margin** exclusion rather than an attack-driven one: the small-disc endomorphism gives you GLV speed and a rich coordinate geometry, and leaves ECDLP exactly where it was.

## `rigid`, and the honest boundary

The one criterion where "structure could hide an advantage" genuinely lives is `rigid`,
and that is the base-point provenance thread: a curve that passes `rho/transfer/disc`
but has undocumented generation (the SEC 2 Koblitz base points) fails `rigid`, and that
is a *transparency* gap, not a mathematical one. `draft/`'s contribution on the positive
side is that the **frame supplies a rigid generator rule** (smallest-abscissa, or
canonical-CF-first) with no free entropy to manipulate.

Net: relating the package to SafeCurves, the two structural criteria that matter for us
are `disc` (which we always fail, and which gives us everything) and `transfer` (the
embedding-degree dial separating pairing-friendly from dlog curves). The remaining
criteria are a constant-factor (`rho`), a provenance question (`rigid`), or
implementation-side (`ladder/twist/complete/ind`). The defensive reading is clean: this
corpus is a worked account of *why* SafeCurves forbids small `disc` and small `transfer`
— and evidence that the forbidden structures are features under a conservative margin,
not latent breaks.

## Reproducible code

[58_code/safecurves_map.py](58_code/safecurves_map.py) — `safecurves_profile(E)` computes
the structural quantities from `draft/` (prime order, `μ₆` ρ-speedup, anomalous check,
embedding degree, `D=−3`, the six twist orders) and prints the two-dial summary.
