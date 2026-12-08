# The frame reaches the Kummer level, not the squaring: no crossing observable

> **Verified** (toy `p=13, 103`; `33_code/a2_law.py`). Sharpens note 32's boundary with
> a reviewer's falsifiable criterion: tests whether any frame/torus observable could be
> the pairing-trace of an additive `G₁→G₂` crossing. Verdict: **no** — the frame reaches
> the `{±1}` (Kummer) level but not the squaring `a↦a²` the crossing needs.

## The criterion (reviewer)

An additive crossing `c: G₁→G₂` has a forced signature on its pairing observable
`q(P) = e(P, c(P)) ∈ μ_ℓ`:

```
q([a]P) = e([a]P, [a]c(P)) = e(P, c(P))^{a²} = q(P)^{a²}.
```

So `q` scales with **degree 2 under elliptic `[a]`**. This is *necessary*, and on a
cyclic prime-order `G₁` it is *sufficient for existence*: any `q: G₁→μ_ℓ` with
`q([a]P)=q(P)^{a²}` and `q(G)≠1` defines a nonzero additive crossing (solve `e(P,Y)=q(P)`
uniquely). A fixed pairing target `h_ζ` failed by being **degree 0** (indeed bilinearity
forces `h_ζ([a]G)=[a⁻¹]R`, inverse scaling). A necessary parity signature is **evenness**
`f(−P)=f(P)`, since `a²=(−a)²`.

Crucially: the frame's content/determinant has the degree-2 law under **lattice scaling
`v↦av`** (by construction `v=s·p`, so `N(s)↦a²N(s)`) — but that is a *different operation*
from elliptic `[a]P`. The toy tests which law survives the elliptic action.

## The experiment and verdict

For `f` an `F_ℓ`-valued frame observable, the crossing law is `f([a]G)=a²·f(G)`.
Tested on all frame/torus observables of `G₁` points (`p=103, ℓ=97`):

| observable | even `f(−P)=f(P)` | `a²`-law `f=a²f(G)` | affine in `a²` |
|---|---|---|---|
| `s_x = scalar_ev(lift x)` | **yes** | no | no |
| `Nnorm = N(content s)` | **yes** | no | no |
| `content = scalar_ev(s)` | no | no | no |
| `s_y`, `slope` | no | no | no |

- `s_x` and `Nnorm` **pass the parity signature** — invariant under `P↦−P`, i.e. the
  `[−1]` CM unit (note 15's `s_x(−P)=s_x(P)`). They descend to the **Kummer line
  `G₁/{±1}`**.
- **No observable has the `a²`-law**, nor is any even affine in `a²`; the `a²`-dependence
  of the even ones is scrambled. (At tiny `ℓ` a 2-parameter affine fit can pass
  spuriously — trust `ℓ≈97`.)
- Torus markings of `G₁` points reduce to the frame (`F_p` coords, zero `i`-component), so
  they give nothing new.

## What it means — the Kummer/squaring gap

Evenness is descent to `{±1}`; the crossing's `a²`-law is descent to the **squaring
`a↦a²`**, which is strictly more (a `μ₂`-cover *plus* the quadratic character). The frame
reaches `±1` — the content / x-coordinate parity, the Kummer line — and **stops there**.
The group law scrambles everything beyond `±1` (note 16), so no frame observable carries
the degree-2-under-`[a]` law. Hence:

> **The frame and torus do not supply an additive `G₁→G₂` crossing.** The `v↦av`
> degree-2 structure of the frame content lives on *lattice scaling*; under elliptic
> `[a]P` only the `±1` parity survives, never the full `a²`.

This tightens note 32: the crossing is not merely "not canonical / not proven
ECDLP-equivalent" — the natural frame/torus observables provably lack even the *necessary*
`a²` signature, so they are ruled out as candidate crossings. Whether *any* efficiently
computable `q: G₁→μ_ℓ` with the `a²`-law exists (the inter-group-homomorphism question)
remains open, but the frame/torus candidates are now closed.

## Reproducible code

[`33_code/a2_law.py`](33_code/a2_law.py) — enumerates `G₁`, tests each frame observable
for evenness, the pure `a²`-law, and affine-in-`a²` under elliptic `[a]`; asserts `s_x`
even, `content` not even, and no pure `a²`-law.

## Scope

Toy (enumerated `G₁`, no efficiency claim — the reviewer's reference calculation disabled
the navigator's dlog decoder). The parity (`±1`/Kummer) survival is robust; the `a²`-law
absence is clean at `ℓ=97`. The one firm consequence: among frame/torus observables, the
degree-2-under-`[a]` crossing signature does not occur.
