# The symplectic navigator: the two coordinate systems joined

> **Built + verified** (toy `p=13`, `#E=7`, `k=2`; `27_code/navigator.py`). Adds
> `draft/symplectic.py` (`TorsionNavigator`) + `ExtensionCurve.weil_pairing`. Realises
> the "navigation across the construction" of note 26: one object carrying a point's
> field-side frame *and* its symplectic/dual coordinate.

## What was added

- **`ExtensionCurve.weil_pairing(P,Q,m)`** — the Weil pairing as the antisymmetrised
  Tate pairing `t(P,Q)/t(Q,P)`: bilinear, **alternating** (`e(P,P)=1`), non-degenerate
  (`e(P,Q)=1 ⟺ P,Q dependent`). The symplectic form on `E[ℓ]`.
- **`draft.TorsionNavigator`** — a symplectic basis `{G, R}` of `E[ℓ]` (`G` generates the
  Lagrangian `E(F_p)`, `R` a certified complement over `F_{p^k}`, `k=ord_ℓ(p)`), with the
  Weil pairing as the dual.

## A point's two faces

For `P = [a]G + [b]R ∈ E[ℓ]`:

| face | what | how | cost |
|---|---|---|---|
| **symplectic / dual** | `(a,b)` | `e(P,R)=ζ^a`, `e(P,G)=ζ^{-b}` (`ζ=e(G,R)`) | **decode = dlog** (toy table / MOV at scale) |
| **field-side** | the Eisenstein-CF `frame` (its `P¹(Z[ω])` address) | lower the Lagrangian point to `E(F_p)`, `Frame.from_xy` | **dlog-free** |

The field face exists only for the Lagrangian `E(F_p)` (base-field points); a point with
`b≠0` lives over `F_{p^k}`. The symplectic face exists for all of `E[ℓ]`. So the navigator
holds, in one object, exactly the two decoupled faces of notes 14–19: the field frame
(navigable, dlog-free) and the pairing/scalar coordinate (the dlog, opaque at scale).

## Dlog-free navigation (verified)

All of these use only the pairing — no scalar:

- **`independent(P,Q)`** — `e(P,Q)≠1`: `{P,Q}` spans `E[ℓ]`;
- **`in_lagrangian(P)`** — `e(P,G)=1`: `P ∈ E(F_p)` (`b`-coordinate zero);
- **`dependent(P,Q)`** — `e(P,Q)=1`: one is a multiple of the other;
- **finding a complement / an independent point** — sample torsion points and certify
  with the pairing (the demo finds a complement to `[4]G` blindly).

So the navigator **fills the "span gap" blindly** — it builds a symplectic basis and
certifies independence/relations with no dlog. What it cannot do blindly is fill a
*specific scalar* position: `point(a,b)` encodes when you already hold `(a,b)`, but
recovering `(a,b)` from a given point is `coords`, which is the dlog (toy table here; MOV
at scale, note 19). **Navigation = certify + structure + encode, blindly; decode = dlog.**

## Reproducible code

[`27_code/navigator.py`](27_code/navigator.py) — encode/decode bijection `E[ℓ]↔F_ℓ²\{0}`,
the dlog-free structural tests, the two faces of a Lagrangian point, and blind
gap-filling (find an independent complement). All assert.

## Scope

Toy scale (`k=ord_ℓ(p)` large for ordinary `j=0`, so this is MOV-cost —
[[polylog-ceiling-invariant]]). The `coords` decode is the only dlog-bound step; every
structural method is dlog-free and runs at size given the pairing. The at-size target is
`BN254`/`BLS12_381` (`family.py`, `k=12`), where the pairing — and hence the whole
dlog-free navigation layer — is computable.
