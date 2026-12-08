# The Gaussian frame: a canonical CF frame for the `Q(i)` crossing direction

> **Built + verified** (census + `toy(79,3)`; [53_code/gauss_frame.py](53_code/gauss_frame.py)).
> New code: `draft/gauss.py` (`Zi`, `GaussFrame`, `address`), and `Z12.gauss_coords` /
> `Z12.gauss_frame` in `torus.py`. Realizes the one navigable-but-unbuilt subfield from
> note [52](52_missing-half-is-galois-degeneracy.md): `Q(i)`. The `Q(i)` counterpart of
> `eisenstein.py`/`eis_canon.py`/`frame.py` (`Z[ω]`).

## Why it exists

Note 52 split the torus `Z[ζ₁₂]` by `Gal=(Z/2)²` into three quadratic subfields:
`Q(ω)` (CM, `μ₆`, has `frame.py`), `Q(√3)` (the Pell unit `ε=2+√3`, **infinite** order →
no frame, notes 20/50), and `Q(i)` (the `i`-direction / crossing / quartic twist, notes
28/29). The earlier "the torus is frame-blocked" was **only** the `Q(√3)`/Pell
obstruction; `Q(i)=Z[i]` is norm-Euclidean with **finite** units `μ₄`, so by the lift
theorem (note 20) it admits a faithful canonical frame. This note builds it.

## The frame (`draft/gauss.py`)

`Z[i]` is the clean Euclidean case: norm `a²+b²`, units `μ₄={1,i,−1,−i}`, Voronoi cell =
the unit **square** (round each coordinate). The canonical **prefix-closed** address
**ports the `eis_canon` reversal trick verbatim**, with `μ₄` and the square in place of
`μ₆` and the hexagon — a word is canonical iff `ρ_k=q_{k−1}/q_k` lies in the half-open
square for all `k≥1`; edge ties keep the remainder with `cross>0` (`μ₄`-invariant),
corner ties (`N(a₁)=2`) are decided at `k=1` by `A1_SMALL`. Verified over the census
`|coord|≤6` (28 224 slopes):

- **round-trip**: `fold(address(v))` recovers the slope up to a unit;
- **prefix-closure**: all 69 216 prefixes of canonical words are canonical (it is a
  genuine rooted tree, not merely suffix-closed);
- norm-Euclidean bound `N(rem) ≤ N(o)/2`; depth `Θ(log N)`, worst case the `1+i` digit
  (the golden-ratio analogue; depth `≈0.44·log₂N`).

`GaussFrame` is the faithful datum (mirroring `Frame`): canonical **direction word** of
the primitive slope + **content** (the `Z[i]`-gcd, a Gaussian integer up to `μ₄`), with
`content · primitive` recovering `(p,q)` up to a unit.

## The torus wiring (`Z12.gauss_coords` / `gauss_frame`)

The key identity is exact and integral: since `ζ²=1+iζ` and `ζ³=i`,

```
Z[ζ₁₂] = Z[i]·1 ⊕ Z[i]·ζ,   U = g₀ + g₁·ζ   with   g₀=(c₀+c₂)+c₃i,  g₁=c₁+c₂i.
```

So every torus element has a Gaussian slope `(g₀:g₁) ∈ P¹(Z[i])` and a Gaussian frame.
Verified exact on 500 random `Z12`. The named moves of note 52:

| move | `gauss_coords (g₀,g₁)` | slope | word depth |
|---|---|---|---|
| `1` | `(1, 0)` | `∞` | 0 (Gaussian scalar) |
| `i` | `(i, 0)` | `∞` | 0 (Gaussian scalar) |
| `ζ` | `(0, 1)` | `0` | 1 (module generator) |
| `ω` | `(0, i)` | `0` | 1 (`ω=iζ`) |
| `π=−7+3ω` | `(−7, 3i)` | primitive | 2 |
| `iπ` | `(−7i, −3)` | primitive | 2, `N=p²` |

Two things fall out:

- **`i` is a Gaussian scalar** (slope `∞`, depth 0) — the `Q(i)` frame sees the crossing
  generator as a pure content, consistent with `i∈Z[i]`.
- **The `i`-crossing is the `μ₄` rotation on Gaussian coordinates**: `iπ`'s coords
  `(−7i,−3)` are exactly `i·(−7,3i)` = `i·(π's coords)` (verified). So the quartic-twist
  move `iπ` (note 29) is, in this frame, a clean `μ₄` turn of `π`'s Gaussian slope — the
  archimedean/`Q(i)` picture of note 52 made into a concrete coordinate action.

## Scope (honest)

This frames the `Q(i)`/crossing **direction** of a torus move dlog-free — a faithful,
`O(log N)` coordinate on `P¹(Z[i])`. It does **not** realize the point-level `G₁↔G₂`
crossing, which stays ECDLP-grade (notes 29, 32): having a Gaussian coordinate for a
move is not having the map between the two `E`-blocks. It is the `Q(i)` analogue of what
`frame.py` gives for `Q(ω)` — navigation of the direction, not extraction of the scalar.

**Follow-on (next):** the surface-side wire — frame `E×E` pairs under `J=[i]`
(`J(P,Q)=(−Q,P)`), the Weil-restriction surface of note 29, via a lift of pair-
coordinates into `Z[i]`-slopes.

## Reproducible code

[53_code/gauss_frame.py](53_code/gauss_frame.py) — the census (round-trip + prefix-
closure), the exact `Z[ζ₁₂]→Z[i]` coordinates, and the torus moves with `i` acting as
the `μ₄` rotation.

> **End-note (expert correction — the "finite-unit ⇒ frame" claim).** The motivation
> above (and the earlier scan) leaned on "`Q(i)` is Euclidean so framable, `Q(√3)`/Pell
> is not." That conflates **three separate properties**:
>
> 1. **norm-Euclidean** — a fixed rounding division with `|N(rem)|<1`. `Z[√3]` **has**
>    this (`x+y√3`, round both; `|u²−3v²|≤¾<1`) *and* has the infinite unit `2+√3`. So a
>    plain Euclidean word-plus-terminal-scalar frame exists over `Z[√3]` too; Pell
>    powering is itself efficient (repeated squaring).
> 2. **finite units** — what lets you pick a *canonical* associate (the prefix-closed
>    `μ₄`/`μ₆` tree of `eis_canon`); an infinite unit orbit has no canonical choice.
> 3. **equivariant lift / faithful discrete section** of a finite residue field — this
>    needs the unit subgroup to **inject into the residue multiplicative group** (note
>    20), which an infinite-order unit cannot.
>
> So "`Q(√3)` admits no frame" was wrong; the correct statement is that the Pell
> direction admits no **equivariant lift / canonical tree** (properties 2–3), not that it
> fails Euclidean division (1). The `Z[i]` and `Z[ω]` frames here use all three; the
> "every dlog-free op lives on a norm-Euclidean subfield" slogan is **not** a theorem and
> is withdrawn. Relatedly (note 51's end-note): the dlog is **index extraction**, not a
> missing character.
