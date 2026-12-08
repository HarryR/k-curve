# Coordinate field-maps: the projection carries exactly the CM-unit action

> **Verified** (per-curve, `#E = 65287`; harness `experiments/projection_ops.py`,
> `build_maps`/`map_report`/`map_grind`). Continues
> [16_scalar-vs-projection-ops.md](16_scalar-vs-projection-ops.md): instead of curve
> group-ops, sweep the *field-maps* on the coordinates.

## The family

`M : (x, y) ↦ (u·x^s, v·y^t)` — multiply each coordinate by a field constant and raise
to a power. Not generally curve-preserving (most are off-curve), but a deterministic map
on the projection channels `s_x, s_y, content c, slope d`. Multipliers `u, v` range over
the **units** `μ₆ = {±1, ±β, ±β²}` (β = ω mod π) and **non-units** `{2, 3}`; exponents
`s, t` over `{1, −1 (inversion), 2, 3}`.

## Result (exact-fit + structured-corpus GBT, both)

| map class | touched channel | law? | character-level trace? |
|---|---|---|---|
| unit × exponent 1 (`βx`, `−x`, `β²x`, …) | `s_x`/`s_y` | **affine** (× the unit's `scalar_ev` image) | yes (linear) |
| untouched coordinate | — | identity | trivial pass-through |
| non-unit multiplier (`2x`, `3x`) | `s_x` | **none** | **none** |
| inversion (`1/x`) | `s_x` | **none** | **none** |
| powmod (`x²`, `x³`) | `s_x` | **none** | **none** |

And when **both** coordinates are non-trivially transformed (`(2x,2y)`, `(1/x,1/y)`,
`(x²,y²)`), the GBT grind returns **`none`** — the output projection is fully decoupled
from the input's, across the entire structured binary corpus.

Two refinements over note 16:
- **content `c` is affine iff *both* coordinates are unit-scaled** (`(β²x, β²y)` → `c` is
  a law), since the gcd/content then carries the unit; scaling one coordinate leaves `c`
  scrambled.
- the unit action is precisely `μ₆` on each coordinate: `s_x ↦ scalar_ev(u)·s_x` with
  `scalar_ev{±1,±β,±β²} = {±1,±λ,±λ²} = μ₆(F_ℓ)`.

## Reading it

The projection `x ↦ scalar_ev(lift(x))` is **equivariant only for multiplication by a
unit of `Z[ω]`** — because unit-multiplication is the one operation that is carry-free on
the lift (`lift(u·x) = û·lift(x)`). Non-unit multiplication, inversion, and powmod all
pass through the non-ring-homomorphism `lift` and are destroyed: the touched channel
becomes independent of the input even at the `χ_m` / `S₃` / tree / power-depth level.
So the exhaustive coordinate-map sweep gives the same boundary as the group-op sweep:
**the scalar-field projection sees the CM-unit (automorphism) action `μ₆ = ⟨[ω], −1⟩` and
nothing else.**

## Two-input mixes, and the scalar-power control

Extending the sweep closes the two remaining shapes:

- **Two-input / cross-coordinate maps** — `(x_P·x_Q, y_P·y_Q)`, `(x_P/x_Q, y_P/y_Q)`,
  `(x_P+x_Q, y_P+y_Q)`, `(x_P·x_Q, y_P)` — the GBT grind over the full 2-point corpus
  (both points' atoms + cross-input equalities) returns **`none`**. The only predictable
  bits are trivial pass-throughs (a channel that *equals* an untouched input coordinate,
  e.g. `(x_Q, y_P)`). Mixing two points' coordinates multiplicatively, additively, or by
  quotient carries nothing through the projection.
- **Scalar power-map positive control** `k ↦ k^e` — this **does** couple
  (`χ_m(k^e) = e·χ_m(k)`): `k²` on `χ_3`, `k³`/`k⁻¹` on `χ_2`. Crucial as a control: the
  same corpus and shuffle test that find *nothing* for every point-coordinate transform
  **do** recover the multiplicative structure of a genuine scalar power-map. So the
  point-projection nulls are **true negatives**, not a blind detector.

The boundary holds under every shape tried: single-coordinate (units / non-units /
inversion / powmod), two-coordinate mixes, and two-point mixes.

## Reproducible example

```python
import sympy
from sympy.ntheory.residue_ntheory import sqrt_mod
from draft import Curve

E = Curve.j0(65539, 11)                        # #E = 65287 prime
p, ell, sev = E.p, E.order, E.scalar_ev
beta = E.beta % p
units = [1, p - 1, beta, beta * beta % p, (p - beta) % p, (p - beta * beta) % p]

def sx(P):
    return sev(E.lift(P[0]))

gx = next(x for x in range(1, p) if pow((x**3 + E.b) % p, (p - 1)//2, p) == 1)
G = (gx, sqrt_mod((gx**3 + E.b) % p, p))
pts = [E.mul(k, G) for k in range(1, 120)]

# unit x-scaling acts as a FIXED multiplier (the mu6 action): s_x -> scalar_ev(u)*s_x
for u in units:
    cu = sev(E.lift(u))
    assert all(sx((u * P[0] % p, P[1])) == cu * sx(P) % ell for P in pts)

# a non-unit (x -> 2x) admits NO fixed multiplier: many distinct s_x'/s_x ratios
ratios = {sx((2 * P[0] % p, P[1])) * pow(sx(P), -1, ell) % ell for P in pts if sx(P)}
assert len(ratios) > 1
print("units act linearly on the projection; non-units do not")
```

## Scope

`ℓ = #E` prime, `λ` exists. Both the exact `F_ℓ` fit and the structured-corpus GBT agree,
and the scalar power-map control confirms the detector is live. Every map shape built on
**this lift** (`ξ = minimal-norm representative mod π`) gives the same `μ₆` boundary — which
is forced: `ξ` is a ring hom only on `Z[ω]* = μ₆` (finite), so no lift-based feature can
carry more. The open frontier is therefore a *different lift* — a target ring with a
larger unit group (e.g. `Z[ζ₁₂]`, whose units have rank 1: the Pell unit `ε = 2+√3`),
where a hyperbolic unit action might survive the projection. See the torus thread
(notes 02–08).

**End-note (resolved, note 20).** The "might survive" hypothesis is **false**: no
faithful lift carries an infinite-order unit. An `H`-equivariant section exists iff
`H → F_p^×` is injective, so the maximal admissible group is a finite torsion subgroup
(`μ₆` here, `μ₁₂` in `Z[ζ₁₂]`); the Pell unit `ε` is excluded by an orbit-length
mismatch. See [20_equivariant-lift-theorem.md](20_equivariant-lift-theorem.md).
