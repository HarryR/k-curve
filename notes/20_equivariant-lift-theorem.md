# The equivariant-lift theorem: no infinite-order unit admits a faithful section

> **Resolved** (pure math, confirmed with an expert). Closes the "other lifts"
> question raised in notes 17–18: there is no Pell/hyperbolic lift. Supersedes the
> speculative "a hyperbolic unit action might survive" remarks there.

## Setup

`O` = ring of integers of a CM (or imaginary-quadratic) field; `𝔭` a degree-one prime,
`O/𝔭 ≅ F_p`. A **section** (a faithful lift) is a map `s : F_p → O` with
`s(x) ≡ x (mod 𝔭)`. For `H ≤ O^*`, call `s` **`H`-equivariant** if
`s(h̄·x) = h·s(x)` for all `h ∈ H, x ∈ F_p` (`h̄` = reduction of `h`).

## Theorem

$$\textbf{An } H\textbf{-equivariant section exists} \iff \text{the reduction } H \to \mathbb F_p^\times \text{ is injective.}$$

**Necessity.** Evaluate equivariance at `x = 1`: `s(1) ≡ 1 (mod 𝔭)`, so `s(1) ≠ 0`.
For any `h` in the reduction kernel (`h̄ = 1`), `s(1) = s(h̄·1) = h·s(1)`, i.e.
`(h−1)·s(1) = 0`; `O` is a domain and `s(1) ≠ 0`, so `h = 1`. The kernel is trivial.

**Sufficiency.** If `H → F_p^×` is injective the `H`-action on `F_p^×` is free. Pick one
residue `x` per orbit, any lift `a_x`, and set `s(h̄·x) = h·a_x` (well-defined by
freeness); `s(0) = 0`.

**Corollary (infinite-order units).** If `ε` has infinite order, let `m = ord(ε̄)` in
`F_p^×`. Then `s(1) = s(ε̄^m·1) = ε^m·s(1)` forces `ε^m = 1` — impossible. The deep
reason is an **orbit-length mismatch**: every residue orbit in `F_p^×` is finite, while
`ε` gives every nonzero element of `O` an infinite orbit. (This does *not* single out a
real torus as a target — periodic points can live on one, but the obstruction is purely
the orbit-length count.)

## Consequences for the lifts we use

- **`Z[ω]`** (`O^* = μ₆`, all torsion): for `p ≡ 1 mod 3`, `p > 3`, the six units reduce
  to six distinct elements, so `μ₆` is admissible and maximal. This is exactly the
  equivariance measured in notes 15–18.
- **`Z[ζ₁₂]`** (`O^* = μ₁₂ × ⟨ε⟩`, `ε = 2+√3`): at a degree-one prime with `p ∤ 12` the
  twelve roots of unity stay distinct, so `μ₁₂` is the maximal admissible subgroup — and
  the rank-1 part `⟨ε⟩` is **excluded** by the corollary. So lifting into the bigger CM
  ring buys `μ₆ → μ₁₂` and **nothing hyperbolic**: there is no faithful Pell lift.
- **Caveat on "minimal-norm."** Roots of unity act by Minkowski isometries, so when the
  reduction is injective one can pick a shortest lift per orbit and transport it
  equivariantly; an arbitrary shortest-lift tie-break need not be equivariant. (Our
  `Eis.round_div` lift is `μ₆`-equivariant in practice — verified in note 17.)

So the maximal group acting on any faithful discrete lift is a **finite torsion**
subgroup. The Pell unit only ever appears as *dynamics* (toral automorphism, note 03),
never as a navigation step on a lift — which is why the whole projection sweep caps at
the CM-unit action.

## Reproducible example

```python
import sympy
from draft import Curve

# (1) the obstruction witness: eps = 2 + sqrt3 in Z[sqrt3], infinite order.
def mul(u, v):
    a, b = u; c, d = v; return (a * c + 3 * b * d, a * d + b * c)
def power(u, e):
    r = (1, 0)
    while e:
        if e & 1: r = mul(r, u)
        u = mul(u, u); e >>= 1
    return r
for p in (13, 37, 61):                         # p with 3 a QR
    rt = sympy.sqrt_mod(3, p); epsbar = (2 + rt) % p
    m, x = 1, (2 + rt) % p
    while x != 1: x = x * epsbar % p; m += 1    # ord(eps-bar) in F_p^*  (finite)
    assert power((2, 1), m) != (1, 0)           # but eps^m != 1 in Z[sqrt3]
# => s(1) = eps^m s(1) with eps^m != 1 is impossible: no eps-equivariant section.

# (2) the positive side: mu6 reduces injectively in Z[omega] (p = 1 mod 3, p > 3)
E = Curve.j0(65539, 11); p, beta = E.p, E.beta % E.p
units = {1 % p, p - 1, beta, beta * beta % p, (p - beta) % p, (p - beta * beta) % p}
assert len(units) == 6                          # injective -> mu6 admissible (maximal)
print("no infinite-order-unit section; mu6 injective and maximal in Z[omega]")
```

## Scope

Pure ring theory — curve-independent. It settles the "other lifts" frontier: no lift
(into any CM ring, any fundamental domain) carries an infinite-order unit faithfully.
Combined with note 19 (the pairing crossing arrow is DLP-opaque), both routes past the
CM-unit action `μ₆` are now closed. The live remaining thread is the torus **dynamics**
(`fix_order`, Lefschetz, the tower of cycles; notes 06–08), which is periodic-orbit
structure, not a lift.
