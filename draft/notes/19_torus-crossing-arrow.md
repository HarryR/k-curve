# The torus crossing arrow: the scalar is deposited as an exponent in μ_ℓ

> **Verified** (character-orthogonality, any `ℓ | q−1`). Synthesises notes 15–18 via
> the torus (notes 02–08): *why* every blind distinguisher hunt is null, provably.

## Two maps can relate the point side and the scalar side

1. **The coordinate projection** `x ↦ scalar_ev(lift(x))` — studied exhaustively in
   notes 15–18. It is a ring hom only on `Z[ω]* = μ₆`, so it carries **only the CM-unit
   (automorphism) action** and nothing of the scalar. Lift-intrinsic; no feature escapes
   it.
2. **The Weil / Tate pairing** — note 03's "one arrow that crosses" (MOV/Frey–Rück), and
   the reason the torus `Fix(π) = E × E` was where the two sides unified. It is
   dlog-free to compute (Miller), and it genuinely crosses: for a fixed second-eigenspace
   generator `G₂`,
   $$e([a]G,\ G₂) \;=\; e(G,G₂)^{a} \;=\; \zeta^{a}\in\mu_\ell .$$

So the pairing *does* carry the full scalar — but **as an exponent of a root of unity**.

## Why that is opaque to the whole destructor corpus

Let `ζ` be a primitive `ℓ`-th root of unity in `F_q` (`q = p^k`, `ℓ | q−1`). For any
power-residue character `χ_m` with `gcd(m, ℓ) = 1`:
$$\chi_m(\zeta^{a}) = (\zeta^{a})^{(q-1)/m} = \zeta^{\,a\,(q-1)/m \bmod \ell} = \zeta^{0} = 1,$$
because `ℓ | (q−1)` and `ℓ ∤ m` force `(q−1)/m ≡ 0 (mod ℓ)`. **Constant in `a`.** The
`χ_m`, `S₃`, tree-address, power-depth atoms — the entire corpus — are characters of
order coprime to `ℓ`, so every one of them is constant on `{ζ^a}`. The **only** readout
that varies with `a` is the order-`ℓ` character — which *is* the discrete log.

The scalar lives in the `ℓ`-part of `F_q*`; the destructors live in the `(q−1)/ℓ`-part.
They are orthogonal. The crossing arrow unifies the two sides exactly, but it unifies
them through the exponential `a ↦ ζ^a`, whose inverse is the DLP.

## This unifies every null in notes 15–18

There was never going to be a cheap distinguisher. The one map that crosses (the
pairing/torus) deposits the scalar as an exponent in `μ_ℓ`, and no character of order
coprime to `ℓ` can read an exponent; the other map (the coordinate projection) never
carries the scalar at all (only `μ₆`). So blind distinguisher bits for scalar-tree
navigation do not exist — not because we looked in the wrong corner, but because both
cross-side maps are structurally blind to the scalar in every efficiently-computable
character.

## Reproducible example

```python
import sympy

ell = 97
p = 1 + 2 * 3 * 5 * ell
while not sympy.isprime(p):
    p += 2 * 3 * 5 * ell                      # ensure ell, 2, 3, 5 all divide p-1
g = sympy.primitive_root(p)
zeta = pow(g, (p - 1) // ell, p)              # a primitive ell-th root of unity
assert pow(zeta, ell, p) == 1 and zeta != 1

def chi(e, m):                                # m-th power-residue character index
    roots = [pow(g, (p - 1) // m * k, p) for k in range(m)]
    return roots.index(pow(e, (p - 1) // m, p))

for m in (2, 3, 5):                           # characters of order coprime to ell
    assert len({chi(pow(zeta, a, p), m) for a in range(1, ell)}) == 1   # CONSTANT in a

# the only readout that recovers a is the order-ell character = the discrete log
table = {pow(zeta, a, p): a for a in range(ell)}
assert all(table[pow(zeta, a, p)] == a for a in range(ell))
print("every character coprime to ell is constant on zeta^a; only the order-ell one (=DLP) reads a")
```

## Scope

The opacity is structural and curve-independent (it is a fact about `μ_ℓ ⊂ F_q*`).
Computing the pairing itself needs the embedding-degree extension `F_{p^k}` — large for
ordinary `j=0` curves (toy-only / pairing-friendly families such as `BN254`,
`BLS12_381` in `draft/family.py`), consistent with [[polylog-ceiling-invariant]]. But
the conclusion does not depend on feasibility: even granted the pairing for free, the
scalar remains readable only through the order-`ℓ` character, i.e. the discrete log.
