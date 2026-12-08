# The CM Grössencharacter made explicit, and what ERH does for us

> **Verified** (50 primes; `25_code/`). Pushes the one genuine bridge (notes 21, 23):
> writes down `ψ` concretely and states precisely what the corpus's `ERH` supplies.

## The Grössencharacter `ψ` of `Q(ω)`

`L(E,s) = L(ψ,s)` (Deuring) with `ψ` determined by two pieces, both now explicit:

- **Infinity type `(1,0)`.** `ψ(𝔭) = π_𝔭`, an actual generator of `𝔭` with `|π|²=p`
  (not just a sign) — the archimedean weight-1 part. `a_p = π + π̄`, `|π|=√p` (Weil).
- **Finite part = the sextic residue character `χ₆`.** For a fixed `p ≡ 1 mod 6` and a
  sextic non-residue `g`, the six twists `E_i : y² = x³ + g^i` have Frobenii `π_i` that
  are exactly the **six sextic-unit rotations** of a base generator — the full orbit
  `{u·π₀, u·π̄₀ : u ∈ μ₆}`. Multiplying the model by `g` rotates `π` by a sixth root of
  unity; the quadratic subtwist `i → i+3` (model `× g³`, a non-residue) sends
  `a_p → −a_p`. Verified for **50 primes below 600, zero failures** — so `ψ`'s finite
  part is the sextic power-residue symbol, well-defined prime by prime.

Worked instance (`p=109`, `g=6`, `π₀ = 7+12ω`, `a_p=2`):

| `i` | `D=g^i` | `π_i` | `a_p` | rotation of `π₀` / `π̄₀` |
|---|---|---|---|---|
| 0 | 1 | `7+12ω` | 2 | `π₀·1` |
| 1 | 6 | `12+5ω` | 19 | `π₀·(−ω)` |
| 2 | 36 | `12+7ω` | 17 | `π̄₀·ω` |
| 3 | 107 | `5+12ω` | −2 | `π̄₀·(−1)` |
| 4 | 97 | `−7+5ω` | −19 | `π̄₀·ω²` |
| 5 | 37 | `−5+7ω` | −17 | `π₀·(−ω²)` |

## What `ERH` actually buys (the effective layer)

The arcsine law of note 23 (CM Hecke equidistribution of `a_p/(2√p)`) has a discrepancy
`D(X) = sup_x |F_emp(x) − F_arcsine(x)|`. Measured:

| bound | #primes `N` | `D(X)` | `D(X)·√N` |
|---|---|---|---|
| 2000 | 148 | 0.0425 | 0.517 |
| 8000 | 495 | 0.0247 | 0.550 |
| 20000 | 1124 | 0.0147 | 0.491 |
| 40000 | 2089 | 0.0091 | 0.418 |

`D(X)·√N` stays bounded, i.e. `D(X) ~ C/√N` — the **square-root-cancellation** rate.
That is exactly the error term `ERH` for `L(ψ,s)` provides (the explicit formula gives
`O(√X)`-type error in the prime/angle counts). **Honest caveat:** at this scale that rate
is indistinguishable from `1/√N` sampling noise; `ERH`'s real content is not a different
empirical slope but the *provable* effective uniformity — the arcsine law holding with an
explicit, unconditional-under-ERH error for **all** `X`, and likewise effective Chebotarev
for the splitting of primes in the fields cut out by `ψ`.

## Net for the bridge

This is where a corpus theorem would genuinely *do work*: `ψ` is a concrete Hecke
Grössencharacter (infinity type `(1,0)`, sextic finite part), `L(E,s)=L(ψ,s)` is its
L-function, and `ERH`/`Artin`/`Dedekind` are the statements that make its analytic
behaviour (equidistribution rate, Euler factorisation, zero-free region) effective. The
finite-field dlog structure (notes 15–20) and bridges #1/#2 (notes 22, 24) remain outside
the corpus; the CM Hecke L is the single real point of contact, now pinned down.

## Reproducible code

- [`25_code/twist_orbit.py`](25_code/twist_orbit.py) — the sextic-twist = Frobenius-orbit
  verification across primes (asserts zero failures; checks `a_p(i+3)=−a_p(i)`).
- [`25_code/discrepancy.py`](25_code/discrepancy.py) — the arcsine discrepancy `D(X)` and
  the `D·√N` boundedness (the ERH square-root-cancellation rate).

## Scope

The Grössencharacter identification is classical (Deuring/sextic-residue CM theory); the
value here is the explicit, verified realisation in `draft` objects and the precise
statement of `ERH`'s role (effective arcsine / effective Chebotarev), closing the
bridge-#3 push.
