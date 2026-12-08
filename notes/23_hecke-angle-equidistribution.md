# Hecke/tower: CM Frobenius angles are arcsine — the ERH territory

> **Verified** (1124 primes to 20000; `23_code/equidistribution.py`). The Hecke part of
> bridge #3 (note 21): where in the torus story the Lean corpus's L-function statements
> (`ArtinHolomorphy`, `DedekindConjecture`, `ExtendedRiemannHypothesis`) actually sit.

## Two layers, only one of which is conjectural

- **Fixed `p`, varying `n` (the tower `E(F_{p^n})`).** The zeta `Z_π` of note 21 has
  reciprocal zeros `π, π̄` on `|z|=√p` — that is Hasse–Weil / RH for curves over finite
  fields, an **established theorem**. The corpus's `ERH` adds nothing here.
- **Varying `p` (the global Hecke L `L(ψ,s)` over `Q(ω)`).** By Deuring `L(E,s)=L(ψ,s)`
  for a Grössencharacter `ψ` of `Q(ω)` with `ψ(𝔭)=π_𝔭`. The analytic continuation,
  holomorphy, and zero-free region of this L-function are exactly `DedekindConjecture`
  (`ζ_K/ζ_k` entire), `ArtinHolomorphy` (Euler product via Frobenius/inertia), and
  **`ERH`** (zeros on `Re=½`). This is the **conjectural** layer, and it governs the
  *effective* rate of Frobenius-angle equidistribution.

## The CM signature (verified)

For `y²=x³+1` over primes `p≡1 mod 3`, write `a_p = p+1-#E = 2√p·cos θ_p`. CM forces the
angles `θ_p` to equidistribute **uniformly on the circle** (Hecke), so
`x_p = a_p/(2√p)` is **arcsine** distributed — density `1/(π√(1-x²))`, peaked at `±1` —
not the Sato–Tate **semicircle** `(2/π)√(1-x²)` of a non-CM curve. Measured over 1124
primes below 20000:

| statistic | empirical | arcsine (CM) | semicircle (non-CM) |
|---|---|---|---|
| `mean |x|` | `0.634` | `2/π = 0.637` | `8/3π = 0.849` |
| KS distance | — | **`0.014`** | `0.163` |

Decisively arcsine. This *is* the fingerprint that `L(E,s)` is the CM Hecke L: the
Frobenius `π_p` is the value of a Grössencharacter, and its argument equidistributes
uniformly. `ERH` for `L(ψ,s)` is precisely the statement that makes the error term in
this equidistribution (and in the prime-by-prime distribution of `a_p`) effective.

## Where this leaves the corpus

The torus's Frobenius direction is a genuine number-field L-function, and the three
L-function statements in `tmp/statements_only` are *about this object*:
- `Dedekind` → `ζ_{Q(ω)} = ζ_Q · L(χ_{-3})` and the factorisation up a tower of fields;
- `Artin` → the Euler factors are the Frobenius characteristic polynomials (our `(1-πt)(1-π̄t)`);
- `ERH` → the effective equidistribution rate for the arcsine law above.

So "Hecke/tower" resolves to: the *tower RH is already a theorem* (Weil), and the corpus's
**`ERH` is the effective-equidistribution layer for the global CM Hecke L** — a real,
named home for those statements in our setting, unlike the finite-field work (notes
15–20) and unlike bridge #1 (note 22, trivial Picard).

## Reproducible code

[`23_code/equidistribution.py`](23_code/equidistribution.py) — computes `a_p`, forms
`x_p`, and KS-tests arcsine vs semicircle (asserts the CM/arcsine verdict).

```
$ python3 draft/notes/23_code/equidistribution.py --bmax 20000
  mean|x| = 0.634 (arcsine 2/pi=0.637, semicircle 8/3pi=0.849)
  KS to arcsine = 0.014 ; KS to semicircle = 0.163  => ARCSINE (CM Hecke L)
```

## Scope

CM equidistribution is classical; the point is the *placement*: the fixed-`p` tower is
Hasse–Weil (proved), while the corpus's `ERH`/`Dedekind`/`Artin` govern the global Hecke
L over `Q(ω)` (varying `p`). Bridge #2 (regulator `log ε` ↔ the height statements) is next.
