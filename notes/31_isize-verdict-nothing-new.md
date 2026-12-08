# `iπ` at size, and why there is nothing new to build

> **Verdict** (reviewer; at-size arithmetic verified on `BN254`, `BLS12-381`).
> Capstone of the `iπ` thread
> ([28](28_missing-half-expert-question.md)–[30](30_serre-uniformity-is-the-cm-complement.md)).
> Touches `family.py` (`BN254`, `BLS12_381`, `embedding_degree`), `symplectic.py`
> (note 27). Runnable: [31_code/isize_verdict.py](31_code/isize_verdict.py).

## Which twist group you enter decides everything

Entering the source group is cheap; the question at size is *which* group. Let `ℓ`
be the prime subgroup order with `ord_ℓ(p) = 12`. On `E[ℓ]` Frobenius has distinct
eigenvalues `1` (the line `G₁ = E(F_p)[ℓ]`) and `p` (the line `G₂`). The `iπ` source
is

```
H_n[ℓ] = ker(1 + π^{2n}) | E[ℓ]  =  G₂   if n ≡ 3 (mod 6),   else  0.
```

Because on `G₁`, `π` acts as `1` so `1 + π^{2n} = 2` (never `0 mod ℓ`); on `G₂`, `π`
acts as `p` so `1 + π^{2n} = 1 + p^{2n}`, which vanishes exactly when
`2n ≡ 6 (mod 12)`. Verified for both target curves: `p⁶ ≡ −1 mod r`, and
`H_n[ℓ] = G₂` precisely at `n = 3, 9`.

So at `n = 1` the source **misses the prime-order pairing subgroup entirely** (`0`).
At the first useful level `n = 3` the source `ℓ`-torsion is **exactly the standard
`G₂` Frobenius eigenspace** — which both curves already represent compactly on a
twist over `F_{p²}`.

## The at-size operation (and its inverse)

At `n = 3`, on `G₂`, the surface roundtrip of note 29 specialises to

```
P  ↦  (P, −π³P) = (P, [−p³]P),      P ∈ G₂,
```

with inverse = projection to the first coordinate. The second coordinate is a
**known multiple on the same `G₂` line**. This is an efficient at-size map with an
explicit inverse on its image — but entirely *within* `G₂`.

## Entering the source is cheap (three input tasks)

Put `q = p^{2n}`, `F = π^{2n}`, `H_n = {P : F(P) = −P} ⊂ E(F_{q²})`:

| task | operation | guarantee |
|---|---|---|
| recognize a point | test `F(P) = −P` | exact membership (incl. identity) |
| map an ambient point in | `Q ↦ Q − F(Q)` for `Q ∈ E(F_{q²})` | surjective hom; uniform in → uniform out |
| sample `H_n` directly | sample `E'/F_q` uniformly, apply the twist iso over `F_{q²}` | exact uniform sample |

All polynomial in `n log p` (the natural input-length parameter — a general element
of `F_{p^n}` already takes that many bits). **Usability limit:** the middle map
sends any input already in `E(F_{p^n})` to `0` (kernel `= E(F_q)`), so cheap
sampling/membership still give *no* faithful conversion of an arbitrary original
point — consistent with [29](29_quarter-turn-twist-is-the-coupling.md).

## What it adds to the navigator: nothing it needs

The construction gives a *deterministic representation of a surface point from one
twist point*. It does **not** produce an independent pairing partner: the alternating
Weil pairing `e(P, [−p³]P) = e(P,P)^{−p³} = 1`. The narrower practical need — "give
me *some* complement to a nonzero `G₁` input" — already has a deterministic answer:
a fixed published nonzero `G₂` generator, with distinct Frobenius eigenvalues
certifying independence. This is exactly note 27's distinction between *finding an
independent point* (dlog-free) and *filling a specified scalar position* (dlog).

## Verdict

**Nothing new to build** for the `BN254`/`BLS12-381` pairing-toolkit goal
(independence, complement selection, eigenspace membership, scalar-free pairing
certificates): the existing `G₁`/`G₂` symplectic navigator (notes 26–27) already
supplies the useful operation. A Weil-restriction implementation (note 29) would
earn its cost only if a caller actually needs to **exchange surface points with a
twist-curve implementation** — not a current need.

The defensible boundary (see [30](30_serre-uniformity-is-the-cm-complement.md)'s
end-note): with explicit points, known endomorphisms, and standard subgroup
representations we evaluate the specified actions, test Frobenius-eigenspace
membership, and verify pairing relations in polynomial time; a general encoder
returning the additive scalar of an arbitrary `P = [a]G` solves ECDLP; pairing
returns a `μ_ℓ` *element* encoding `a`, and recovering its exponent is the target
discrete log.

## Reproducible example

```python
from draft.family import BN254, BLS12_381, SEEDS

for fam in (BN254, BLS12_381):
    u = SEEDS[fam.name]
    p, r = fam.prime(u), fam.subgroup_order(u)
    assert fam.embedding_degree(u) == 12
    assert pow(p, 6, r) == r - 1                              # p^6 = -1 mod r
    # H_n[ell] = ker(1 + pi^{2n}) is G2 (eigenvalue p) iff 1 + p^{2n} = 0 mod r
    assert [n for n in range(1, 13) if (1 + pow(p, 2 * n, r)) % r == 0] == [3, 9]
    assert (1 + 1) % r != 0                                   # G1 (eigenvalue 1): never
    # n=3 partner multiple on the SAME G2 line (no independent pairing partner):
    mult = (-pow(p, 3, r)) % r                                # [-p^3] P,  e(P,[mult]P)=1
print("i*pi usable only at n=3 (input already G2, output a known multiple): nothing new")
```
