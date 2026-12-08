# The Weil representation: the Fourier transform is the canonical crossing

> **Prototype + verified** (toy `p=13`, `ℓ=7`, `k=2`). Builds on `symplectic.py`
> (`TorsionNavigator`, `weil_pairing`). Makes note
> [32](32_common-kernel-antilinear-boundary.md)'s `G₁↔G₂` crossing precise.
> Runnable: [33_code/weil_fourier.py](33_code/weil_fourier.py).

## Setup (the Schrödinger model, over `F_{p^k}`)

`E[ℓ]` is a symplectic `F_ℓ`-space with the Weil pairing. Its **Heisenberg group**
`H = E[ℓ] × μ_ℓ` has (Stone–von Neumann) a unique irrep: functions on a Lagrangian.
Take the Lagrangian splitting `E[ℓ] = G₁ ⊕ G₂` we already have (`G₁ = E(F_p)`,
`G₂` the complement), identify `G₁ ≅ Z/ℓ` via `a ↦ [a]g₁` and `G₂` via `d ↦ [d]g₂`,
and let `ζ = e(g₁,g₂)` — a primitive `ℓ`-th root. Crucially `μ_ℓ ⊂ F_{p^k}`
(`k = ord_ℓ(p)`), so the whole representation is **exact over the field the navigator
already works in** — no complex numbers. On `f : Z/ℓ → F_{p^k}`:

```
translation  (T_c f)[x] = f[x+c]            — the G₁ / position structure
modulation   (M_d f)[x] = ζ^{x d} f[x]      — the G₂ / momentum structure (the pairing)
Fourier      (W  f)[y]  = Σ_x ζ^{x y} f[x]
dilation     (D_λ f)[x] = f[λ⁻¹ x]          — the CM / Cartan action
```

## What is verified

| | claim | meaning |
|---|---|---|
| **A** | `e([x]g₁,[d]g₂) = ζ^{xd}` | the Weil pairing **is** the Schrödinger character |
| **B** | `T_c M_d = ζ^{cd} M_d T_c` | the pairing is the **Heisenberg commutator** of the rep |
| **C** | `W T_c = M_{−c} W`, `W M_d = T_d W` | `W` **swaps translation ↔ modulation**, i.e. `G₁ ↔ G₂` |
| **D** | `W² = [ℓ]·(reflection)`; `g=Σζ^{x²}`, `g² = (−1)^{(ℓ−1)/2}ℓ` | `W` is canonical **up to the Weil index / Gauss sum** |
| **E** | `det[ω] = N(ω) = 1` (so `[ω]∈SL₂`), and `W D_λ = D_{λ⁻¹} W` | the CM action is a **Fourier-covariant dilation** |

## What it says

**The crossing has a name, and the normalization note 32 flagged is the Gauss sum.**
Note 32 showed the `G₁↔G₂` crossing is antilinear but *not canonical* — the antilinear
maps form a torsor under `(O/𝔩)^×`, so "`c` needs a normalization." The Weil
representation supplies it: at the level of the Heisenberg irrep, the intertwiner
relating the two Lagrangians is **unique up to a scalar** (Stone–von Neumann), and
that scalar is pinned by the **Weil index** — concretely the quadratic Gauss sum
`g = Σ_x ζ^{x²}` with `g² = (−1)^{(ℓ−1)/2}ℓ` (verified `= −7`). So the finite Fourier
transform `W` *is* the canonical crossing, and the normalization is a Gauss sum.

**The pairing, the navigator, and the crossing are three parts of one representation.**
The Weil pairing is the commutator (B); the navigator's symplectic basis `{G,R}` is a
Lagrangian splitting; the crossing is the Fourier transform between the two Lagrangians.
`symplectic.py` was already computing inside this representation without naming it.

**The CM / Cartan action is the easy, Fourier-covariant part.** `[ω]` has
`det = N(ω) = 1`, so it lies in `SL₂(F_ℓ)` and acts as a dilation `D_{t₁}`
(`t₁ = 2, t₂ = 4`, `t₁t₂ = 1`); `W` conjugates `D_λ` to `D_{λ⁻¹}`. This is the precise
sense in which "the CM action structures the Fourier transform": the dlog-free Cartan
is exactly the Fourier-covariant torus of the metaplectic picture.

## The polylog boundary (honest)

The Schrödinger space is `ℓ`-dimensional, so a **generic** function or dense operator
is `O(ℓ)` — exponential in `log ℓ`. The Fourier transform `W` as a dense matrix is
**not** polylog, and no CM-structured fast transform into polylog is known. So the
metaplectic picture does **not** break the wall. What it does is **localize** it:

- the *structured states* are `O(1)`-describable — `δ_a` (a point of `G₁`) and the
  plane wave `χ_b = (x ↦ ζ^{bx})` (a point of `G₂`);
- `W δ_a = χ_a` and `W χ_b = [ℓ]·δ_{−b}` — so `W` crosses `G₁ ↔ G₂` **polylog on the
  structured basis**, and `T_c, M_d, D_λ` act on these states symbolically in polylog;
- the one exponential step is expanding a generic superposition — operationally,
  reading the **integer index** of `δ_a` (which point/translation it is). That is the
  discrete log.

So the wall sits exactly where notes 19/32 put it — "evaluate the crossing on an
arbitrary point / read the scalar" — and the metaplectic picture explains *why*:
decoding a position state to its coordinate is expanding the exponential-dimensional
vector. It names the crossing canonically (`W`, normalized by the Weil index) and
shows every dlog-free operation (translation, modulation, the structured Fourier,
the CM dilation) is polylog, with the dlog isolated as coordinate extraction.

## Deferred

A `WeilRep` class alongside `TorsionNavigator` (holding `T/M/W/D` as structured-state
operators, no dense `O(ℓ)` materialization) is the natural promotion if this layer
gets used; left as a prototype in `33_code/` for now.

> **End-note (expert-resolved — see [34](34_cm-orbit-fourier-capability.md)).** Two
> corrections to the above:
>
> 1. **Claim E is not CM-special.** `W D_b = D_{b⁻¹} W` holds for *every* `b ∈ F_ℓ^×`,
>    not just the CM `λ` — the covariance is a generic Fourier fact. What CM adds is a
>    *distinguished* order-3 dilation `λ` applicable to **geometric points**, giving a
>    three-way decomposition `Π_j` with `W Π_j = Π_{−j} W` and a real capability
>    (CM-orbit Fourier analysis from a geometric point, via 3 pairings, no scalar).
> 2. **The open question is answered, and the boundary phrasing here overreached.** The
>    obstruction is *not* "rank one is too small" (a cyclic group can have a rich
>    subgroup chain; the bound is `Ω(ℓ)` I/O, not a `Θ(ℓ)` theorem), and one should
>    **not** claim classical sub-exponential decoding is impossible — pairing transfer
>    makes finite-field sub-exponential DL a real route. Defensible: the CM covariance
>    gives **no demonstrated improvement to coordinate extraction** beyond available
>    DL methods. The right fast-transform reference is Gurevich–Hadani, with our torus
>    *normalized* (not centralized) by `W`, hence exchanging `j=1↔2` rather than
>    diagonalizing. Full corrected picture in [34](34_cm-orbit-fourier-capability.md).

## Reproducible example

```python
from draft import Curve, TorsionNavigator

E = Curve.toy(13, 7); p, ell = E.p, E.order
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))     # G1, G2 eigenvectors
zeta = nav.weil(g1, g2); Z = [zeta ** (j % ell) for j in range(ell)]
assert all(nav.weil(EC.mul(x, g1), EC.mul(d, g2)) == Z[(x * d) % ell]   # A: pairing=char
           for x in range(ell) for d in range(ell))

T = lambda c, f: [f[(x + c) % ell] for x in range(ell)]
M = lambda d, f: [Z[(x * d) % ell] * f[x] for x in range(ell)]
W = lambda f: [sum((Z[(x * y) % ell] * f[x] for x in range(ell)), F.zero()) for y in range(ell)]
basis = [[F.embed(int(i == j)) for i in range(ell)] for j in range(ell)]

# B (commutator = pairing) and C (W swaps translation<->modulation = the G1<->G2 crossing)
for c in range(ell):
    for d in range(ell):
        for f in basis:
            assert T(c, M(d, f)) == [Z[(c * d) % ell] * v for v in M(d, T(c, f))]
    for f in basis:
        assert W(T(c, f)) == M((-c) % ell, W(f)) and W(M(c, f)) == T(c, W(f))
g = sum((Z[(x * x) % ell] for x in range(ell)), F.zero())        # D: Gauss-sum normalization
assert g * g == F.embed((-ell) % p)                              # g^2 = (-1)^3 * 7 = -7
print("W is the canonical G1<->G2 crossing, normalized by the Gauss sum g (g^2=-ell)")
```
