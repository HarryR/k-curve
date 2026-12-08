# CM-orbit Fourier analysis: the capability the Weil face buys

> **Resolved + verified** (expert-answered; `toy(13,7)`, `ℓ=7`, `k=2`). Answers note
> [33](33_weil-representation-fourier-crossing.md)'s open "CM-adapted FFT?" question.
> Builds on `symplectic.py`. Runnable: [34_code/cm_orbit_fourier.py](34_code/cm_orbit_fourier.py).

## The answer in one line

There **is** a CM-adapted Fourier decomposition, and it gives a genuine capability
for structured signals — **exact Fourier analysis of a CM-orbit signal presented by a
geometric point, with no scalar labels**. It does **not** decode a point's coordinate;
that remains ECDLP.

## What CM actually contributes (correcting note 33)

The dilation covariance `W D_b = D_{b⁻¹} W` holds for **every** `b ∈ F_ℓ^×` in the
ordinary prime-length Fourier transform — it is *not* a CM fact (note 33 framed it as
CM-special; corrected). What CM contributes is a **distinguished** dilation
`λ = image of ω` of multiplicative **order 3** (away from `ℓ=3`) that is applicable to
**geometric points**: `D_λ δ_P = δ_{ψ(P)}`, `ψ = [ω]`. Over coefficients with a
primitive cube root `η` (and `3` invertible) this gives the three-way decomposition

```
Π_j = (1/3) Σ_{r=0}^2 η^{−jr} D_λ^r ,   j = 0,1,2,    with   Σ_j Π_j = I,
```

and the key identity (verified):

```
W Π_j = Π_{−j} W     — W FIXES the invariant part (j=0) and EXCHANGES j=1 ↔ j=2.
```

For `P ≠ 0`, `Π_j δ_P` is supported on the **three CM-related points** `{P, ψP, ψ²P}`,
and `(W Π_j δ_P)[y]` is a weighted sum of **three pairing evaluations**
`e(ψ^r P, [y]g₂)` — computed directly from the geometric point `P`, **using no scalar
label of `P`** (verified: the three-pairing side equals the exhaustive transform).
Component dimensions: `1 + (ℓ−1)/3` invariant, `(ℓ−1)/3` for each nontrivial part —
which bounds both the compression and its limit.

Already at the level of a single point mass, the transform is succinct: `W δ_P` is the
**character** `y ↦ e(P,[y]g₂) = ζ^{ay}`, evaluable at any requested point by one
pairing, **without knowing `a`** (verified). Its output is a character on `G₂`;
returning the integer that labels it is ECDLP *by definition*, and returning the point
`[a]R` is the exponent-transfer problem (note 32) — two further, separate tasks.

A non-CM positive control that we also verified: the **quadratic chirp**
`f(x)=ζ^{Ax²+Bx}` transforms to `(Wf)(y) = (A/ℓ)·g·ζ^{−(B+y)²/(4A)}` (Legendre symbol
`(A/ℓ)`, Gauss sum `g` from note 33) — a short-formula-to-short-formula transform with
full support, useful as an implementation check.

## Why W exchanges rather than diagonalizes (Gurevich–Hadani)

The right reference is the **Gurevich–Hadani fast oscillator transform** (coefficients
in a basis adapted to a maximal torus of the Weil representation; `O(ℓ log ℓ)` via
Fourier + Mellin, [arXiv:0808.3281](https://arxiv.org/abs/0808.3281)) — with one
distinction. Their eigenbasis torus **centralizes** the Fourier element, so it
*diagonalizes* `W`. Our position-dilation torus is **normalized** by `W`, which acts on
it by **inversion** — which is exactly why our two nontrivial CM components are
*exchanged* (`j=1↔2`) rather than individually diagonalizing `W`.

## The corrected boundary

So note 33's open question is closed, and two earlier overreaches are corrected:

- **Not "rank one is too small."** A cyclic group can have a rich subgroup chain; a
  dense transform has an `Ω(ℓ)` input/output bound, not a blanket `Θ(ℓ)` complexity
  theorem. Here the cheap order-3 action just groups entries into triples; it does not
  supply the integer label of an unknown point.
- **Not "classical sub-exponential decoding is impossible."** No such lower bound
  follows from covariance. For pairing-friendly families (fixed `k`, comparable `log p`
  and `log ℓ`), pairing transfer makes finite-field discrete-log algorithms — including
  heuristic sub-exponential ones — a genuine separate route. The defensible statement is
  narrower:

> **The CM covariance supplies no demonstrated improvement to coordinate extraction
> beyond the available discrete-log methods.** It does supply exact Fourier analysis of
> CM-orbit signals presented by geometric points, with no scalar labels.

**Quantum comparison.** The approximate unitary QFT over `Z/ℓ` has circuits polynomial
in `log ℓ` and the precision, but its inputs/outputs are *quantum states* (a different
model from our exact `F_{p^k}` transform); measuring `|a⟩` returns `a`, while QFT-then-
measure returns a *uniform* outcome whose phase holds `a` but is not read. Shor does not
use a register pre-containing the logarithm — it evaluates the **two-register** function
`(u,v) ↦ [u]G + [v]P`, whose hidden subgroup encodes `u + av ≡ 0`, and Fourier-samples
that relation. The order-3 CM action is unnecessary for Shor. So quantumly the crossing
is polylog and decoding is Shor; the CM structure adds nothing to that picture.

> **Addendum (expert-resolved — decisional sharpening; see
> [35](35_decisional-orbit-fingerprint.md)).** Two additions:
>
> 1. **The invariant coefficient is a *complete* CM-orbit fingerprint at `k=12`.** With a
>    fixed nonzero `Q∈G₂` and `t=e(P,Q)`, `S(P)=3(W Π₀ δ_P)(Q)=t+t^λ+t^{λ²}` has public
>    symmetric functions (`e₃=1` from `1+λ+λ²≡0`; `e₂=S(P)^{p^{k/2}}` because
>    `p^{k/2}≡−1 mod ℓ` inverts each summand), so it pins the cubic
>    `X³−S·X²+S^{p^{k/2}}·X−1` with roots `{t,t^λ,t^{λ²}}`, and since `P↦e(P,Q)` is
>    injective on `G₁`, `S(P)=S(P') ⟺ P'∈{P,ψP,ψ²P}`. A single coefficient separates CM
>    orbits **exactly** (uses the concrete target field + `k=12`, beyond the covariance
>    identity). Its decisional use is **CM-orbit equality** of two public points (not
>    "CM-DDH"), and every coefficient query is **exactly simulable from one public
>    pairing** — so it adds no new hardness assumption. Full taxonomy in note 35.
> 2. **Setup correction.** The split is cleaner stated as `ℓ ∣ #E(F_p)=N(1−π)` with
>    `p ≢ 1 mod ℓ` ⇒ distinct Frobenius eigenvalues `1,p` on `E[ℓ]`; at size
>    `G₁=E(F_p)[ℓ]`, and `ℓ=N(1−π)` is the prime-order special case.

## Reproducible example

```python
from draft import Curve, TorsionNavigator

E = Curve.toy(13, 7); p, ell = E.p, E.order
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
zeta = nav.weil(g1, g2); Z = [zeta ** (j % ell) for j in range(ell)]
zero, inv3 = F.zero(), F.embed(pow(3, p - 2, p))
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); eta = C3 = F.embed(z3)
psi = lambda P: (C3 * P[0], P[1])
scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
lam = scal(psi(g1), g1); assert pow(lam, 3, ell) == 1 and lam != 1      # order 3

W = lambda f: [sum((Z[(x * y) % ell] * f[x] for x in range(ell)), zero) for y in range(ell)]
D = lambda l, f: [f[(pow(l, ell - 2, ell) * x) % ell] for x in range(ell)]
def Pi(j, f):
    acc = [zero] * ell
    for r in range(3):
        c, Dr = eta ** ((-j * r) % 3), f
        for _ in range(r): Dr = D(lam, Dr)
        acc = [a + c * v for a, v in zip(acc, Dr)]
    return [inv3 * v for v in acc]

basis = [[F.embed(int(i == k)) for i in range(ell)] for k in range(ell)]
assert all(W(Pi(j, f)) == Pi((-j) % 3, W(f)) for j in range(3) for f in basis)  # W Pi_j=Pi_{-j}W

# CM-orbit Fourier analysis of a geometric point, via 3 pairings, no scalar label:
a = 3; P = EC.mul(a, g1); orbit = [P, psi(P), psi(psi(P))]
for j in range(3):
    three = [inv3 * sum((eta ** ((-j * r) % 3) * nav.weil(orbit[r], EC.mul(y, g2))
                         for r in range(3)), zero) for y in range(ell)]
    assert three == W(Pi(j, [F.embed(int(k == a)) for k in range(ell)]))
print("CM-orbit Fourier analysis from geometric points (3 pairings), no scalar; decoding stays ECDLP")
```
