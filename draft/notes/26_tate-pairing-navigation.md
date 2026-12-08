# The Tate pairing across the construction: symplectic view and blind navigation

> **Built + verified** (toy `p=13`, `#E=7`, `k=2`, `F_169`; `26_code/nav.py`). Adds
> `ExtensionCurve.tate_pairing` to `draft/extension.py` and places the pairing — note
> 03's "crossing arrow" — in the navigation picture.

## What was added

`ExtensionCurve.tate_pairing(P, Q, m=None)` — the reduced Tate pairing
`t_m : E[m] × E[m] → μ_m ⊆ F_{p^n}^*`, by Miller's algorithm with an auxiliary-point
divisor `D_Q=(Q+S)−(S)` and the final exponentiation `(p^n−1)/m`. Verified bilinear,
non-degenerate, `S`-independent, `t(P,P)=1`; `m` defaults to `#E(F_p)` and it requires
`n` a multiple of the embedding degree `k=ord_m(p)` (so `μ_m ⊆ F_{p^n}`). Dlog-free: it
is a function of the **points**, no scalar. (Weil `e_m` is derivable but the Tate pairing
is the computable, practically-relevant one; `draft` ships Tate.)

## The symplectic picture

`E[ℓ]` (`ℓ=#E`) is a 2-D symplectic `F_ℓ`-space. The Frobenius acts with eigenvalues
`1` and `p`:

- `E(F_p)` is the eigenvalue-1 eigenspace — a **Lagrangian** (isotropic line): any two
  base-field points are dependent, so `t(G, [c]G) = 1`. This is the whole group our
  topograph/frame navigates (the "scalar field" side).
- the complementary generator `R` (eigenvalue `p`) lives over `F_{p^k}`.
- the pairing is the **duality** between them — note 03's one arrow that crosses, now
  computable, and note 10's lattice alternating form made concrete.

## What it buys a blind navigator (verified)

With no scalar, from the points alone:

1. **Independence / basis certification.** `t(P,Q) ≠ 1 ⟺ {P,Q}` spans `E[ℓ]`. A blind
   test for "does this point fill the gap the current ones leave" at the level of the
   symplectic span.
2. **MOV — the dlog deposited in `μ_ℓ`.** `t([a]G, R) = t(G,R)^a = ζ^a`. The scalar is
   present, as an exponent of a root of unity (exactly note 19's crossing: the pairing
   carries `a`, but only in the `ℓ`-part).
3. **Blind relationship tests.** `t(P,R)/t(P',R) = ζ^{dlog(P)−dlog(P')}`, so you can
   certify `P' = [c]P` (or `P=±P'`, cosets, …) without computing any dlog.

## The honest boundary (navigation = testing, not solving)

The pairing lets you **certify** relations and **structure** `E[ℓ]`, but to **construct**
a point at a prescribed pairing value you must invert `ζ^a → a` — which is the discrete
log (note 19: the only readout of `a` from `ζ^a` is the order-`ℓ` character). In the demo
we "recover" a blind scalar by a toy table lookup; at scale that lookup is a dlog in
`μ_ℓ` (the MOV reduction). So for a dlog-free navigator the pairing is a **relationship
oracle** — it answers "are these points related / independent / equal-up-to-this", which
is genuinely a lot of navigation power — but it does not hand you a gap-filling point by
solving for its scalar.

## Reproducible code

[`26_code/nav.py`](26_code/nav.py) — Lagrangian check, basis certification,
bilinearity/MOV, the MOV scalar read-out (toy), and the blind ratio test. All assert.

## Scope

Toy scale: the pairing needs `F_{p^k}` and `k=ord_ℓ(p)` is large for ordinary `j=0`
curves (so this is MOV-cost, consistent with [[polylog-ceiling-invariant]]). The place it
is computable at size is the **pairing-friendly families** `BN254`, `BLS12_381` in
`draft/family.py` (`j=0`, embedding degree `k=12`) — the natural next target if we want
the pairing/navigation picture at cryptographic scale.
