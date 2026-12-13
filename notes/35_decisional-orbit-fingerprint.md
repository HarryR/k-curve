# The CM-orbit fingerprint is an XTR trace — a decisional use *and* quotient arithmetic

> **Resolved + verified** (expert-answered; on the deployment embedding degree
> `toy(7,3)`: `E: y²=x³+3` over `F_7`, `#E=ℓ=13`, `k=ord_13(7)=12`). Takes notes
> [32](32_common-kernel-antilinear-boundary.md)/[34](34_cm-orbit-fourier-capability.md)
> from *extraction* to the **decisional** assumptions, and identifies the invariant
> coefficient as the **XTR trace coordinate**. Runnable:
> [35_code/orbit_fingerprint.py](35_code/orbit_fingerprint.py).

## Headline

The note-34 invariant coefficient, evaluated at a fixed dual point, is a **relative
field trace** whenever the marked CM action on the pairing image agrees with
an order-three Frobenius action. In the XTR setting it gives (i) a precise
**decisional** use — exactly separating CM orbits in `G₁ = E(F_p)[ℓ]` — and (ii) genuine
**arithmetic on the compressed quotient**: a third-order recurrence computes `S([m]P)`
from `S(P)` alone in `O(log m)`, with no point, no pairing value, and no second pairing.
Neither threatens a hardness assumption: every coefficient query is exactly simulable
from one public pairing.

## 1. The invariant coefficient is a relative field trace

Fix `P∈G₁` and a nonzero `Q∈G₂`, and write `t=e(P,Q)`. Let
`L` be the target field, `σ` the marked Frobenius generator of the
order-three action on the pairing image, and `K=Fix(σ)`. When the CM
eigenvalue on the source line generates that same action, the invariant
coefficient from Note 34 is

```
S(P) = 3·(W Π₀ δ_P)(Q) = t + t^λ + t^{λ²}
     = t + σ(t) + σ²(t) = Tr_{L/K}(t).
```

The cubic has coefficients from the orbit: its linear coefficient
is the trace of `t⁻¹` when the relative norm is one. In the **XTR**
setting, the trace field `K` has an involution `ι` induced by a field
automorphism of `L` that sends the pairing value to its inverse
up to orbit rotation. Thus the cubic is

```
X³ − S·X² + ι(S)·X − 1 ,   roots {t, σ(t), σ²(t)}.
```

In the finite-field implementation, an embedding degree `k` divisible
by six gives `q=p^(k/6)`, `L=F_(q^6)`, `K=F_(q^2)`,
`σ(t)=t^(q²)` and `ι(S)=S^q`. A prime-order pairing target of embedding
degree `k` lies in the XTR cyclotomic subgroup since `ℓ ∣ q²−q+1`.
The three conjugates are the pairing images of the marked orbit
`P, ψP, ψ²P`. The relative order of the action determines the cubic.
The example below checks one field choice. Note 34's Fourier covariance
also applies in a setting where the marked orbit does not give this
relative field trace.

## 2. Arithmetic on the quotient (the practical capability)

Let `s_m = S([m]P) = Tr(t^m)` and `s=s_1`. Applying the cubic to each conjugate gives the
**XTR recurrence**

```
s_{m+3} = s·s_{m+2} − ι(s)·s_{m+1} + s_m ,   s₀=3, s₁=s, s₂=s²−2ι(s).
```

So **given only `S(P)` and a known integer `m`, you compute `S([m]P)` in `O(log m)`
operations in the trace field `K`** (power the companion matrix) — needing neither `P`, nor `t`, nor
another pairing. This is the capability the equality-only reading understated: the
fingerprint supports an **operation after compression**. XTR develops specialized fast
algorithms for exactly this ([XTR and Tori](https://eprint.iacr.org/2021/1659.pdf)).
(Verified: the recurrence reproduces `S([m]P)` for all `m`.)

**Corpus link — `SkolemPositivity.lean`.** The file defines exponential-polynomial sums
over a general field, exactly the shape `s_m = Σ_j t_j^m` takes here. Its positivity
statements concern integer sequences; the finite-field recurrence above follows directly
from the cubic, independent of the file's admitted theorem
([SkolemPositivity.lean:34](../../tmp/statements_only/SkolemPositivity.lean)).

## 3. The two-point product identity (why addition loses alignment)

For two points against the same `Q`,

```
S(P)·S(P') = S(P+P') + S(P+ψP') + S(P+ψ²P').
```

The nine cross-products group into three simultaneous CM orbits (verified: all 169
input pairs). This draws the navigation boundary precisely: a **known scalar `[m]`
commutes with the choice of CM representative, so it descends to the quotient**; for two
*independently represented* orbits the relative choice of representative matters, and the
formula retains all three alignments symmetrically. It is also why `P↦(y(P), S(P))` is
natural — the curve's `y`-coordinate and the target-field trace describe the **same
three-point quotient** in two arithmetic settings (`ψ(x,y)=(βx,y)` fixes `y`, so `y`
already tests the orbit relation on the curve).

**Corpus link — `ZilberPink`.** Geometrically the planted orbit relation in `E×E` is
`Γ_id ∪ Γ_ψ ∪ Γ_{ψ²}`, a union of three explicit elliptic subgroups — a special locus in
the *joint* distribution of two points, which is why a single uniform marginal reveals
nothing. The file's special-locus language is suggestive; its statements are about period
domains and don't prove this finite-field fact
([ZilberPinkConjecture.lean:76](../../tmp/statements_only/ZilberPinkConjecture.lean)).

## 4. The decisional verdict (unchanged)

**Standard DDH / XDH / SXDH untouched.** On these **ordinary** curves `End(E)=O_K` is
commutative, so every endomorphism commutes with Frobenius and **preserves `G₁,G₂`**
(verified `[ω]:G₁→G₁,G₂→G₂`) — **no distortion map**. The genuine crossing `c` (note 32)
is non-endomorphic; the `Π_j` transform uses only `G₁`-preserving pairings; pairing a
source tuple against `Q` merely **transports** a DDH instance into `G_T` (one-way
reduction). This is why ordinary curves are the standard type-3 / SXDH setting.

**What the fingerprint *does* decide — CM-orbit equality.** Draw `P` uniform from
`G₁\{0}`; one distribution returns `(P, ψ^r P)` for uniform `r`, the other `(P, P')` with
`P'` independent uniform nonzero. Fingerprint equality accepts with probability `1` vs
`3/(ℓ−1)`. The distinguishable object is the **relation between two public points** — no
product of two hidden exponents — so this is **CM-orbit equality**, not "CM-DDH".

On all of `E[ℓ]`, the trace sees only the `G₁` component. For example,
`e(P+Q,Q)=e(P,Q)` by alternation, so `P` and `P+Q` share a trace despite
lying in different CM orbits. `CMTrace.orbit_equal` requires both inputs in
`G₁`, including the identity.

**Oracle eliminability (no new hardness).** For every `j`,
`(W Π_j δ_P)(Q) = (1/3) Σ_r η^{−jr} t^{λ^r}` with `t=e(P,Q)`: **one public pairing** plus
known-scalar arithmetic simulates any coefficient query exactly, so an adaptive
adversary's transcript — hence advantage — is identical (verified). The oracle adds
nothing to a concrete decisional game; it leaves DDH hardness as an assumption.

Scope lines the expert flagged: one-way pairing transport ≠ equal hardness; no-distortion
≠ a *proof* of XDH/SXDH; the generic bilinear-group model (opaque target *multiplication*)
is narrower than the deployed curve, since `S` uses target-field **addition** — relevant
when reading a GBG proof. No deployed BN254/BLS12-381 assumption requires hiding whether
two *public* points share a 3-element CM orbit (RFC 9380 subgroup points are already
CM-orbit members, [§8.8](https://www.rfc-editor.org/rfc/rfc9380.html#section-8.8)).

## Setup correction (applies to notes 28–34)

The split is cleanest as: `ℓ ∣ #E(F_p)=N(1−π)` together with `p ≢ 1 mod ℓ` gives distinct
Frobenius eigenvalues `1,p` on `E[ℓ]`, hence `E[ℓ]=G₁⊕G₂`. At deployment `G₁=E(F_p)[ℓ]`;
the toy equality `ℓ=N(1−π)` is the **prime-order special case**, not the general reason.

## The thread, carried forward

The connection to keep: **CM-orbit Fourier projection → XTR trace → arithmetic on the
quotient.** Pair once, retain one `F_{p⁴}` coordinate, and navigate all known scalar
multiples of that orbit — a concrete use beyond equality testing — while the decisional
conclusion stands: no new hardness assumption, every query public-simulable.

## Reproducible example

```python
from draft import Curve, TorsionNavigator

E = Curve.toy(7, 3); p, ell = E.p, E.order           # y^2=x^3+3 /F_7, #E=ell=13, k=12
q = p * p                                            # XTR base field F_{q^2}=F_{p^4}
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); C3 = F.embed(z3)
psi = lambda P: (C3 * P[0], P[1])                    # [omega] on points
scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
lam = scal(psi(g1), g1)
assert {1, lam, lam * lam % ell} == {1, pow(p, 4, ell), pow(p, 8, ell)}   # {1,lambda,lambda^2}={1,p^4,p^8}

Q = g2
S = lambda P: (lambda t: t + t**lam + t**(lam*lam % ell))(nav.weil(P, Q))

# (1) S(P) is the XTR trace Tr_{F_p^12/F_p^4}(t) -- fixed by the p^4-power, lands in F_{p^4}
for a in range(1, ell):
    assert S(EC.mul(a, g1)) ** (p**4) == S(EC.mul(a, g1))
# (2) complete CM-orbit fingerprint, roots of the XTR cubic X^3 - S X^2 + S^q X - 1
fps = {a: S(EC.mul(a, g1)) for a in range(1, ell)}
for a in range(1, ell):
    assert {b for b in range(1, ell) if fps[b] == fps[a]} == {(pow(lam, r, ell)*a) % ell for r in range(3)}
# (3) XTR recurrence: S([m]P) from s = S(P) alone, no pairing
s = fps[1]; sq = s**q; seq = [F.embed(3), s, s*s - F.embed(2)*sq]
while len(seq) < ell: seq.append(s*seq[-1] - sq*seq[-2] + seq[-3])
assert all(seq[m] == S(EC.mul(m, g1)) for m in range(ell))
# (4) product identity: S(P)S(P') = S(P+P') + S(P+psiP') + S(P+psi^2 P')
for a in range(1, ell):
    for b in range(1, ell):
        P, Pp = EC.mul(a, g1), EC.mul(b, g1)
        assert S(P)*S(Pp) == S(EC.add(P, Pp)) + S(EC.add(P, psi(Pp))) + S(EC.add(P, psi(psi(Pp))))
print("CM-orbit fingerprint = XTR trace; separates orbits, recurrence computes S([m]P), product identity holds")
```
