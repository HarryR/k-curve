# What survives on the CM-orbit quotient: addition dies, orientation needs the point, `ψ=[λ]` is a level accident

> **Verified** (expert-framed; `toy(7,3)`: `E: y²=x³+3` over `F_7`, `#E=ℓ=13`, `k=12`;
> cross-check `toy(13,7)`, `ℓ'=7`). Sharpens notes
> [34](34_cm-orbit-fourier-capability.md)/[35](35_decisional-orbit-fingerprint.md)/[37](37_cm-quotient-ladder-is-xtr.md):
> the trace `S` separates into *what survives on the quotient*, *what needs a chosen
> representative*, and *what persists across levels*. Bridges `SkolemPositivity` and
> `ZilberPink`. Runnable: [38_code/survives_marks_levels.py](38_code/survives_marks_levels.py).

The three Fourier modes of note 34, evaluated at a fixed `Q∈G₂\{0}` with `t=e(P,Q)`,
`σ(t)=t^{p⁴}`, and `η` a primitive cube root of `1` in `F_p`, are the **Lagrange
resolvents** of the trace cubic:
```
A_j(t) = t + η^{−j}·σ(t) + η^{−2j}·σ²(t),   j = 0,1,2,     A_0 = S = the trace.
```

## Q1 — Unmarked two-input addition on the trace is impossible

Test whether some `A` satisfies `A(S(P),S(R))=S(P+R)` for **all** inputs. Take `P=G` and
let `R` run over `G, ψG, ψ²G`: the inputs `(S(P),S(R))` are *identical* (the trace is an
orbit invariant), but the outputs `S(P+R)` take **two distinct values** — the sums
`2G, 4G, 10G` have scalars in two different CM orbits (`{2,5,6}` vs `{4,10,12}`). No `A`
can repair that collision (verified). This is exactly the content of the note-35 product
identity: the **sum** `S(P+R)+S(P+ψR)+S(P+ψ²R)=S(P)S(R)` is well-defined, but no
*individual* `S(P+R)` is recoverable from `(S(P),S(R))`.

So the trace coordinate supports the **known-scalar recurrence** `S(P)↦S([m]P)` (note 37)
but **not binary addition**. This is a more selective statement than "a frame adds
information": it pins exactly what a frame must contribute — **the relative alignment of
two independently represented orbits**, the choice among the three sums. (`SkolemPositivity`
supplies the recurrence vocabulary; the obstruction is the same order-3 one that blocked
the `y`-line ladder in note 37.)

## Q2 — Orientation lives in the resolvents, and needs the marked point

The nontrivial modes `A_1,A_2` are the orientation-carrying coordinates:
```
A_j(σt) = η^j·A_j(t)        (a cube-root phase distinguishing the 3 representatives)
A_j(t)³ ∈ F_{p⁴}            (the cube forgets that phase)
```
(both verified for `j=0,1,2`, all `t∈μ_ℓ`). On the point side `e(ψP,Q)=t^λ=σt`, so moving
to the orbit-mate `ψP` multiplies `A_j` by `η^j` — a visible cube-root phase. Over `μ_ℓ`
the **trace `A_0` takes 5 values** (identity + 4 orbit classes) while **`A_1` takes all 13**
(injective; verified at `p=7`, and the expert confirmed the same at `p=19` in
`μ_13⊂F_{19¹²}`). Neither nontrivial mode can vanish at a non-identity `t` (that would
force `t=σt=σ²t`, impossible for a 3-element orbit).

Two hypotheses separate cleanly:
- **"A mode preserves orientation given the point"** — true, with the algebraic reason
  above: `A_j` is computed from the *marked* value `t=e(P,Q)`, which requires the actual
  point.
- **"The invariant trace canonically recovers orientation"** — **false**: three distinct
  points `P, ψP, ψ²P` share one trace. The trace gives `A_j³` (a symmetric function of the
  cubic, hence a function of `S`); the **cube root** — the orientation — is exactly what it
  drops.

The useful next experiment this isolates: whether a *geometric* frame computed independently
of the pairing can **predict the resolvent's phase** under `P↦ψP` — a tighter frame-to-target
link than another orbit-equality test.

## Q3 — `ψ=[ω]` vs integer `[λ]`: the identification is a level-13 accident

On `G₁[ℓ]` the geometric CM map `ψ=[ω]` and integer multiplication `[λ]` (with `λ` an
integer lift of the CM eigenvalue mod `ℓ`) **agree point for point** — no amount of
sampling on that one line at that one level tells them apart. Yet they are different
endomorphisms of `E`. Two cheap discriminators (verified):

- **Same level, other line.** `ψ` acts on `G₁` by `λ₁=3` and on `G₂` by `λ₂=9=λ₁^{−1}`
  (`λ₁λ₂≡1`, `λ₁+λ₂≡−1 mod 13`: the two primitive cube roots). Since `λ` has order 3,
  `λ₁≠λ₂`, so one nonzero `G₂` point already shows `ψ≠[3]`.
- **Same map, other level.** Fix the integer lift `a=3` *before* changing level. `ω−a≠0`,
  so `ψ=[a]` can hold at a prime `ℓ'` only if `ℓ' ∣ N_{K/Q}(ω−a)=a²+a+1`. For `a=3` that
  norm is **exactly 13** (`3³−1=2·13`, so `3` is a primitive cube root of `1` only mod
  `13`). Hence `ψ=[3]` holds **only at level 13**. A second split prime off that list
  falsifies the identification — verified on `toy(13,7)` (`ℓ'=7`), whose CM eigenvalue is
  `[2]≠[3]` (`3³≡6≢1 mod 7`).

This is the archive's orbit-relation-vs-geometric-locus distinction made operational: a
finite graph on one line at one level can fit the data perfectly while identifying the
*wrong* global correspondence. `ZilberPink` supplies the vocabulary (a special locus vs an
accidental fit); the norm `a²+a+1` supplies the concrete falsification.

## Deferred — the priority cross-level, two-eigenspace experiment

The decisive experiment this points to (heavier, needs a second split level on the **same**
curve via extension torsion): fix a single proposed **frame quantity and its transformation
law before looking at the second level**; check it on **both Frobenius lines** (`G₁,G₂`) and
then at a **different split `ℓ`**, tracking the two resolvent phases `A_1,A_2` separately.
A failure on the other line exposes a scalar surrogate; a failure at the other level exposes
a fitted congruence. Survival on both, with the phase predicted from independent frame data,
would be a genuine candidate CM correspondence. (Another exhaustive run on `G₁[13]` cannot
provide that evidence — same line, same level.) Recorded as the next step; the cheap
discriminators above are the preconditions it must already pass.

> **End-note (deferred experiment done — see [39](39_same-curve-resolvent-phases.md)).**
> The expert ran the cross-level, two-eigenspace experiment on the *same* curve (level 19
> works on `toy(7,3)` without changing it: Frobenius `X²+5X+7` has roots `5,9 mod 19` of
> order 9, 19-torsion over `F_{7⁹}`, pairing values in `F_{7³}`, so embedding degree 3).
> Two outcomes:
>
> 1. **The resolvent phase law is cross-level covariant — it survived.** With the marked
>    geometric control `x(ψP)/x(P)=η` fixed in advance, `mode_j(e(ψP,Q))=η^{ej}·mode_j(e(P,Q))`
>    held for every nonzero point on **both** Frobenius lines at **both** levels 13 and 19.
> 2. **Q2's injectivity does NOT generalize — correction.** The claim here that `A_1` is
>    injective on `μ_ℓ` is a **level-13 / embedding-degree-12** fact, not universal. At
>    level 19 (degree 3) each mode lies in a **1-dimensional `σ`-eigenspace over `F_7`**, so
>    it takes at most 7 values on the 18 nonzero inputs (observed `A_1,A_2 → 7,6`
>    distinct), and `A_1` even **vanishes** on some non-identity inputs. So a nonzero mode
>    still distinguishes representatives *within* an orbit (phase law), but a prescribed
>    mode can vanish and **neither mode alone labels points across orbits** at a general
>    split level. The degree-12-only injectivity remains open.
>
> One piece stays open: note 39's control used the marked geometric `x`-coordinate, while
> the repo's canonical Eisenstein/CF frame takes base-field coordinates and the
> second-level points have extension-field coordinates — an independent phase prediction
> from the CF frame still needs a specified **extension-field frame construction**.
> **Now closed at the eigenspace level — see [40](40_line-frame-content-ideal-predicts-phase.md):**
> the resolvent phase is predicted from the **content ideal** `(ℓ, π−r)` of an integral
> frame (`Frame.line_frame`), no eigenline dlog and no marked coordinate. A faithful frame
> of an individual extension point stays open.

## Reproducible example

```python
from draft import Curve, TorsionNavigator

E = Curve.toy(7, 3); p, ell = E.p, E.order               # y^2=x^3+3 /F_7, #E=ell=13, k=12
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); eta = F.embed(z3)
psi = lambda P: None if P is None else (eta * P[0], P[1])
scal = lambda T, P: next(t for t in range(ell) if EC.mul(t, P) == T)
lam1 = scal(psi(g1), g1); Q = g2
sig = lambda t: t ** (p ** 4)
t_of = lambda a: nav.weil(EC.mul(a % ell, g1), Q) if a % ell else F.one()
Aj = lambda j, t: t + eta**((-j) % 3)*sig(t) + eta**((-2*j) % 3)*sig(sig(t))
S = lambda a: Aj(0, t_of(a))

# Q1: addition dies -- identical trace inputs, two outputs; only the orbit sum survives
reps = (1, lam1, lam1*lam1 % ell)
assert S(reps[0]) == S(reps[1]) == S(reps[2])
assert len({S((1 + r) % ell) for r in reps}) == 2
assert S(1)*S(1) == sum((S((1 + r) % ell) for r in reps), F.zero())

# Q2: resolvents carry orientation; trace cannot
for j in (0, 1, 2):
    for a in range(1, ell):
        t = t_of(a)
        assert Aj(j, sig(t)) == eta**(j % 3) * Aj(j, t) and sig(Aj(j, t)**3) == Aj(j, t)**3
assert len({S(a) for a in range(ell)}) == 5 and len({Aj(1, t_of(a)) for a in range(ell)}) == ell

# Q3: psi=[3] on G1, [9] on G2; N(omega-3)=3^2+3+1=13 => identification is level-13-local
assert scal(psi(g2), g2) == 9 and lam1 == 3 and lam1**2 + lam1 + 1 == ell and (lam1**3 - 1) % ell == 0
print("addition dies on the quotient; orientation needs the point; psi=[3] is a level-13 accident")
```
