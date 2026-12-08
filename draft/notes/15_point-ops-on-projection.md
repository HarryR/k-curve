# Which point group-ops act on the scalar-field projection: only the CM-linear ones

> **Verified** (per-curve, `#E ≈ 65 287` and `#E ≈ 4 190 677`, identical). Supports
> `curve.py` (`scalar_ev`, `lift`, `phi`), `frame.py` (`Frame.from_xy`). Harness:
> `experiments/projection_ops.py`. Continues
> [14_two-projections-structure.md](14_two-projections-structure.md).

## Question

Apply an elliptic-curve group operation to points — negation, `φ=[ω]`, doubling,
`P+Q`, `[2]P−Q`, … — and ask what operation it induces on the points' **scalar-field
projection**, in the note-14 channels:

- `s_x, s_y` (note 11, the `λ`-evaluation of the coordinate lifts);
- content `c = scalar_ev(s)` (note 12, the `F_ℓ` scale);
- slope `d = scalar_ev(A)/scalar_ev(C) ∈ P¹(F_ℓ)` (note 12, scale-free direction).

For each relation and channel we fit, **exactly over `F_ℓ`** (Gaussian elimination
mod `ℓ`), an `affine`, a `quadratic`, and (single-input, on the slope) a `möbius`
law; a genuine law fits on a handful of samples and verifies on **all** held-out
samples (match `= 1.000`). A shuffle-controlled bitwise GBT grind backs it up.

## Result

| relation | `s_x` | `s_y` | `c` | slope `d` |
|---|---|---|---|---|
| `neg` `(x,y)↦(x,−y)` | **`s_x`** (id) | **`−s_y`** | scrambled | **`−d`** |
| `phi=[ω]` `(x,y)↦(βx,y)` | **`λ·s_x`** | **`s_y`** (id) | scrambled | **`λ·d`** |
| `dbl`, `trp` | none | none | none | none |
| `add`, `sub` | none | none | none | none |
| `dbl_sub`, `dbl_add` | none | none | none | none |

**The CM-linear maps act affinely; nothing else acts at all.** `neg` and `φ=[ω]`
are linear on the lift vector `(ξx, ξy)` (negation is `−1`; `φ` is carry-free
multiplication by `ω`, so `lift(βx)=ω·lift(x)`), and `scalar_ev` is a ring hom, so
they descend to explicit affine/scaling maps — with `φ` acting as **multiplication by
the GLV eigenvalue `λ`** on both `s_x` and the slope. Every additive combination
(`dbl`, `add`, `[2]P−Q`, …) fits **no** affine, quadratic, or Möbius law on any
channel, and the GBT grind finds **no** output bit predictable above the shuffle
control. The additive group law is a higher-degree rational map in the coordinates and
the minimal-norm `lift` is not a ring homomorphism, so no low-degree action survives
the projection (cf. note 11's end-note: the curve relation does not transport to `λ`).

The **content `c` is scrambled even by the linear maps** at the affine level — but its
*multiplicative character* is not: the structured GBT recovers `χ_2(content)` as
predictable under `φ` (since `φ=×λ` shifts every character, `χ_m(λ·v)=χ_m(λ)+χ_m(v)`).

This is the projection-level face of the `blind_ops` morphism theorem (every
dlog-blind point op is affine `q=αp+r`, `α∈⟨λ⟩·{±1}`): here `⟨λ⟩` is realised as the
powers of `φ` (`×λ`) and `{±1}` as negation, and *only* that CM-affine skeleton
appears on the projection.

### The binary corpus and the Kummer test

The GBT grind uses a **structured binary corpus** — small-domain *atoms* of each
decomposition (power-residue characters `χ_m` for every `m∣ℓ−1`, the `S₃`/`j=0`
indicators, CF-address residues, raw-rep small moduli), one-hot expanded, plus
cross-input equalities — **not** integer-bit slices of the field element (those carry
no field structure). On this corpus `neg`/`φ` light up on exactly the character atoms;
the additive ops stay dark. We also tested the **Kummer symmetric pair** — the
symmetric functions `s_x(P+Q)±`/`×s_x(P−Q)` as targets — and it is **also null**: the
biquadratic symmetry lives in the `F_p` x-coordinates, and `lift∘scalar_ev` does not
carry it across the `±` pair into `F_ℓ`. So the additive null is robust to both the
richest structured features and the symmetric-pair hypothesis.

## Reproducible example

```python
import sympy
from sympy.ntheory.residue_ntheory import sqrt_mod
from draft import Curve, Frame

E = Curve.j0(65539, 11)                        # prime-order j=0 curve, #E = 65287
assert sympy.isprime(E.order)
ell, sev, lam = E.order, E.scalar_ev, E.glv_lambda()

def chan(P):                                   # note-14 channels of a point
    x, y = P
    A, C = Frame.from_xy(E, P).slope
    dC = sev(C)
    d = None if dC == 0 else sev(A) * pow(dC, -1, ell) % ell
    return sev(E.lift(x)), sev(E.lift(y)), d    # (s_x, s_y, slope)

gx = next(x for x in range(1, E.p)
          if pow((x**3 + E.b) % E.p, (E.p - 1)//2, E.p) == 1)
G = (gx, sqrt_mod((gx**3 + E.b) % E.p, E.p))
P = E.mul(12345, G)

sx, sy, d = chan(P)
nx, ny, nd = chan((P[0], (-P[1]) % E.p))        # neg
fx, fy, fd = chan(E.phi(P))                     # phi = [omega]

assert (nx, ny) == (sx, (-sy) % ell)            # neg: s_x->s_x, s_y->-s_y
assert nd == (-d) % ell                         # neg: d -> -d
assert fx == lam * sx % ell                     # phi: s_x -> lambda * s_x
assert (fy, fd) == (sy, lam * d % ell)          # phi: s_y->s_y, d -> lambda * d
print("neg and phi act affinely on the projection; phi = multiplication by lambda")
```

## Scope

`ℓ = #E` prime, `λ` exists (`gcd(π.b, #E)=1`). No discrete log is used — all channels
and fits are polylog, so the harness runs on genuinely large curves (confirmed to
`ℓ ≈ 4.19M`). The null for the additive ops is robust: it survives the exact
affine/quadratic/Möbius battery, the full structured binary corpus, **and** the
Kummer symmetric-pair test. The CM-affine skeleton (`neg`, `φ=×λ`) is the only part of
the point group that transports through the coordinate projection into `F_ℓ`.
