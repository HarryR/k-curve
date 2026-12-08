# Overview: the quartic lattice, the marked curve, and what survives forgetting

A top-level **map** of the `notes/` corpus (the numbered notes are chronological;
this orients them). The headline is the **two linked objects**:

> The package links exact lattice frames, polarized CM torsion, and a doubled surface
> with a marked quarter-turn. Its point-side operators support faithful coordinate
> encoding, eigenspace identification, pairing evaluation, and arithmetic on CM-orbit
> traces. The inputs determine which operations survive compression: a trace suffices for
> known scalar multiplication; aligned products need relative orientation; recovering an
> **unknown additive index remains a discrete-log problem**.

The quartic lattice explains why the Eisenstein and Gaussian arithmetic fit together; the
marked CM curve and its pairing explain what those operations mean on points.

## The common coefficient lattice

Write `S = Z[ζ₁₂] = Z[ω][i]` — the rank-4 lattice behind `torus.py` (the real torus is
`(S⊗R)/S`). `Gal(Q(ζ₁₂)/Q)=(Z/2)²` has three order-2 subgroups, fixing three quadratic
fields. **They overlap** (pairwise intersection `Q`) and *generate* `S⊗Q`; they do **not**
direct-sum. Each is where one arithmetic engine lives:

```
S = Z[ζ₁₂] = Z[ω][i]    — common COEFFICIENT lattice (torus.py: Z12, Fix(Uⁿ), fix_order)
  fixed subfields of S⊗Q (overlapping; pairwise ∩ = Q; generate, not ⊕):
    Q(ω)   μ₆ finite   → FRAME        (frame.py)  — E(F_p) coordinates, split prime π
    Q(i)   μ₄ finite   → GAUSS FRAME  (gauss.py)  — a chosen F_{p²} model / the J-corner
    Q(√3)  Pell units  → dynamics only             — regulator log(2+√3) = toral entropy
                                                     (24); periodic CF path (50)
```

- **Frame — the `Q(ω)` corner.** A point of `E(F_p)` lifts through the degree-1 split
  prime `π∈Z[ω]` into `Z[ω]²`; `Frame` is its faithful datum (canonical prefix-closed CF
  **direction word** + exact **content scalar** `s`, `v=s·p`). `Navigator` carries the
  fold matrix and scale through a sequence of moves. Notes 04, 09, 40, 50.
- **Gauss frame — the `Q(i)` corner.** `Z[i]` is the Gaussian **suborder** of
  `S=Z[ω,i]` (not `=Z[ω][J]`). Torus *moves* (`Z12.gauss_frame`, `i` acting as the `μ₄`
  rotation on coordinates, 53) and extension-curve *points* in the Gaussian
  `F_{p²}` model (`ExtensionCurve.gauss_frame` and `from_gauss_frame`, 54).
- **`Q(√3)` — dynamics, no tree.** The Pell unit's regulator `log(2+√3)` is the torus's
  toral entropy (24). It is norm-Euclidean and Pell powering is efficient; what it lacks
  is an **equivariant section** from a finite residue field back into the order under the
  full unit group — an infinite unit group cannot inject into a finite `F×` (20). (Finite
  units, norm-Euclidean, and an equivariant section are **three separate** properties;
  this does **not** exclude a canonical tree under other choices — note 53's end-note.)

## Three point-side arrows — kept distinct

The geometric meaning splits into three maps that must not be conflated (or "crossing"
silently becomes a point map `G₁→G₂`, which we do **not** have):

1. **Pairing** — `P∈G₁ ↦ the character `Q↦e(P,Q)`` on `G₂` (`TorsionNavigator`, Weil/Tate).
   It *evaluates* a character; it is not a map to a `G₂` point.
2. **Quarter-turn `J`** — `(P,Q)↦(−Q,P)` on **two copies** `E×E` (the doubled surface).
3. **Gauss frame** — a faithful **coordinate encoding** in a chosen `F_{p²}` model.

(On the standard `G₂` line `J` is already `[π³]`, an existing operation — note 54's
end-note.) `CMTrace` is the order-3 CM resolvent of arrow 1: the XTR trace `A_0=S` plus
the modes `A_1,A_2` (34, 55).

## What survives forgetting the representative

The most informative organizing principle: **what can still be computed after forgetting
the scalar.** Scoped precisely to the operation each excludes:

- **known scalar** → the trace suffices: `trace_ladder` does `S([m]P)` in `O(log m)`
  (scalar-side GLV likewise takes a *known* scalar);
- **two oriented inputs** → aligned products need the relative orientation the nontrivial
  modes carry: `trace_of_sum` gives `S(P+R)` (55);
- **an unknown additive index** → **remains a discrete-log problem.** The point-side
  operators *evaluate characters* and *preserve orbit data* without recovering an unknown
  index; this is sharper than "the index is orthogonal to every transform." The API is
  honest about it: `TorsionNavigator.coords` decodes only via a **toy discrete-log table**
  (`symplectic.py`), usable at toy scale, not a polylog operation.

## Two faces: moves and transforms

Every piece is a navigation **move** (49) or a harmonic **transform** (51): the frame's
root-of-unity star + the nonlinear **CF descent** (transfer operator, 50); the torus's
`U=π` **Hecke-angle** rotation (23/46/47) and `U=1+ζ` **Pell** automorphism (24); the
**pairing** Heisenberg transform crossing `G₁↔G₂` with its CM resolvent `CMTrace`.

> **Note on the CF-depth constant (50).** The Pell *entropy* `log(2+√3)` is exact (both
> expanding conjugates of `1+ζ₁₂` have modulus `√(2+√3)`). A *periodic* CF path realizes
> that per-digit rate, and canonical depth is `O(log N)`; whether that path is
> **asymptotically extremal** is still open (note 50's test minimizes over single-digit
> transfer matrices, not admissible mixed products). The displayed bound needs its
> additive constant — e.g. word `[0,2]` has depth 2 while `log 4/log(2+√3)≈1.05`
> (`Frame.depth_bound` includes the `+1`, so it holds).

## The unifier: two linked objects

1. the **polarized CM torsion module** `(E[ℓ], e_ℓ, O_K, π)` — frame + `E(F_p)` + pairing,
   the **single-curve** world;
2. its **doubled surface module with the marked `J`** — torus + Gauss frame, the
   **quartic** world (`Res_{F_{p²}/F_p}E'`, 29).

The CM **Hecke Grössencharacter** ties the Frobenius component across primes (21, 23–25,
46–47). There is **no** established 1-to-1 of three subfields ↔ three transforms ↔ three
complexity classes; the subfields organize exact calculations inside the quartic order,
and that is the defensible claim.

## Operator inventory (`draft/`)

| module | operators | notes |
|---|---|---|
| `curve.py` | `lift`/`ev`, `scalar_ev`, `glv_lambda`, `twist`, `phi` | 11, 12 |
| `frame.py` | `Frame` (word+scalar, `D₆` star, `depth_bound`, `line_frame`) | 04, 40, 50 |
| `navigation.py` | `Move`, `Navigator`, exact inverse moves on a carried frame | 09 |
| `torus.py` | `Torus`/`Z12`, `fix_order`, `gauss_coords`/`gauss_frame` | 02–08, 52, 53 |
| `gauss.py` | `Zi`, `GaussFrame`, `address` (canonical CF), `lift_fp2` | 53, 54 |
| `extension.py` | pairings, `frobenius`/eigenlines, `moore_determinant` | 26, 42, 44 |
| `symplectic.py` | `TorsionNavigator` (`G₁⊕G₂`, Weil/Tate; `coords` = toy dlog) | 26, 27 |
| `cmtrace.py` | `trace`/`trace_ladder`, `modes`/`trace_of_sum`, `orbit_cubic` | 35, 37, 55 |

## Orientation snippet (one curve, every corner)

```python
from draft import Curve, Frame, Z12, TorsionNavigator, CMTrace

E = Curve.toy(7, 3)                                 # j=0, #E = ell = 13, k = 12
P = E.all_points()[0]
fr = Frame.from_xy(E, P); assert fr.xy() == P        # Q(omega): faithful point frame
U = Z12.from_omega(E.pi.a, E.pi.b)                   # the Frobenius move in the torus
g = U.gauss_frame()                                  # Q(i): Gaussian frame of pi's direction
nav = TorsionNavigator(E); cm = CMTrace(nav)         # pairing / symplectic E[ell]=G1(+)G2
S = cm.trace(nav.G)                                  # CM-orbit trace (one pairing)
assert cm.trace_ladder(S, 5) == cm.trace(nav.EC.mul(5, nav.G))   # known scalar: O(log m)
# one coefficient lattice Z[zeta12]: Q(omega)=frame, Q(i)=gauss frame, pairing/trace over E[ell]
```
