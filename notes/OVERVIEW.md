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

## Round trips and recovery

```mermaid
flowchart LR
    P["Marked curve point"] <--> F["Exact frame: word and scale"]
    P -->|pair against the fixed dual| T["Pairing value"]
    T <--> A["Ambient Fourier modes"]
    A <--> M["Native XTRModes"]
    M -->|drop the two weights| S["XTRTrace"]
    S -->|factor the orbit cubic| O["Unordered target orbit"]
    S -->|supply one nonzero native weight| M
```

Other checked round trips include base-point embedding and restriction;
Gaussian framing in the marked quadratic model; and the quadratic twist
point and its quarter-turn fixed pair. The field model or curve marking
is part of each conversion. The return arrow for a base point is defined
only on base-field points. [Extension points](../draft/extension.py) ·
[Quarter-turn fixed pairs](../draft/quarter_turn.py)

- A canonical CF direction with its exact scale gives the lifted point.
  Keeping only the direction drops the scale. The $x$-only topograph
  retains the abscissa and identifies the two signs of the ordinate.
  [Frames](../draft/frame.py)
- Ambient and native trace coordinates round-trip in the same marked
  field model. The full modes preserve the pairing value. A trace alone
  gives its unordered Frobenius orbit, with a singleton for the identity.
  One retained nonzero weight can complete the other when the identity
  $A_1A_2=S^2-3\iota(S)$ applies. [Trace recovery](55_aligned-trace-product.md)
- For a nondegenerate fixed dual, pairing with it is injective on its
  source line. The code has no efficient reverse point map. The scalar
  coordinate decoder uses a toy discrete-log table. [Torsion coordinates](../draft/symplectic.py)

## Two faces: moves and transforms

Every piece is a navigation **move** (49) or a harmonic **transform** (51): the frame's
root-of-unity star + the nonlinear **CF descent** (transfer operator, 50); the torus's
`U=π` **Hecke-angle** rotation (23/46/47) and `U=1+ζ` **Pell** automorphism (24); the
**pairing** Heisenberg transform crossing `G₁↔G₂` with its CM resolvent `CMTrace`.

Encode the Frobenius coefficients themselves as a CF direction to make two of
these operations explicit. Folding modulo four gives the sextic phase of a
four-torsion rank defect. Multiplication by an Eisenstein prime on the same
directions has the prime's Hecke angular phase as an eigenvalue on angular
observables. [Note 59](59_cf-frobenius-residue-and-sextic-modes.md) ·
[Note 60](60_cf-angular-action-and-phase-statistics.md)

The mod-two fold explains a strong near-terminal phase signal shared
by matched prime and composite norms.
[Note 61](61_partial-cf-fold-and-terminal-phase.md)

The real CF transfer operator extended by that fold has a negative
leading phase eigenvalue in finite grids. Rational words and both
norm cohorts show the corresponding sign alternation over five lags.
[Note 62](62_cf-fold-spectrum-and-hecke-moments.md)

Point-operation order gives an exact obstruction to addition on a
reduced frame. For a supplied prefix and scale, the missing-digit
solver derives bounds from canonical height and the lift cell.
Adjacent swaps give reversible moves on the catalogue of valid point
frames. [Note 63](63_point-operations-and-reduced-frames.md) ·
[Note 64](64_exact-cf-gap-recovery.md) ·
[Note 65](65_cf-digit-swaps-and-hidden-scalars.md)

The joint Fourier moment on additive triangles measures phase
coherence on whole toy point groups. [Note 66](66_joint-fourier-phase-on-additive-triangles.md)

Projective residues give exact multi-level jumps for a supplied
catalogue of CF blocks. The later experiments test whether public
labels learned from seeds can route new group descendants and whether
local transition sets remain selective through two child moves.
[Note 67](67_sparse-projective-residue-trees.md) ·
[Note 68](68_routing-seed-generated-descendants.md) ·
[Note 69](69_local-residue-transitions.md)

For a seed-generated radix tree, a Semaev polynomial gives an exact
exclusion for signed source branches after checking the remaining
candidates. In the pairing target, a geometric interval product gives
a single whole-block emptiness test. Its evaluation cost still grows
with the interval. [Note 70](70_exact-block-exclusions.md)

Canonical lift boxes can be enumerated locally around seeds. On toy
radix trees, transporting their occupied cells through a whole block
gives a selective certified cover. Replacing intermediate images by
entire cells or using a single coordinate envelope loses selectivity.
[Note 71](71_lift_region_transport.md)

A known-scalar anchor inside a lift box gives signed relative offsets
from fixed-dual pairing ratios. Bounded lookup finds the shortest
cover for a proposed stride or certifies that the length cap excludes
it. A square-root length cap yields fourth-root lookup work for a
small supplied box and stride set. [Note 72](72_anchored_strided_covers.md)

For signed lifts on a common model, the reduced denominator records how
many cubic folds or doublings occurred once the corresponding local
pole is present. Its forced factor tightens the rational reconstruction
window. Adding a known integral offset converts that pole into a
congruence against the offset, giving an exact split on the lift where
offset disks separate. Applying this to a public reduction still
requires a certified height window for the translated family.
[Note 73](73_cubic-fold-denominator-orders.md),
[Note 74](74_reconstruction-with-a-denominator-factor.md),
[Note 75](75_translating-a-folded-lift.md)

The signed local window is a translated formal neighborhood. Its first
displacement digit persists through the cubic folds, and two registered
local residues turn relative sextic parity into an exact shell decision.
A shared quartet resolves this parity after joint phase alignment. Equal
signed public seeds can still have opposite local residues.
[Note 76](76_shared-frame-sign-window.md)

The relative sextic phase acts explicitly on the first two ternary
digits. For a signed public query, a match to a shifted, registered
orbit can certify both digits under a coefficient bound. With a fixed
number of shifts and square-root-sized seed families, such matches
cover at most square-root-inverse density. [Note 77](77_two-digit-shared-frame-routing.md)

A compressed point label has a structural restriction under two affine
child moves on a prime line. For a relative label, exact selectivity
can instead be tested by asking whether its fibers preserve the branch
template. The signed and sextic frames give different answers at
successive levels. [Note 78](78_which-object-to-frame.md)

A signed carry across a balanced cubic block separates unchanged
descendants from those crossing a translated boundary. An aligned
unit shift has sublinear boundary size. A low-digit sibling shift
crosses the whole block on the lift. [Note 79](79_carries-and-block-boundaries.md)

Allowing every unit orientation at every digit leaves at most seven
terminal carries per balanced word. The recursive tree then has bounded
mean width at constant load. Its first explicit orbit table still needs
storage times initial probes proportional to at least the covered size.
[Note 231](231_recursive-support.md)

The [AUTOS row rotation](../AUTOS.md#row-rotation-and-pairing-targets)
carries the oriented fold through the ternary tower. After the seed
layer each extra power of precision on the lift resolves one further
turn. For nonzero seed disks the supports nest, so a single choice of
occupied base per orbit works across upper levels after finite reduction.
[Note 232](232_frame-tower.md)

Swapping the entries of one column between folds while keeping the
translation mark fixed isolates the following block's translation.
Two synchronized starts then read the sum and difference of two turns.
An ordinary endpoint can lose the distinction even for every start.
[Note 233](233_marked-swap.md)

For independent starts and turn words, the information an ordinary
endpoint gives about the word equals the entropy gained over the start.
A compact lift bound explains when a synchronized displacement and
a recorded swap distinguish every generated history.
[Note 234](234_marked-observations.md)

Given both column labels, the outer turn fixes a residue class for the
period shift. Two short intervals then select at most one lift per turn
on the compact examples. Reading its history takes linear work in the
depth. The toy point reader spends linear setup in each column order.
[Note 235](235_compact-history.md)

After removing the recorded turn, division by three places a compact
parent near one of three centers on the common torus. Two rounded
column positions suffice to select the next turn. Repeated readings
under doubling can distinguish every point in a column.
[Note 236](236_turn-cells.md)

On a single marked line a signed orbit of six seeds gives constant
coverage at suitable depths. One scalar trit excludes a whole branch,
and the signs of the three rotated errors force both wrong branches
out. The public angular readings tested still leave ambiguous buckets.
[Note 237](237_sparse-turns.md)

The signed CM subset sums give three hexagons in the public CF slope plane.
Their relative sixth harmonics measure handedness and compose along cubic
folds. Whether they constrain a scalar branch remains open.
[Note 80](80_chirality-of-cm-subset-sums.md)

The [feature extractor catalogue](feature_extractors/README.md) indexes the observations in Notes 71–80 by representation and by the evidence each requires.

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
