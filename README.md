# k-curves

k-curves is a Python research project on elliptic curves with complex
multiplication (CM). It studies curves of the form $y^2 = x^3 + b$ ($j = 0$)
over prime fields $\mathbb F_p$ with $p \equiv 1 \pmod 3$. The code in
[`draft/`](draft/) uses Eisenstein integers $\mathbb Z[\omega]$ to represent
points, compute curve and twist orders, and connect these calculations to
fixed points on a cyclotomic torus.

A recurring question is **what can you still compute when a representation
forgets information?** A continued-fraction direction and its exact lattice
scale together recover a lifted point. An $x$-coordinate identifies the pair
$\{P,-P\}$. A CM-orbit trace supports multiplication by a known scalar, and
computing the trace of a sum also needs the inputs' relative orientation.
Recovering an unknown scalar $m$ from $P = [m]G$ remains a discrete-log problem.

## Start with the notes

Read the [research overview](notes/OVERVIEW.md) for the connections between
lattice frames, CM torsion, pairings, and the rank-4 torus. The
[chronological notes index](notes/README.md) links the proofs, experiments,
and open questions to the relevant code.

| If you're interested in | Start here |
| --- | --- |
| How a continued-fraction address and lattice scale recover a point | [01 · Canonical addressing proof](notes/01_canonical-cf-proof.md) and [04 · Faithful frames](notes/04_faithful-frame-resolution.md) |
| How curve point counts connect to torus fixed points and sextic twists | [03 · Torus connections](notes/03_torus-connections-answers.md) and [25 · Explicit CM character](notes/25_grossencharacter-explicit.md) |
| How a quadratic twist gives quarter-turn fixed pairs | [29 · The quarter-turn twist](notes/29_quarter-turn-twist-is-the-coupling.md) |
| How Gaussian frames encode quadratic-extension points | [54 · Gaussian frames over the quadratic field](notes/54_surface-gaussian-frame-over-fp2.md) |
| How pairings and Frobenius describe the torsion module | [27 · Symplectic navigator](notes/27_symplectic-navigator.md) and [44 · Frobenius eigenlines](notes/44_f13-isogeny-volcano.md#core-promotion-this-note) |
| What survives CM-orbit compression | [37 · XTR trace ladder](notes/37_cm-quotient-ladder-is-xtr.md) and [55 · Aligned trace product](notes/55_aligned-trace-product.md) |
| How continued fractions carry Frobenius phase and how it relates to the Hecke angle | [59 · CF residue and sextic modes](notes/59_cf-frobenius-residue-and-sextic-modes.md) and [62 · Fold spectrum and Hecke moments](notes/62_cf-fold-spectrum-and-hecke-moments.md) |

## What the code does

| Area | Entry points | What you can do |
| --- | --- | --- |
| Points and lattice navigation | [`Coordinate`](draft/coordinate.py), [`Net`](draft/net.py), [`Frame`](draft/frame.py), [`Topograph2D`](draft/topograph.py) | Lift coordinates into Eisenstein integers, evaluate elliptic nets, navigate exact frames, or work with the $x$-only descent tree. |
| Curves, extensions, and twists | [`Curve` and `Twist`](draft/curve.py), [`ExtensionCurve`](draft/extension.py), [`Family`](draft/family.py) | Compute group structure and counts of rational torsion abscissae from Frobenius, embed base-field points, realize sextic twists and torsion points, and explore BN254 and BLS12-381. |
| Cyclotomic torus and Gaussian frames | [`Torus` and `Z12`](draft/torus.py), [`GaussFrame`](draft/gauss.py), [`QuarterTurnTwist`](draft/quarter_turn.py) | Compute torus fixed-point groups, round-trip Gaussian frames, and convert between quadratic-twist points and quarter-turn fixed pairs. |
| Torsion, pairings, and orbit arithmetic | [`ExtensionCurve`](draft/extension.py), [`TorsionNavigator`](draft/symplectic.py), [`CMTrace`](draft/cmtrace.py) | Solve the Frobenius quadratic modulo a prime and split torsion points when it has two distinct roots. Evaluate Weil and Tate pairings, or use the XTR trace ladder on $G_1$. All three oriented Fourier modes recover the pairing value. The navigator's torsion-coordinate decoder uses a toy-scale discrete-log table. |

`Frame` stores the continued-fraction word and the exact lattice scale.
`point.frame().navigator()` keeps that scale and carries the matrix needed to
compose moves. Applying a move and its inverse recovers the original frame.
`.xy()` checks that the resulting lattice vector evaluates to a point on the curve.
[`Move` and `Navigator`](draft/navigation.py) · [`Frame`](draft/frame.py)

For retained pairing traces, `cm.native_trace(P) ** m` runs the XTR ladder in
the fixed subfield. When the caller needs oriented target products, multiply
two values from `cm.native_modes()` on the same context and read the result's
`.trace` or `.to_pairing()`. [`CMTrace`](draft/cmtrace.py)

The same norm calculation links the curve and torus. If $`\pi`$ is the curve's
Frobenius, then $`\lvert E(\mathbb{F}_{p^n})\rvert = N(1-\pi^n)`$ in $`\mathbb Z[\omega]`$.
The norm in $`\mathbb Z[\zeta_{12}]`$ gives the square of that count, and the
torus returned by `Curve.torus()` has a fixed-point group isomorphic to two
copies of $`E(\mathbb F_{p^n})`$ for the $`n`$th iterate.
`fix_order(n)` returns the exact count of a finite fixed group, and
`fix_structure(n)` returns its nontrivial Smith invariant factors.

## Try it

From the repository root, install the dependencies in your Python environment.

```sh
python3 -m pip install mpmath sympy
```

Then run this example with Python 3.

```python
from draft import Curve

curve = Curve.named("secp256k1")
point = curve.generator()

assert point.net().xy() == point.frame().xy() == point.xy()
assert curve.torus().fix_order(2) == curve.order_over(2) ** 2

extension = curve.over(2)
extended_point = extension.embed(point.xy())
assert extension.from_gauss_frame(extension.gauss_frame(extended_point)) == extended_point
assert extension.to_base(extended_point) == point.xy()

ell = curve.order
assert extension.frobenius_eigenvalues(ell) == (1, curve.p % ell)
assert extension.eigen_components(extended_point, ell) == (extended_point, None)
```

For $p\equiv3\pmod4$, quadratic extensions default to $\mathbb F_p[I]/(I^2+1)$
with the basis $(1,I)$, so the tuple `(0, 1)` represents the chosen square root
of $-1$. Coefficient tuples from a different modulus require a basis conversion
before use in this model. [Gaussian field model](notes/54_surface-gaussian-frame-over-fp2.md#field-models-and-api-scope)

### Round trip through the Hurwitz lattice

On $y^2=x^3+3$ over $\mathbb F_{79}$, the point $(34,26)$ lifts to
$(u,v)=(3+2\omega,2-\omega)$. Its frame has scale $2-\omega$ of norm 7.
Keeping the full vector lets us recover that scale after changing bases.

[`Hurwitz`](draft/hurwitz.py) uses $\omega=(-1+i+j+k)/2$ and stores
**doubled** Hamilton coordinates. Expanding $u+vi$ gives
$(5+7i+j+3k)/2$. The corresponding cyclotomic element is
$u+iv=1+\zeta+2\zeta^2+2\zeta^3$ for $\zeta=\zeta_{12}$.

```python
from draft import Curve, Frame, Hurwitz, Z12, Zi

curve = Curve.toy(79, 3)
frame = Frame.from_xy(curve, (34, 26))
q = Hurwitz.from_eis_coords(*frame.vector)
assert q == Hurwitz(5, 7, 1, 3)
z = q.to_z12()
assert z == Z12(1, 1, 2, 2)
gaussian = z.gauss_frame()
assert gaussian.vector == (Zi(3, 2), Zi(1, 2))

back = Hurwitz.from_z12(Z12.from_gauss_frame(gaussian))
assert back == q
restored = Frame.from_vector(curve, *back.eis_coords())
assert (restored.word, restored.s) == (frame.word, frame.s)
assert restored.xy() == (34, 26)
```

The conversion preserves addition. For multiplication, `Hurwitz` uses
the Hamilton product. To apply the cyclotomic generator $\zeta=-\omega i$
to a quaternion $q$, use $-\omega q i$. Left multiplication by $\omega$
commutes with right multiplication by $i$, which sends $(u,v)$ to $(-v,u)$.

### Multi-step actions on the 24-cell and the frame star

[Note 81](notes/81_hurwitz-cell-actions.md) works through the GLV and negation words using [`LatticeAction`](draft/cell.py). Run the trace to see each quaternion, cyclotomic vector, Eisenstein pair, Gaussian pair and curve check.

```sh
python3 -c "from draft.demo import exercise_cell; exercise_cell()"
```

[Note 82](notes/82_oriented-metrics.md) follows the two oriented norms through these steps. `StarProfile.chord(curve, P, Q)` measures a secant or tangent, and `.slope(curve)` recovers its finite slope. Run `python3 -c "from draft.demo import exercise_metrics; exercise_metrics()"` for the addition checks.

[Note 83](notes/83_following-the-chord.md) starts from two independent point profiles. [`Chord.candidates`](draft/chord.py) finds their compatible lines, and `.follow()` carries each reflected sum into the next chord.

### Follow an oriented chord

[`ChordFrame`](draft/chord_frame.py) follows the ordered intersections through the star and quarter-turn actions. [Note 84](notes/84_oriented-chord-frame.md) derives the equivalent fixed-anchor walk using a slope and one branch bit. Export the full orbit, including each intermediate rotation, with `python3 -m notes.84_code.walk > chord-walk.csv`.

[Note 86](notes/86_centered-chord-chart.md) connects the walk to the x-only topograph. [`ChordChart.at(curve, Q)`](draft/chord_chart.py) converts slopes to centered abscissae and advances consecutive slopes by differential addition when the anchor has a rational half.

[Note 89](notes/89_orientation-and-strides.md) distinguishes the two double covers and uses [`ChordMotion`](draft/chord_motion.py) to compose translations, reversals and CM rotations. `ChordMotion.advance(chart, 17).on_slopes(previous, current)` returns the consecutive slopes ending 17 steps later.

### Recover relative motion

[`Motion`](draft/motion.py) recovers the pure translation between two points.
When a CM rotation is also possible, use correspondences to test all six units.

```python
from draft import Curve, Motion

E = Curve.toy(79, 3)
P, R = E.point(22, 12), E.point(30, 71)
t = Motion.between(P, R)
assert t.displacement() == (47, 39)
assert t(P) == R.xy() and t.inverse()(R) == P.xy()
assert len(Motion.candidates(P, R)) == 6
assert Motion.from_correspondences((P, R), ((17, 27), (12, 54))) == t
```

[Note 90](notes/90_relative-motion.md) covers displacement frames, changing
the chart and recovering all compatible translations from two slopes.
The endpoint difference does not give a step count in an arbitrary generator.

### Track visits above a point

[`TangentWalk`](draft/tangent_walk.py) tracks a marked CM action on a prime-order
curve with a transported tangent vector. It uses SymPy to obtain periods.
[Note 109](notes/109_torus-visits.md) explains the difference between a
recorded visit, its angular position and a tangent measurement.

```python
from draft import Curve, TangentWalk

walk = TangentWalk(Curve.toy(79, 3), (50, 5))
v = walk.at(96)
assert v == walk.from_phases(0, 18) == walk.at_slot(0, 6)
assert (v.point, v.visit, v.slot) == ((50, 5), 1, 6)
assert walk.coefficient(v.point, v.vector) == 10
```

### Carry the tangent on a companion curve

[`CompanionPair`](draft/companion.py) uses curves whose field sizes and group
orders are exchanged. Choose a companion generator `S` to represent the
tangent coefficient `a` by the point `[a]S`. [Note 110](notes/110_companion-curves.md)
works through doubling, orientation and returns to the same first point.

```python
from draft import CompanionPair, Curve, Eis

E, F = Curve.j0(79, 3), Curve.j0(97, 5)
pair = CompanionPair(E, F, (1, 43))
start = pair.encode((50, 5), 1)
H = Eis(6, 3)
assert pair.act(H, start, 96) == ((50, 5), (8, 56))
P, Y = pair.act(H, start, 98)
assert pair.add(start, start) == (P, F.phi(Y))
```

### Combine doubling with fixed translations

[`PairMotion`](draft/companion.py) composes paired CM actions with point
offsets. In `T * D`, doubling runs first. [Note 111](notes/111_doubling-and-translation.md)
shows how a rotation between two additions changes the projected trace.

```python
from draft import CompanionPair, Curve, Eis, PairMotion, W

pair = CompanionPair(Curve.j0(79, 3), Curve.j0(97, 5), (1, 43))
Z = pair.encode((50, 5), 1)
D, U = PairMotion(pair, Eis(2)), PairMotion(pair, W)
T = PairMotion(pair, offset=Z)
X = (T * D)(Z)
assert pair.project(D(X)) == pair.project((U * D)(X))
assert pair.project((T * D)(X)) == (25, 46)
assert pair.project((T * U * D)(X)) == (31, 22)
```

### Compare lattice labels with point measurements

[Note 112](notes/112_paired-domains.md) compares two ways of labelling the
same motion. The lattice transfer starts from a supplied scalar. The
tangent measurements use an affine reference and a point.

```python
from draft import CompanionPair, Curve

pair = CompanionPair(Curve.j0(79, 3), Curve.j0(97, 5), (1, 43))
assert pair.transfer_label(5) == pair.transfer_label(6) == 5
assert pair.label_preimages(5) == (5, 6)
assert pair.label_preimages(5, doubled=9) == (5,)

R, P = (50, 5), (32, 67)
assert pair.tangent_labels(P, R) == (25, 71)
assert pair.tangent_preimages((25, 71), R) == (P,)
```

### Normalize a measured frame

[`CarryFrame`](draft/carry_frame.py) uses triples of field readings from
one admissible labelling at a point and its next two doubles.
[Note 114](notes/114_local-normalization.md) explains the assumptions
and how to calibrate the reference triple.

```python
from draft import CarryFrame, Curve, Eis

frame = CarryFrame(Curve.j0(79, 3), (1, 2, 4))  # f(R), f(2R), f(4R)
readings = (13, 49, 19)                       # f(P), f(2P), f(4P)
assert frame.lift(readings) == Eis(6, 3)
assert frame.center(readings) == Eis(-5, -5)
assert frame.label(readings) == 36
```

### Project a marked address between the two tori

[Note 115](notes/115_nested-tori.md) and its [interactive view](notes/115_code/normal-transfer.html)
show how the scale and rotation of the two period bases select a companion
site and recover the centered address.

```python
from draft import CompanionPair, Curve, Eis

pair = CompanionPair(Curve.j0(79, 3), Curve.j0(97, 5), (1, 43))
site, centered = pair.project_address(Eis(6, 3))
assert (site, centered) == (Eis(5, 2), Eis(-5, -5))
assert pair.curve.ev(site) == 36
```

### Reading a transported tangent

[Note 116](notes/116_tangent-and-normal.md) pairs the tangent with the
direction of curve scaling. The reflected quaternion area gives the
transported coefficient and hence the three companion phases.

```python
from draft import CompanionPair, Curve, TangentFrame, TangentWalk

E = Curve.j0(79, 3)
pair = CompanionPair(E, Curve.j0(97, 5), (1, 43))
visit = TangentWalk(E, (50, 5)).at(193)
frame = TangentFrame(E, visit.point)
A, D = frame.areas(visit.vector)
a = TangentFrame.coefficient_from_dual(E, D)
assert a == 36 and frame.components(visit.vector) == (36, 0)
assert frame.components(frame.tangent) == (1, 0)
assert tuple(int(79*t) for t in pair.companion_turns(a)) == (35, 50, 64)
```

### Build both curves from the third torus

[Note 123](notes/123_inside-out.md) starts with an oriented Eisenstein
period. [EisensteinCover](draft/cover.py) constructs both curve models.
Keep the common address as the state and project whenever needed.
The marks below select the same frame as the earlier walks.

```python
from draft import Eis, EisensteinCover

cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
z = Eis(6, 3)
assert cover.labels(z) == (14, 13)
assert cover.points(z) == ((25, 67), (27, 26))
assert cover.points(z % cover.rho) == ((25, 67), (82, 92))
assert cover.points(cover.move(z, linear=z)) == ((78, 9), (38, 13))
```

### Keep both sums when an edge crosses a cell

[Note 125](notes/125_addition-through-the-cover.md) separates the
nearest inner label from the offset needed for ordinary inner addition.

```python
from draft import CoverState, Eis, EisensteinCover

cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
x = CoverState(36, Eis(1, 1))
assert cover.labels(cover.address(x)) == (14, 36)
total, carry = cover.add(x, x)
assert carry == Eis(1, 1)
assert cover.labels(cover.address(total)) == (28, 72)
assert cover.labels(cover.address(total.centered())) == (28, 49)
assert total.offset == 23
```

### Self-test

The self-test exercises point conversions, lattice navigation, extension
arithmetic, torsion projections, twists, torus fixed points, and GLV reduction
of known scalars.

```sh
python3 -m draft.demo
```
