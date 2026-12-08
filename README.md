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

## What the code does

| Area | Entry points | What you can do |
| --- | --- | --- |
| Points and lattice navigation | [`Coordinate`](draft/coordinate.py), [`Net`](draft/net.py), [`Frame`](draft/frame.py), [`Topograph2D`](draft/topograph.py) | Lift coordinates into Eisenstein integers, evaluate elliptic nets, navigate exact frames, or work with the $x$-only descent tree. |
| Curves, extensions, and twists | [`Curve` and `Twist`](draft/curve.py), [`ExtensionCurve`](draft/extension.py), [`Family`](draft/family.py) | Compute orders and group structure, embed and recover base-field points, realize sextic twists and torsion points, and explore the BN254 and BLS12-381 parameter families. |
| Cyclotomic torus and Gaussian frames | [`Torus` and `Z12`](draft/torus.py), [`GaussFrame`](draft/gauss.py), [`QuarterTurnTwist`](draft/quarter_turn.py) | Compute torus fixed-point groups, round-trip Gaussian frames, and convert between quadratic-twist points and quarter-turn fixed pairs. |
| Torsion, pairings, and orbit arithmetic | [`ExtensionCurve`](draft/extension.py), [`TorsionNavigator`](draft/symplectic.py), [`CMTrace`](draft/cmtrace.py) | Solve the Frobenius quadratic modulo a prime and split torsion points when it has two distinct roots. Evaluate Weil and Tate pairings, or use the XTR trace ladder on $G_1$. All three oriented Fourier modes recover the pairing value. The navigator's torsion-coordinate decoder uses a toy-scale discrete-log table. |

`Frame` stores the continued-fraction word and the exact lattice scale.
`point.frame().navigator()` keeps that scale and carries the matrix needed to
compose moves. Applying a move and its inverse recovers the original frame.
`.xy()` checks that the resulting lattice vector evaluates to a point on the curve.
[`Move` and `Navigator`](draft/navigation.py) · [`Frame`](draft/frame.py)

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

The self-test exercises point conversions, lattice navigation, extension
arithmetic, torsion projections, twists, torus fixed points, and GLV reduction
of known scalars.

```sh
python3 -m draft.demo
```
