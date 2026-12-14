# Does the conic placement simplify motion?

[Conic frame](188_conic-frame.md) · [Tangent cover](101_tangent-cover.md) ·
[Relative addition](102_relative-addition.md) · [Toolkit](../draft/conic_motion.py) ·
[Checks](189_code/motion.py) · [Costs](189_code/cost.py)

**One trajectory suffices for all six orientations under doubling and
CM actions.** A fixed translation generally separates these trajectories.
The two-digit code is convenient at the ends of a chain. Inside the
chain, homogeneous field coordinates avoid repeated packing and inversion.

## The two parts of the motion

For a finite point on the split prime-order curves of note 188 write
$r=y^2/x^3$, $k=y/x^2$. Thus $x=r/k^2$, $y=r^2/k^3$, and
$bk^6=r^3(r-1)$. The earlier tangent chart has $c=3/r-2$ and $d=-2k$.
This is a change of coordinates on the same sixfold cover as note 101.

Let $P'$ be the new position. For finite inputs and outputs the marked
code satisfies

$$\frac{Z_G(P')}{Z_G(P)}
=T(k'/k)\big(1+p(r'-r)\big)\pmod{p^2}.$$

The mark cancels. Along a chain the orientation factors multiply and
the principal-unit offsets add. Both telescope, so a closed point loop
has code ratio 1. A transported tangent as in note 179 is separate state.

For a command commuting with the six units, rotating the starting
point rotates the entire path. Both $r'$ and $k'/k$ are constant on
each input orbit. Thus the same code ratio transports **all six**
starting codes in that orbit. Compute one representative path and
multiply its final point by the appropriate unit for each other start.
There is no need to know the scalar label of that representative.

## Direct updates

Put $H=9-8r$, $F=36r-27-8r^2$ and $D=4r-3$.
The doubling tangent gives $x'/x=H/(4r)$ and $y'/y=F/(8r^2)$.
For $τ=1-φ$ use the chord from $P$ to $-φP$, of slope
$2y/((1-β)x)$. Then $x'/x=-β^2D/3$. Substitution yields

| Operation | New $r$ | Multiplier $k'/k$ |
|---|---|---|
| Negation | $r$ | $-1$ |
| $φ$ | $r$ | $β$ |
| Doubling | $F^2/H^3$ | $2F/H^2$ |
| $τ$ | $rH^2/D^3$ | $(1-β)H/D^2$ |

These operations permute the finite nonidentity points under our
hypotheses, so the denominators do not vanish there. In particular a
known word in these commands evolves the invariant separately. The
order of these commuting commands can be changed. Also $τ^2=-3φ$.

### Removing inversions

Store $(R,K,Z)$ with $r=R/Z$, $k=K/Z$. Initialize directly from
$(y^2,xy,x^3)$ and reserve a separate identity state. Set
$H=9Z-8R$, $F=36RZ-27Z^2-8R^2$, $D=4R-3Z$. The actual updates are

$$
[2]:(R,K,Z)↦(F^2,2KFH,ZH^3),\qquad
τ:(R,K,Z)↦(RH^2,(1-β)KHD,D^3).
$$

The first and third entries never need $K$. The second is linear in
$K$. One inverse of $K$ suffices at final affine readout. In the
order-97 example the successive $r$ values from the mark under doubling
are $55,77,64,4,37,43,17,25,55$. After eight steps the orbit closes
while the point has moved to $-φG=(64,74)$. The code is 4527 instead of
1. Its orientation ratio is $-β$ in the underlying field.

## What breaks for translation?

Translation by $Q$ commutes with a rotation only when that rotation
fixes $Q$. If the anchor rotates as well, $u(P+Q)=uP+uQ$ restores
the symmetry. The fixed-anchor counterexample below uses the mark
$G=(50,5)$ on the order-97 curve.

| Start | $(r,k)$ | After adding $G$ |
|---|---|---|
| $3G$ | $(4,2)$ | $(64,66)$ |
| $8G$ | $(4,31)$ | $(17,55)$ |

Even the next invariant differs. More generally, if translation by
a nonzero mark descended to the sixfold quotient, its permutation of
the finite set would induce a permutation of the fibres. It would have
to preserve the only singleton, infinity. This rules out descent.

For a direct fixed translation, the homogeneous state gives Jacobian
coordinates $(X,Y,W)=(RZ,R^2Z,K)$. Apply the mixed chord with the
anchor in that chart. Convert the Jacobian result $(A,B,C)$ back by
$(B^2,ABC,A^3)$. This is inversion-free, including the separate branches
for infinity, doubling and inverse points. It uses both readings and
the conversion adds work. For repeated translation alone the familiar
$P+[n]Q$ remains available for a known count.

## Reproduce and interpret the cost

Run `python3 -Werror -m notes.189_code.motion`. This checks every
ordered input with a finite anchor on both sides of 13/7 and 97/79,
plus sampled points on both sides of four named k1 pairs. It checks
mixed walks and the common code ratio across all six orientations.

Run `python3 -Werror -m notes.189_code.cost` for local Python timings.
One run gave the following medians in milliseconds for 256 repeated
steps on secp256k1, including conversion from and back to affine points.

| Step | Affine | Jacobian | Conic |
|---|---:|---:|---:|
| Doubling | 3.76 | 0.69 | 0.86 |
| Norm three | 7.94 | 0.82 | 0.81 |
| Fixed translation | 3.54 | 0.99 | 1.47 |

Times vary by run. This compares direct loops with identical endpoints,
without packing at every step. There is no measured general advantage
over Jacobian arithmetic. The simplification is the separation of the
invariant and orientation for known commands. It gives neither an
unknown iteration count nor an additive scalar coordinate.
