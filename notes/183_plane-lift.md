# Can a lift preserve the missing scalar-plane direction?

[Scalar plane](182_scalar-plane.md) · [Paired jets](168_jet-lowering.md) ·
[Principal logarithm](180_signature-direction.md) · [Toolkit](../draft/plane_lift.py) ·
[Checks](183_code/lift.py)

On the 97-point curve, fix $d=3$ and take a step $(3,1)$ from $(7,0)$.
The visible point stays at $[7]G$. After 97 such steps we are back at
the same point **and** the same scalar-plane position. A counter kept
modulo $97^2$ reads 97. This difference between a function of position
and a state carried along the walk determines which diagrams commute.

## Three separate requirements

Use $V=\mathbb F_N^2$ with adapted coordinates $(t,e)=(s-de,e)$ and
$π(t,e)=([t]G,O)$. Take the source curve over $\mathbb F_p$ of order
$N≠p$, and its companion over $\mathbb F_N$ of order $p$. The paired
jet at depth $h$ has split coordinates $((P,u),(R,k))$ with formal
digits $u$ modulo $p^h$ and $k$ modulo $N^h$. Write $L_h$ for lowering,
$S_h$ for the zero-digit torsion section and $T$ for truncation.

| Question | Equation |
|---|---|
| Does a plane encoding lower to the right point? | $L_h F_h=π$ |
| Can it be constructed from the quotient alone? | $F_h=f_h∘π$ for some $f_h$ |
| Do adjacent depths encode the same state consistently? | $T F_{h+1}=F_h$ |

The canonical choice $F_h=S_h∘π$ satisfies all three. It forgets $e$.
Any section depending only on the point has this same limitation.

## Classification at a fixed depth

Require $F_h$ to preserve addition and lower to $π$. Every vector in
$V$ is killed by $N$, so each kernel digit must also be killed by $N$.

* In the source kernel $N$ is invertible. Thus $u=0$.
* In the companion kernel the possibilities are precisely the multiples
  of $N^{h-1}$. Dividing by this factor gives a linear functional on $V$.

Consequently every such encoding has the form

$$F_h(t,e)=\big(([t]G,0),(O,N^{h-1}(a t+b e))\big),\qquad a,b∈\mathbb F_N.$$

There are $N^2$ choices. Exactly $N$ factor through the quotient
($b=0$). The other $N(N-1)$ are injective. In particular $a=0,b=1$
stores the supplied fibre coordinate directly. No inverse scalar
calculation is used. An encoding with $a≠0$ may require a supplied
$t$ to construct even though mathematically it factors through the
point when $b=0$.

The common CM action multiplies the visible label and the order-$N$
subgroup of the opposite kernel by the same residue (note 168).
Every choice above respects that simultaneous scaling. Equivariance
alone cannot choose a calibration. The companion affine point stays
at infinity in this experiment. The same argument works with the
two sides exchanged.

## Why the tower changes the answer

At level $h+1$ all additive companion digits are multiples of $N^h$.
Truncation to level $h$ kills every one. Therefore

$$T F_{h+1}=S_h∘π$$

for **every** additive lift from the fixed finite plane. Any compatible
family extending indefinitely has zero extra digits at every depth.
For a finite tower only the very top can retain them. This argument
uses cyclic additive kernels with reduction as transition map. The
toolkit implements both actual jet levels. The general statement is
about the corresponding cyclic tower, independent of higher jet formulas.

For $(s,e)=(10,1)$ on the 97-point example the distinction is visible
without any long walk.

| Encoding | Level one | Level two | Level two reduced |
|---|---:|---:|---:|
| Torsion section | 0 | 0 | 0 |
| Additive plane encoding with $a=0,b=1$ | 1 | 97 | 0 |
| Least representative of $e$ | 1 | 1 | 1 |

The last row is compatible as a set map. Its defect under addition
appears at $96+1$. The plane returns zero while the lifted sum is 97.

## A compatible additive construction with memory

Enlarge the source to $V_h=\mathbb F_N×ℤ/N^hℤ$ with coordinates
$(t,w)$. Map to the original plane by $e=w\bmod N$, $s=t+de$.
Define

$$M_h(t,w)=\big(([t]G,0),(O,w)\big).$$

This preserves addition and satisfies
$T M_{h+1}(t,w)=M_h(t,w\bmod N^h)$. Its lowering is still $π$ on the
reduced plane. Each level above one adds one independent base-$N$
digit. For the running step $(0,1)$ in these coordinates, $w=e+Nk$
with $0≤e<N$ records the number $k$ of complete turns modulo $N^{h-1}$
from a zero start. A different starting phase or stride must be accounted
for. Reconstructing $w$ afresh from $e$ erases the completed turns.

The same additive counter has a multiplicative representation
$(1+N)^w\bmod N^{h+1}$. The extra precision digit matters. By note
180, the principal logarithm of the base has valuation one, so the
power retains exactly $w\bmod N^h$. This is a chosen arithmetic
encoding of a supplied count. It is not a measurement of past motion
from the affine endpoint.

## Reproduction

Run `python3 -Werror -m notes.183_code.lift`. The small-pair checks
enumerate the allowed kernel elements, compare complete fibres,
traverse a full hidden loop and verify the principal-unit representation.
Both orders on each of 13/7 and 97/79 are tested. On both sides of the
four named k1 pairs, sampled actual jets test additivity, lowering,
truncation, CM scaling and carries at levels one and two. At fixed
depth, encoding uses a scalar multiplication and jet arithmetic
polynomial in the bit length. Enumerating fibres is confined to the
small tests.
