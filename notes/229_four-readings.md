# Can a pairing trace orient four squared lengths?

Use the [four Hurwitz readings](82_oriented-metrics.md) of the canonical
affine lift of a point $P$. Call this profile $H(P)$. Fix a nonzero
second-line point $Q$ as in [note 225](225_toy-pairings.md) and put

$$S_d(P)=\operatorname{Tr}_{\mathbb F_{p^k}/\mathbb F_{p^d}}e_r(P,Q),
\qquad d\mid k.$$

On the 79/97 pair, $(H(P),S_1(P))$ identifies every affine point on
each curve. This tests **all** affine points, beyond the synchronized
doubling walk. An explicit identity flag completes each group. The
product of these two representations therefore distinguishes all
$97\cdot79=7663$ paired rows.

## Why only a few candidates remain

The four readings determine the Gram matrix of the Eisenstein lifts
$u,v$ of $x,y$. If $x\ne0$, reducing $\bar u v/N(u)$ gives the slope
$t=y/x$ in the coordinate field. The canonical lift has
$0<N(u)\le p/3$, so this denominator is invertible. The candidate
abscissas solve

$$x^3-t^2x^2+b=0.$$

For $x=0$, solve $y^2=b$ instead. The existing
[StarProfile.points](../draft/cell.py) checks each candidate's exact
profile. At most three candidates remain. Compare their traces only
where the profile is ambiguous.

## A collision from the worked rectangle

On the 79 side, $C_A=(25,67)$ and $(57,39)$ give the same four
readings $(30,14,55,39)$. Their traces are 35 and 20 in the tested
orientation. This resolves the choice even though the four readings
alone lose it. The full signed Hurwitz vector already retains the lift.

| Base $p$ | Subgroup $r$ | Affine subgroup points | Distinct profiles | With base trace |
|---:|---:|---:|---:|---:|
| 79 | 97 | 96 | 90 | 96 |
| 97 | 79 | 78 | 78 | 78 |
| 7 | 13 | 12 | 6 | 6 |
| 13 | 7 | 6 | 6 | 6 |
| 19 | 13 | 12 | 12 | 12 |
| 37 | 13 | 12 | 12 | 12 |
| 43 | 13 | 12 | 12 | 12 |
| 103 | 97 | 96 | 96 | 96 |
| 727 | 241 | 240 | 240 | 240 |

On the 7 side all nonidentity target values form one Frobenius orbit.
The base trace is always $-1=6$. Retaining the trace into
$\mathbb F_{7^2}$ distinguishes all twelve points together with the
profile. The counts at degrees $1,2,3,4,6,12$ are $6,12,12,12,12,12$.

## What is available on the return path?

The representation takes a profile **and** a trace. A bare pairing
value supplies the trace. It does not come with the profile. To obtain
a reverse conversion using this construction we still need to produce
the profile from target-side data, or carry it through the operation.
The Gram matrix transports linear operations on lifted coordinate
vectors. Elliptic addition and target multiplication require a separate
compatibility argument. Recovering an affine point also leaves the
common tick as a separate question.

[Reproduce the enumeration](229_code/profiles.py) with
`python3 -Werror -m notes.229_code.profiles`. The test walks each
subgroup alongside the corresponding powers of the target generator,
checks the inverse profile candidates, and independently pairs the
ambiguous points.
