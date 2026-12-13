# Recovering motion from observations

[Motion](../draft/motion.py) acts on ordinary points by
$g(P)=[u]P+T$ with $u\in\mu_6$. [ChordMotion](../draft/chord_motion.py)
uses the same arithmetic on the centered coordinates of [Note 89](89_orientation-and-strides.md).

## What the endpoints determine

For a pure translation the displacement from $P$ to $R$ is $R-P$.
Writing $D(P,R)$ for that motion gives

$$
D(R,S)D(P,R)=D(P,S),\qquad D(P+A,R+A)=D(P,R).
$$

Products apply the right operand first. A nontrivial rotation has point-dependent
displacement $g(P)-P=([u]-1)P+T$. The methods below take an optional
observation point and default to the group origin, so the default
displacement equals the offset $T$.

| Method | Reading |
|---|---|
| `g.displacement(at=P)` | Group difference between the image and source |
| `g.frame(at=P)` | Canonical Eisenstein CF word and exact scale |
| `g.quaternion(at=P)` | Hurwitz encoding of the canonical displacement lift |
| `g.metrics(at=P)` | Both oriented squared lengths of that lift |
| `g.symmetries(at=P)` | CM units fixing the displacement |

At zero displacement the frame is the identity, the quaternion and metrics
are absent, and all six units stabilize the displacement. These quantities
describe the net group difference. A path, a step count and a winding
number are extra information. In particular the lift is taken **after**
elliptic subtraction, which differs from subtracting lifted affine coordinates.

## Recovering an unknown unit

One correspondence $P\mapsto R$ admits the six hypotheses
$(u,R-[u]P)$. A second $A\mapsto B$ imposes $[u](A-P)=B-R$.
If consistent, the surviving units form a coset of the stabilizer of
$A-P$. More observations intersect those constraints. A repeated source
may give no new information, a nonzero two-torsion difference is fixed
by negation, and a nonzero point with abscissa zero is fixed by the cubic
rotation. Thus two correspondences do not guarantee a unique answer.

```python
from draft import Curve, Motion

E = Curve.toy(79, 3)
P, R = E.point(22, 12), E.point(30, 71)
A, B = E.point(17, 27), E.point(12, 54)
t = Motion.between(P.frame(), R.net())
assert t.offset == (47, 39) and t.metrics() == (21, 23)
assert t.inverse()(R) == P.xy()
assert len(Motion.candidates(P, R)) == 6
assert Motion.candidates(P, R, (A, B)) == (t,)
assert Motion.from_correspondences((P, R), (A, B)) == t
assert Motion.between(P.xy(), R.xy(), curve=E) == t
```

Use elements from the same curve object, or raw coordinate pairs with
`curve=E`. The group identity is `None`. Application returns raw points.
`from_correspondences` raises ValueError for inconsistent or ambiguous
observations. Use `candidates` when retaining all hypotheses.

## Changing the observer

For $U=P+H$ the same physical motion becomes
$U\mapsto[u]U+T+H-[u]H$. Conjugate with `g.in_chart(chart)` and
return with `.to_motion()`. A pure translation keeps its offset.

```python
from draft import ChordChart, ChordMotion, ChordState, Curve, Motion

E = Curve.toy(79, 3)
chart = ChordChart.at(E, (25, 67))
t = Motion.between((22, 12), (30, 71), curve=E)
start, end = ChordState(71, 1), ChordState(64, 0)
assert ChordMotion.between(chart, start, end) == t.in_chart(chart)
assert t.in_chart(chart).on_slopes(0, 71) == (4, 64)
options = ChordMotion.translations(chart, 71, 64)
assert {g.offset for g in options} == {(47,39), (50,5), (50,74), (47,40)}
```

Two slope observations lift to centered pairs $\{\pm U\}$ and
$\{\pm V\}$. The translations are the distinct differences $\pm V\pm U$.
A slope with no rational intersection gives an empty result. A vertical
line is encoded by `None` in a slope argument.

Run `python3 -m notes.90_code.relative` for the [exhaustive comparison](90_code/relative.py).
On the order-97 example, all 6,400 ordered projective slope pairs give
the following counts, including empty fibers.

| Distinct translations | Pairs |
|---:|---:|
| 0 | 3,999 |
| 1 | 1 |
| 2 | 96 |
| 3 | 48 |
| 4 | 2,256 |

The 48 three-way cases are repeated split slopes. Their displacements
are the identity and the two opposite differences. The experiment also
checks a curve with rational two-torsion and mixed motions on secp256k1.
