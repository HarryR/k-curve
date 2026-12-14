# Lowering and the two arithmetic extensions

[First jets](167_affine-jets.md) · [Local operations](../draft/affine_jet.py) ·
[Paired operations](../draft/jet_cover.py) · [Checks](168_code/lowering.py)

For $E/\mathbb F_p$ of order $q$ and its companion $F/\mathbb F_q$
of order $p$, take the lifted models from note 167. Write
$J_E=\widetilde E(\mathbb Z/p^2)$ and $J_F=\widetilde F(\mathbb Z/q^2)$.
Both have order $pq$. The implementation uses Teichmüller coefficients
by default and permits either coefficient offset.

## Lowering versus splitting

Lowering $L_E$ reduces both affine coordinates modulo $p$. All points
in the formal kernel reduce to infinity. Let $S_E$ denote the unique
prime-to-$p$ torsion section. Then
$$
L_ES_E=1,\qquad S_EL_E=\widehat\pi.
$$
The latter is a projector. For arbitrary lifts $X,Y$,
$L_E(X+Y)=L_E(X)+L_E(Y)$, and $S_E$ also preserves addition.
In the toolkit `torsion(P)` or `join(P)` implements $S_E$.
The earlier `lift(P, dx)` prescribes an x digit, a different section.

The invariant differential $dx/(2y)$ identifies the formal kernel with
the additive field. For $P=(x,y)$ and $S_E(P)=(X_0,Y_0)$,
$$
\operatorname{join}_E(P,t)=(X_0+2ypt,\ Y_0+3x^2pt)\pmod{p^2}.
$$
Consequently `split` recovers $P$ by lowering and $t$ by dividing
$(X-X_0)/p$ by $2y$ in the residue field. The sign convention measures
the input minus the torsion lift. In particular the x-digit-zero
section has kernel digit **minus** the tangent reading in note 167.

Above infinity the identity is `None`. A nonzero element is
`FormalJet(t)`, with projective coordinates $(-pt:1:0)$ and local
parameter $-X/Y=pt$. When two affine lifts reduce to opposite
points their sum can lie here. Compare the first lift with the negative
of the second in the same chart to get $(X_1-X_2)/(2yp)$, cancelling
$p$ before inverting $2y$. The formal group adds digits because
quadratic terms vanish modulo $p^2$.

These operations give exact group coordinates
$$
J_E\simeq E(\mathbb F_p)\times\mathbb F_p^+,
\qquad
J_F\simeq F(\mathbb F_q)\times\mathbb F_q^+.
$$
The splitting into torsion and kernel is intrinsic. The numerical digit
uses the stated differential. Model changes reducing to the identity
as in note 167 preserve this digit since they move both the input and
its reference section together.

## A single command on four components

Write $X=(P,a)$ and $Y=(R,k)$ in split coordinates. A common command
$z$ acts as $z$ on $J_E$ and $\bar z$ on $J_F$. If
$(v,w)=(z\bmod(\pi-1),z\bmod\pi)$ in the cover orientation, then
$$
X\longmapsto([v]P,wa),\qquad
Y\longmapsto([w]R,vk).
$$
Indeed the tangent multiplier on $E$ evaluates $\omega$ at $\beta$,
the companion's conjugated scalar eigenvalue. The other side exchanges
these roles. Thus the single integer CRT tick with residues $(v,w)$
acts on each lifted group exactly as the paired command.

| Command | Outer extension | Inner extension |
|---|---|---|
| $\pi$ | $(P,0)$ | $(O,k)$ |
| $1-\pi$ | $(O,a)$ | $(R,0)$ |
| $2\pi-1$ | $(P,-a)$ | $(-R,k)$ |
| $[2]$ | $(2P,2a)$ | $(2R,2k)$ |

In particular the common reflection fixes the outer affine point while
reversing its kernel digit. The two projectors add to identity and
their product vanishes. These statements hold for arbitrary lifted
pairs, including pairs whose digits were chosen independently.

## Which maps use the marks?

With fixed marks $G$ on $E$ and $H_F$ on $F$, each extension maps
bijectively to the same point product by
$$
(P,a)\mapsto(P,[a]H_F),\qquad (R,k)\mapsto([k]G,R).
$$
These maps preserve addition and intertwine the common CM action.
The marks choose the images of tangent unit 1. Scaling either mark by
a nonzero scalar preserves the same commuting laws, so these laws alone
do not determine the calibration.

For two arbitrary affine points, `JetCover.lift` returns
$((P,0),(R,0))$. It preserves addition and lowering returns $(P,R)$.
For supplied labels $k,a$, `from_address` instead constructs
$(([k]G,a),([a]H_F,k))$. Either single extension then yields the full
point pair. Together the two digits recover the original address modulo
the period. `address` verifies this consistency and rejects mismatches.
Only $pq$ of the $(pq)^2$ possible lifted pairs have this property.

Passing from a single outer extension $(P,a)$ to the matching inner
extension requires the label $k$ of $P$ to fill its kernel. A chosen
generator fixes the meaning of that digit. Computing it from an
arbitrary point remains the discrete-log question. In particular any
additive map from the outer base group alone to the inner one has
trivial image because $\gcd(p,q)=1$.

## Worked example on 97/79

```python
from draft import Eis, JetCover, SeededWalk

C = SeededWalk(3).cover
J = JetCover(C)
H = Eis(6, 3)
V = J.lift(C.marks)
assert J.lower(V) == C.marks
assert J.outer.split(V[0]) == ((50, 5), 0)

X = J.from_address(Eis(1))
assert J.lower(X) == J.lower(V)
assert J.outer.split(X[0]) == ((50, 5), 1)
Y = J.move(X, H, Eis(1))
assert Y == J.add(J.act(H, X), X)
assert J.outer_points(Y[0]) == J.inner_points(Y[1]) == J.lower(Y)
assert J.lower(Y) == C.motion(H, Eis(1))(C.marks)
assert J.address(Y) == H + 1
```

| Address | Labels | Outer lift mod $79^2$ | Inner lift mod $97^2$ | Lowered pair |
|---|---|---|---|---|
| 1 | (1,1) | (3052,2296) | (2814,7512) | (50,5), (1,43) |
| 2 | (2,2) | (4897,3959) | (7140,8403) | (78,9), (59,61) |
| $H$ | (14,13) | (1210,3227) | (5362,8465) | (25,67), (27,26) |
| $H+1$ | (15,14) | (527,4556) | (3788,5026) | (53,53), (5,79) |

`move` adds a translation encoded from its address. To stay on the
zero-digit section with an arbitrary affine offset, use
`J.add(J.act(H, V), J.lift(offset_points))`. Both conventions lower
to the same affine translation for the same offset points.

## Checks and cost

Run `python3 -Werror -m notes.168_code.lowering`. The script traverses
each of the 91 and 7663 states in each extension, verifies split/join,
the marked encodings, $H$ and reflection, and checks all sums for 91
states and four partners per state for 7663. Selected tests on both
extensions for the four named k1 parameter pairs use the cover's
automatically chosen marks and also test the standard outer generator.
Changing the model offset preserves the recovered digit.

Lowering takes a constant number of modular operations. Joining and
splitting use a CM projection with logarithmically many group operations.
Reading a marked point pair from one extension adds one scalar
multiplication. No label table is built by the toolkit.
