# From the 24-cell and the frame star to Eisenstein navigation

The Eisenstein-linear symmetries of the Hurwitz 24-cell together with
the frame star generate **all of** $GL_2(\mathbb Z[\omega])$. Two short
words give the elementary shear and point negation. A third gives GLV.
The steps of these words can leave the affine curve even when the
composite acts on every point.

Run the trace and the finite checks from the project root.

```sh
python3 -c 'from draft.demo import exercise_cell; exercise_cell()'
```

## The lattice and its 24 vertices

Use $w=(-1+i+j+k)/2$ in Hamilton's quaternions and write
$q=u+vi$ with $u,v\in\mathbb Z[w]$. The basis $1,w,i,wi$ spans the
Hurwitz order. For doubled Hamilton coordinates $(r,x,y,z)$ of common
parity the inverse is

$$
u=\frac{r+y}2+\frac{y+z}2 w,\qquad
v=\frac{x-z}2+\frac{y-z}2 w.
$$

Transport $q$ to $u+iv$ in the commutative ring $S=\mathbb Z[\zeta_{12}]$.
Then $L_w(q)=wq$ and $J(q)=R_i(q)=qi$ implement the two commuting
scalar actions, with $\zeta_{12}$ acting by $-L_wJ$.
The [implementation](../draft/cell.py) stores the four image columns
in the power basis of $S$. Two actions compare equal exactly when they
agree everywhere. A single test vector could hide a stabilizer.

The unit shell consists of the eight signed coordinate vectors and the
sixteen half-integral sign choices. The action $q\mapsto aqb$ for two
units gives $24^2/2=288$ rotations. The two choices $(a,b)$ and
$(-a,-b)$ coincide, and these exhaust the ambiguity since a quaternion
commuting with every quaternion is real. Adding the cosets obtained by
quaternion conjugation, swapping $i,j$, and doing both gives 1,152
distinct maps by enumeration. Each permutes the vertices. This exhausts
the symmetries since the image of 1 has 24 choices and its stabilizer
permutes the three remaining orthogonal axis pairs by signed permutations,
giving at most $24\cdot 3!\cdot 2^3$ maps.

| Restriction on a cell symmetry $A$ | Count | Consequence |
|---|---:|---|
| None | 1,152 | Transport the exact lattice vector through either frame |
| $AL_w=L_wA$ | 72 | Eisenstein matrix and CM action on a pair of points |
| $AJ=JA$ | 96 | Gaussian-linear matrix |
| Both | 12 | Cyclotomic multiplication by $A(1)\in\mu_{12}$ |

The counts follow from testing the four columns for each symmetry.
The 72 are exactly the products of left Eisenstein units and arbitrary
right Hurwitz units, since these already give $6\cdot24/2$ distinct
commuting maps. Commuting with both scalars implies linearity over $S$,
so the image of 1 determines the map.

## Mixing the two finite groups

Use the [frame star](04_faithful-frame-resolution.md) generators
$T(u,v)=(v,v-u)$ and $S_1(u,v)=(v,u)$. Here $T$ is Frame.tau,
distinct from a scalar CM endomorphism. Of its twelve star elements,
only $\pm I$ permute the entire 24-cell. Yet

$$
JT=\begin{pmatrix}1&-1\\0&1\end{pmatrix},\qquad
R_{-i}S_1=\operatorname{diag}(1,-1).
$$

Thus repeating a two-step word gives $(u-nv,v)$ for any integer $n$.
The second word induces point negation, whereas $T^3=-I$ negates both
limbs and leaves the slope unchanged.

For GLV the right multipliers in the Eisenstein basis are

$$
R_w=\begin{pmatrix}w&-1\\0&w^2\end{pmatrix},\qquad
R_j=\begin{pmatrix}1+w&w\\w&-1-w\end{pmatrix}.
$$

Multiplying yields $R_jR_wTR_w=\operatorname{diag}(w^2,w)$, so

$$
L_w^2 R_j R_w T R_w=\operatorname{diag}(w,1).
$$

Conjugating the shear by this diagonal matrix gives the shear with
entry $-w$. Products and inverses give every entry in $\mathbb Z[w]$.
Swapping axes gives the other shear direction, and the two diagonal
identities and swaps supply every unit on either axis. Euclidean row
reduction now gives every unimodular Eisenstein matrix. This proves the
generation claim and explains why mixed words can have infinite order.

## Replay the word

`word` takes steps in time order. For ordinary operator products the
rightmost operator acts first. In particular $R_bR_a=R_{ab}$.

```python
from draft import Curve, Frame, Hurwitz, LatticeAction
from draft.cell import LEFT_W, SIGMA, TAU
from draft.hurwitz import HI, HJ, HW

R = LatticeAction.right
phi = LatticeAction.word(R(HW), TAU, R(HW), R(HJ), LEFT_W, LEFT_W)
neg = LatticeAction.word(SIGMA, R(-HI))
action = neg * phi

curve = Curve.toy(79, 3)
f = Frame.from_xy(curve, (34, 26))
q = Hurwitz.from_eis_coords(*f.vector)
z = q.to_z12()
assert action(q).to_z12() == action.z12(z)
assert action.frame(f) == action.navigator(f.navigator()).node()
assert action.gaussian(z.gauss_frame()).vector == action.z12(z).gauss_coords()
assert action.frame(f).xy() == (53, 53)
assert action.inverse().frame(action.frame(f)) == f
```

| Step | Evaluated limbs mod 79 | On curve |
|---|---|---|
| Start | (34, 26) | yes |
| $R_w$ | (27, 45) | no |
| $T$ | (45, 18) | no |
| $R_w$ | (8, 19) | no |
| $R_j$ | (71, 8) | no |
| $L_w$ | (34, 45) | no |
| $L_w$ | (53, 26) | yes |
| $S_1$ | (26, 53) | no |
| $R_{-i}$ | (53, 53) | yes |

The trace keeps the lift throughout. Reducing and lifting again can
change the vector. Coordinate, Net and the x-only topograph are read
at on-curve steps. Gaussian frames here encode the cyclotomic vector.
They do not assert that its Gaussian components are extension-curve points.

The navigator carries a basis $F$. The action sends it to $AF$ and
keeps the scale. Navigator.apply instead composes on the right, $FM$.
To implement the same operation there one needs $M=F^{-1}AF$.

## Two points versus two coordinates

For an Eisenstein-linear action, `action.point_pair(curve, P, Q)` treats
each entry $a+bw$ as $[a]+[b]\phi$ and uses group addition. Every step
of the displayed word makes sense on $E\times E$, including inputs at
infinity. The composite sends $(P,Q)$ to $(\phi(P),-Q)$.

On the [quarter-turn twist](29_quarter-turn-twist-is-the-coupling.md)
$R_j$ commutes with diagonal Frobenius $F$ and anticommutes with $J$.
It therefore maps $\ker(1-JF)$ to $\ker(1+JF)$. The demo verifies the
orientation change on a quartic-field pair and recovers the twist point.
This flips the Gaussian action while preserving the Eisenstein action.
It supplies no exchange of the two CM eigenspaces of one curve.
