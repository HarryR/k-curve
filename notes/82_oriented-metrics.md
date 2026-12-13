# Oriented Hurwitz metrics, the frame star and chord slopes

[Note 81](81_hurwitz-cell-actions.md) follows a word on an exact lift.
How much of the lift can we forget and still follow the word? Four
squared lengths suffice to transport its Hermitian Gram matrix through
every Eisenstein move. Applied to a chord direction, they give the slope.

## One pair of readings

For $q=u+vi$ with $u=a+bw$, $v=c+dw$, put $X=N(u)+N(v)$ and $D=ad-bc$.
Expanding the Hamilton coordinates gives

$$
h_-=N_H(u+vi)=X-D,\qquad h_+=N_H(u-vi)=X+D.
$$

The sign change reverses the Gaussian generator while fixing $w$.
Quaternion conjugation would preserve the norm. The mean of the readings
is $X$ and half their difference is the signed area $D$. Both depend on
the chosen lift. From [Note 06](06_torus-subfield-decomposition.md),
the cyclotomic norm is $X^2-3D^2$. Multiplication by $U=1+\zeta_{12}$
sends $(X,D)$ to $(2X-3D,2D-X)$, hence

$$
(h_-,h_+)\longmapsto(4h_- - h_+, h_-).
$$

The 24 vertices split evenly between $(1,1)$ and $(1,3)$.
For an action $A$, compare $h_\pm\circ A$ to both original forms.
Four basis values and six pair sums fix all the coefficients by
polarization. This tests equality on the whole lattice.

| Family | Preserves both | Exchanges them | Preserves only $h_-$ | Neither output matches either input form |
|---|---:|---:|---:|---:|
| Full 24-cell group | 24 | 0 | 1,128 | 0 |
| Frame star | 2 | 2 | 0 | 8 |

The two star preservers are $\pm I$. The exchangers are $\pm\sigma_1$.
Point negation also exchanges the forms. The eight other star elements
still preserve or reverse $D$ according to their determinant.

For the GLV word starting at $(34,26)$ over $\mathbb F_{79}$ we get

| Step | $h_-$ | $h_+$ | $D$ | Evaluated pair on curve |
|---|---:|---:|---:|---|
| Start | 21 | 7 | −7 | yes |
| $R_w$ | 21 | 49 | 14 | no |
| $T$ | 14 | 42 | 14 | no |
| $R_w$ | 14 | 42 | 14 | no |
| $R_j$ | 14 | 14 | 0 | no |
| $L_w$ | 14 | 14 | 0 | no |
| $L_w$ | 14 | 14 | 0 | yes |

The last three rows give a direct counterexample to deciding curve
membership from a shell pair. In fact $L_w$ preserves the entire Gram
matrix below, so even the four readings cannot decide membership.

## Two more readings recover the Gram matrix

Take $T(u,v)=(v,v-u)$. Its determinant is one, so $D$ stays fixed.
Measure $h_-$ at $Tq$ and $T^2q$ and add $D$ to each. Together with
the initial mean we obtain

$$
X_0=A+B,\quad X_1=B+C,\quad X_2=C+A,
\qquad (A,B,C)=(N(u),N(v),N(v-u)).
$$

Solve by $A=(X_0+X_2-X_1)/2$, $B=X_0-A$, $C=X_1-B$.
The cross term $s=\bar u v$ has trace $X_0-C$ and $w$ coefficient $D$, so

$$
s=\frac{X_0-C+D}{2}+Dw,\qquad
G=\begin{pmatrix}A&s\\\bar s&B\end{pmatrix}.
$$

The consistency relation is $N(s)=AB$. For a column acted on by an
Eisenstein matrix $M$, the new Gram matrix is $\bar M G M^t$.
`StarProfile.transport` uses this identity to follow the entire mixed
word without reconstructing either limb. Common multiplication by a
unit disappears from $G$. For $u\ne0$ the ratio $v/u=s/A$ survives.

## A secant through two curve points

Apply the measurements to the **direction** of a line. For distinct
affine points take $(u,v)=(\xi(x_Q-x_P),\xi(y_Q-y_P))$, lifting the
field differences after subtraction. For doubling use $(2y_P,3x_P^2)$
before lifting. The nearest Eisenstein lift has norm at most $p/3$
by the hexagonal covering radius, so $A$ is invertible mod $p$ whenever
the horizontal difference is nonzero. For arbitrary unreduced lifts
check invertibility separately.

With $P=(34,26)$ both secants below have $(h_-,h_+)=(15,29)$, $A=3$
and $B=19$. The trace of $s$ changes sign.

| $Q$ | $h_-(Tq)$ | $h_-(T^2q)$ | $s$ | Slope | $P+Q$ |
|---|---:|---:|---|---:|---|
| (9,69) | 25 | 9 | $8+7w$ | 52 | (54,40) |
| (12,54) | 43 | 27 | $-1+7w$ | 49 | (64,5) |

```python
from draft import Curve, StarProfile
from draft.cell import J, TAU

E = Curve.toy(79, 3)
P, Q = (34, 26), (9, 69)
profile = StarProfile.chord(E, P, Q)
m = profile.slope(E)
x = (m*m - P[0] - Q[0]) % E.p
y = (m*(P[0]-x) - P[1]) % E.p
assert (x, y) == E.add(P, Q) == (54, 40)

# On E x E the inverse shear adds directly by the group law.
assert (J*TAU).inverse().point_pair(E, P, Q) == ((x, y), Q)
```

These two uses of addition have different inputs. The inverse shear
uses group addition internally. The profile method needs the joint
coordinate differences and the original point coordinates to locate
the third intersection. It gives no addition law on separate point
profiles. Vertical lines give the identity and have no finite slope.
Inputs at infinity are handled before forming a profile.

Run `python3 -c 'from draft.demo import exercise_cell, exercise_metrics; exercise_cell(); exercise_metrics()'`
to replay the trace and the exhaustive addition comparisons on the
curves with $(p,b)=(79,3)$ and $(7,1)$.
