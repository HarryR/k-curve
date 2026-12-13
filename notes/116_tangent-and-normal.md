# What the affine tangent adds to the three-phase normal

The affine tangent supplies a way to **read a transported companion**
from the reflected quaternion area. The construction uses the direction
that changes the size of the curve. When we recompute the canonical
tangent from a point alone, the same measurement always returns 1.

[TangentFrame](../draft/tangent_frame.py) · [Companion turns](../draft/companion.py) ·
[Experiment](116_code/tangent_normal.py)

## What is observable at a single point?

On $E_b:y^2=x^3+b$ write $V=(2y,3x^2)$ and $m=3x^2/(2y)$.
Use the split prime-order curves of [note 101](101_tangent-cover.md),
so the affine points have nonzero $x,y$ and the characteristic is above 3.

On $E_3/\mathbb F_{79}$ the 96 affine points have only 54 slopes.
There are 24 slopes with one point each, 24 with two and six with four.
For the visit at $HR=(25,67)$ there are four possibilities if only the
direction survives.

| Point | Slope $m$ | Intercept $y-mx$ | Change $V(m)$ |
|---|---:|---:|---:|
| (13,64) | 70 | 23 | 74 |
| (25,67) | 70 | 55 | 67 |
| (30,8) | 70 | 41 | 18 |
| (47,40) | 70 | 68 | 41 |

The whole tangent line locates its unique point of tangency. Substituting
the line gives a cubic with a repeated root, so two distinct points of
tangency are impossible. The slope also restores the six orientations
above the reading $c$ from note 101, since $d=-3/m$ and $(c,d)$
determine the point. The canonical vector itself gives $y=V_x/2$ and
$x=3(y^2-b)/V_y$.

There is also a differential form of the same observation. Apply the
derivation $V=2y\partial_x+3x^2\partial_y$ to the slope.

$$
V(m)=6x-2m^2=2\big(x(P)-x(2P)\big).
$$

Thus $m$ and its change along $V$ recover $x=(V(m)+2m^2)/6$ and
$y=3x^2/(2m)$. This is an algebraic derivative over the field. It
distinguishes projected points but is fixed once $P$ is known.

## The transverse direction supplied by scaling

Write $G=y^2-x^3$. A normal covector is $dG=(-3x^2,2y)$ and $dG(V)=0$.
Using the coordinate dot product to identify this covector with a vector
can be misleading in a finite field. On the companion $E_5/\mathbb F_{97}$,
the points $(78,18)$ and $(78,79)$ have slopes 22 and 75 with $m^2=-1$.
At both points the tangent is perpendicular to itself in that convention.

Instead take the derivative at $t=1$ of the coordinate scaling
$(x,y)\mapsto(t^2x,t^3y)$. It carries the curve constant $b$ to $t^6 b$.
The weighted Euler vector $W=(2x,3y)$ therefore satisfies

$$
\boxed{dG(W)=\det(V,W)=6(y^2-x^3)=6b.}
$$

This is a transverse direction on the family of curves. It need not be
orthogonal to $V$. The determinant never vanishes for the curves here.
For any ambient vector $U=aV+hW$ the coefficients are

$$
a=\frac{\det(U,W)}{6b},\qquad h=\frac{\det(V,U)}{6b}.
$$

When $h=0$, $a$ is the invariant tangent coefficient of
[note 107](107_tangent-walk.md). The distinction between carrying a vector
and recomputing it is visible even under the simplest symmetries.
The CM derivative sends $V(P)$ to $\beta V(\phi P)$ and the derivative
of negation sends it to $-V(-P)$. Evaluating $V$ afresh discards these
multipliers.

## A direct reading from the quaternion area

Use the [note 92](92_quaternion-area.md) lifts of each coordinate and
the [note 96](96_coordinate-potential.md) doubled convention. Write
$u=q(U)$ and $w=q(W)$ for the two Hurwitz quaternions. Form a **single**
oriented area from this pair of vectors, with the tangent first. This is
a different input from a sum of areas along a polygon.

$$
A=2\operatorname{ImVec}(\bar u w-\bar w u),\qquad
D=2\operatorname{ImVec}(u\bar w-w\bar u).
$$

Here $\operatorname{ImVec}$ takes the three actual Hamilton coefficients.
The factor 2 makes them integers. For $D=(D_i,D_j,D_k)$ in this basis,

$$
\boxed{a=-\frac{D_i+\beta D_j+\beta^2D_k}{24b}\pmod p.}
$$

To verify the formula, take the four Eisenstein limbs of each input in
order $(x_0,x_1,y_0,y_1)$. If $K_{ij}$ are the six minors of these two
rows, evaluating the two field coordinates gives

$$
\det(U,W)=K_{02}+\beta(K_{03}+K_{12})+\beta^2 K_{13}.
$$

Substitution of the Hamilton basis gives
$4\det(U,W)=-(D_i+\beta D_j+\beta^2D_k)$ using $1+\beta+\beta^2=0$.
The script checks the basis conversion symbolically and the direct
quaternion product numerically. The formula requires the indicated
ordering, basis and scale. A direction with its magnitude removed is
insufficient.

For a direct test, start at $R=(50,5)$ with $V(R)$. On the rational
points $H=3(1-\phi^2)$ acts by $[14]$, so $H^2R=2R=(78,9)$.
The derivatives give $13^2=11\pmod{79}$ along the first route and
$2$ along the second. Applying the formula for $D$ to the two vectors
$(40,33)$ and $(36,6)$ gives exactly 11 and 2. The endpoint, tangent
line and every further doubling of the endpoint agree. The transported
vectors distinguish the two routes.

## From the transported reading to the companion normal

For $U=aV(P)$, the extracted field element specifies $[a]S$ in the
marked companion. Write $s+t\omega=a/\Pi$ modulo the Eisenstein
lattice as in [note 115](115_nested-tori.md). The radial unit normal
in the three complex planes is

$$
\frac1{\sqrt3}\left(e^{2\pi i s},e^{2\pi i t},e^{2\pi i(s-t)}\right).
$$

The toolkit returns exact turns. For $\Pi=-7+3\omega$, the three
numerators are $(-10a,-3a,-7a)\bmod79$. On the
[paired walk](111_code/paired-winding.html), each row below has the same
point $(25,67)$, the same line $y=70x+55$, and $W=(50,43)$.

| Step | Observed $U$ | Doubled $D$ | $a$ | Turns in units of $1/79$ |
|---:|---|---|---:|---|
| 1 | (4,43) | (28,44,4) | 13 | (28,40,67) |
| 97 | (40,35) | (46,74,−2) | 51 | (43,5,38) |
| 193 | (5,34) | (−38,14,−14) | 36 | (35,50,64) |

Using the canonical $V=(55,58)$ would give $D=(28,8,4)$ and $a=1$
on all three visits. The transported reading 36 at step 193 agrees
with the centered partner from [note 114](114_local-normalization.md).
The line cannot tell us to choose that visit.

Over the full walk, every one of the 1,248 coefficients is recovered
and there are 13 distinct values above each affine point. The full
$(A,D)$ pair takes 1,245 distinct values. For example steps 114 and 738
share both areas at $(24,70)$ and $(24,9)$ with the same coefficient 21.
Two consecutive area pairs distinguish all 1,248 states in this example.
These are counts of observations on a known walk.

## Why the two six-coordinate spaces are different

There is a direct obstruction to a fixed real linear change of basis
from the canonical local areas to the marked source normal. Under point
negation the first two limbs of $V$ change sign, and the last two limbs
of $W$ change sign. Hence $K_{01},K_{23}$ are odd and the four mixed
minors are even. The odd part of any linear readout has dimension at
most two. The invertible change to $(A,D)$ preserves this bound.

On the source torus, negation conjugates all three phases. The odd
part contains three independent sine functions. For the 97-point
example their frequencies are $-11,-3,-8$ modulo 97 from $\bar\rho$.
They are nonzero and distinct up to sign, so orthogonality on the cycle
gives rank three. An affine offset cancels in the odd part as well.
The same argument applies to the companion grid with its own negation
and frequencies $-10,-3,-7$ modulo 79.

This rules out a direct linear identification on the marked source.
The construction above uses a field reduction and the transported
coefficient to reach a **companion** normal. It gives no point-only
formula for the source phase or the centered companion label.

## Reproduce

```sh
python3 -Werror -m notes.116_code.tangent_normal --example
python3 -Werror -m notes.116_code.tangent_normal
```

The checks include eight finite curves. The canonical area pair
distinguishes all 96 affine points of the main example. On
$E_2/\mathbb F_{67}$ the points $(66,1)$ and $(66,66)$ give identical
areas. Distinctness in the first example therefore needs its curve
qualification.
