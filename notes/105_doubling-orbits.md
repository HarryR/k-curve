# Two doubling orbits and one alternating walk

Run `python3 -Werror -m notes.105_code.orbits --example` to reproduce
the two polygons. Omit `--example` for the [full experiment](105_code/orbits.py).
We study multiplicative orbits under doubling. The
[translation walk](104_turns-and-doubling.md) instead adds a fixed step.

## Seeing the intermediate point

On $E:y^2=x^3+3$ over $\mathbb F_{79}$, let $Q=(25,67)$,
$P=4Q=(39,25)$ and $R=7Q=(50,5)$. The group has order 97.
Write $\phi(x,y)=(55x,y)$ and define two maps using point operations

$$
\Psi=\phi^2-\phi,\qquad H=3(1-\phi^2)=-\phi\Psi^3.
$$

From $\phi^2+\phi+1=0$ we have $\Psi^2=-3$ and $H^2=-27\phi^2$.
Here $\phi$ acts as $[35]$ on the rational group, so $\Psi=[26]$
and $H=[14]$. Since $14^2=2\bmod97$, **two applications of $H$ give one
doubling**. This equality depends on the rational group and the chosen
CM root. It is not an identity of endomorphisms over the algebraic closure.

Directly $\phi^2(P)-\phi(P)=(28,25)-(12,25)=R$. In the other direction
$H^5\Psi=1$ on this group. Starting at $R$ gives the following path.

| Applications of $H$ | Point | Relationship |
|---:|---|---|
| 0 | $(50,5)$ | $R$ |
| 1 | $(25,67)$ | $Q$ |
| 2 | $(78,9)$ | $2R$ |
| 3 | $(31,66)$ | $2Q$ |
| 4 | $(13,15)$ | $4R$ |
| 5 | $(39,25)$ | $P=4Q$ |

The order of 2 modulo 97 is 48. The square of $H$ having even order
48 forces $H$ to have order 96. Thus $H$ visits all nonidentity points
once. Taking alternate vertices gives exactly the two doubling orbits.

![Two rows of doubling steps joined by alternating half steps](105_code/orbits.svg)

The [diagram generator](105_code/diagram.py) computes the vertices from
$R$. It uses the [tangent coordinates](101_tangent-cover.md)
$c=1-3b/y^2$ and $d=-2y/x^2$. After 16 steps $H^{16}=[256]=-\phi$.
The large coordinate $c$ repeats while $d$ is multiplied by $-55=24\bmod79$.
At $R$ this changes $6$ to $65$. After 48 steps the point is negated,
and after 96 it returns. This separates the alternating choice of row
from the six possible orientations of a projected point.

## A geometric reading constant on each row

Use two coordinates of the **same** point to form a plane vertex
$V(X)=(c(X),c(\Psi X))$. Write $f$ and $g$ for the projected actions
of doubling and $\Psi$. Since $\Psi=-\phi(1-\phi)$, the latter is the
projected map for $\tau$ from note 101. Explicitly,

$$
f(c)=1-\frac{64(1-c)}{(4-3c^2)^2},\qquad
g(c)=1+\frac{3(1-c)(c+2)^2}{(3c-2)^2}.
$$

These maps commute. The projected action of $H$ is $g^3$, so its
square equals $f$ on the 16 marked affine projections. On this sample
$g^2=f^3$ too, since $\Psi^2=[-3]$ and $-3=2^{43}\bmod97$.

Let $c_i=f^i(c(X))$ and $r$ be its first positive return time. Form the
signed shoelace sum in the base field

$$
\mathcal A(X)=\sum_{i=0}^{r-1}
\left[c_i g(c_{i+1})-c_{i+1}g(c_i)\right].
$$

This is twice the algebraic area of the polygon in the $(c,g(c))$ plane.
The sign refers to the order in a determinant, with all arithmetic modulo
$p$. Reversing traversal negates it. Doubling cyclically shifts the
vertices and leaves the total unchanged. The diagram above shows the
$H$ walk, while these polygons pair the two rows using $\Psi$, with a
different alignment.

| Start | First vertex | Next vertex | Period $r$ | $\mathcal A$ |
|---|---|---|---:|---:|
| $P$ | $(70,67)$ | $(78,36)$ | 8 | $69=-10$ |
| $R$ | $(67,49)$ | $(36,57)$ | 8 | $10$ |

The two rows share no value of $c$. Their polygons have opposite nonzero
areas. Thus the area is an exact two-valued reading on this model, with
$\mathcal A(2X)=\mathcal A(X)$ and $\mathcal A(\Psi X)=-\mathcal A(X)$.
The second equality follows from the measured totals and the orbit
exchange. Commutation alone does not imply it. In particular the second
polygon need not be the reverse ordering of the first one.

Under $(x,y,b)\mapsto(s^2x,s^3y,s^6 b)$ the coordinate $c$ is unchanged.
The entire ordered polygon is therefore identical under a common
rescaling. Its calculation needs only $c$ and the field and uses $O(r)$
field operations and constant running storage if streamed. The script
keeps the vertices for inspection. Here $r=8$. In general $r$ can grow
with the group order. This does not establish a polylogarithmic test or
determine a position within a doubling orbit.

## Local readings versus an orbit reading

We labelled the two sets by direct doubling from $P$ and $R$. For each
measurement we counted points whose value is also taken somewhere on
the other orbit. A zero in the middle column means the value separates
the two sets in the sample. This may merely be an encoding of the whole
point. The last column counts models where the same test succeeds among
the 13 sixth-power rescalings of $b=3$.

| Measurement | Distinct values on $E_3$ | Points with cross-orbit ambiguity, out of 96 | Separating models, out of 13 |
|---|---:|---:|---:|
| Quaternion energy | 12 | 30 | 0 |
| Both oriented squared lengths | 70 | 18 | 0 |
| Norms of the two Eisenstein coordinates | 14 | 12 | 0 |
| Continued-fraction depth | 3 | 84 | 0 |
| Continued-fraction word without scale | 84 | 24 | 0 |
| Orientation $d$ | 54 | 72 | 0 |
| Projection $c$ | 16 | 0 | 13 |
| Quaternion area pair of $X\to2X$ | 96 | 0 | 13 |
| Sign of the four-point volume | 2 | 96 | 0 |
| Full signed volume | 16 | 0 | 12 |
| Polygon area $\mathcal A$ | 2 | 0 | 13 |

The volume uses the ordered lifts of $X,2X,2\Psi X,\Psi X$ in the
[determinant convention of note 93](93_signed-volume.md). The six curve
units act on the two Eisenstein coordinates by rotations and possible
negation of the second coordinate. They preserve the determinant. Scaling
between models and taking new minimal lifts can change it. All 78 nonzero
rescalings preserve $c$ and $\mathcal A$ at every point.

## Which features persist on other curves?

For every split prime $7\le p<2000$ test the first six powers of the least
positive primitive root as coefficients $b$. Keep prime orders $N\ge7$,
$N\ne p$. Among 118 toy models, 35 have exactly two doubling orbits on
nonidentity points. In general if $s$ is the order of 2 modulo $N$,
each quotient cycle has length $r=s/\gcd(s,6)$, since projection identifies
the six CM units. Thus the quotient merges two orbits whenever one of
those units crosses between them.

| What happens on the 35 models | Count |
|---|---:|
| The projection merges the two orbits | 26 |
| They stay separate and $\Psi$ exchanges them | 8 |
| They stay separate and $\Psi$ preserves each one | 1 |

On the eight exchanged examples the two polygon areas are always nonzero
and opposite in the field. These are finite checks. The two models of
order 97 use different fields and have different areas.

| $p$ | $b$ | $N$ | $r$ | Two areas, unordered |
|---:|---:|---:|---:|---|
| 79 | 3 | 97 | 8 | 69, 10 |
| 103 | 5 | 97 | 8 | 64, 39 |
| 379 | 2 | 409 | 34 | 36, 343 |
| 967 | 224 | 1009 | 84 | 265, 702 |
| 991 | 839 | 1009 | 84 | 319, 672 |
| 1063 | 3 | 1129 | 94 | 882, 181 |
| 1447 | 3 | 1489 | 124 | 342, 1105 |
| 1567 | 3 | 1489 | 124 | 505, 1062 |

The fixed example $(p,b,N)=(349,2,313)$ has $r=26$ and areas 335 and
129. Following $\Psi$ here stays on the original row.

There is a broader cancellation to explain. Over all 118 models, sum
$\mathcal A$ once per projected cycle. All 38 cases with
$(p,N)\equiv(7,1)\bmod12$ give zero. Of the remaining 80, only the
one-vertex quotient at $(13,6,7)$ gives zero. A possible next step is
to evaluate the total directly as a field sum over all admissible $c$.
Even a proof of global cancellation would leave the nonvanishing of an
individual cycle and its efficient evaluation as separate questions.
