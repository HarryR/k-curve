# Nested tori, tangents and the nearest companion

[Explore the normal and the two cells](115_code/normal-transfer.html) ·
[Run the checks](115_code/normals.py) · [Toolkit](../draft/companion.py)

Try **Scale only**, then **Align frames**. At $H=6+3\omega$ a rotation
of just $-1.70074^\circ$ changes the nearest companion label from 13 to
36. The left drawing exaggerates the gap between the tubes. The right
panel measures distances in the flat lattice. The slider changes the
trial alignment in that panel.

## Which two tori?

The [step tori of note 111](111_doubling-and-translation.md) record two
clocks. Their angles for the paired $H$ walk are $n/96,n/39$ on one
torus and $n/39,n/96$ on the other. Swapping them is part of that
construction. Changing a tube radius preserves both angles along a
normal. It cannot implement the swap in general.

For normalization, use the **address tori** of the two lattices from
[note 112](112_paired-domains.md). Write $\mathcal O=\mathbb Z[\omega]$,
$\omega=e^{2\pi i/3}$, $\Pi$ for the first Frobenius and
$\rho=\Pi-1$. The periods have squared lengths $p$ and $N$, respectively.
Use the common orientation, conjugating the companion's native CM action
as in [note 110](110_companion-curves.md).

$$
T_E=\mathbb C/\rho\mathcal O,\qquad
T_F=\mathbb C/\Pi\mathcal O.
$$

An address has fractional coordinates $z/\rho=s+t\omega$ modulo
$\mathcal O$. Follow the normal to the same fractional coordinates on
the other surface. In its own plane the landing site is

$$
y=\Pi(s+t\omega)=A z,\qquad
A=\frac{\Pi}{\rho}=1+\frac1\rho.
$$

The linear map sends periods to periods and has a continuous inverse.
Its differential sends a tangent $v$ to $Av$. It rescales lengths by
$\sqrt{p/N}$ and rotates by $\arg A$. This choice matches the two marked
period bases. A normal by itself does not choose the markings.

## The exact correction is in the rounding error

Take any supplied Eisenstein address $z$ of the point in the marked
frame. It can be far outside the centered cell. Round $Az$ to the
nearest Eisenstein site $j$. Since $z$ is integral,

$$
q=\operatorname{round}_{\mathcal O}(z/\rho),\qquad
j=z+q,\qquad
\boxed{\Pi z-\rho j=z-\rho q.}
$$

The right side is precisely the centered address. Also
$j-(z-\rho q)=\Pi q$, so the companion label is $j\bmod\Pi$.
Replacing $z$ by $z+\rho u$ shifts $j$ by $\Pi u$ and leaves both
the label and the residual unchanged. The uniqueness of rounding follows
from the prime-size assumptions of note 112. This projection is
implemented by `CompanionPair.project_address` with exact integer arithmetic.

For $\Pi=-7+3\omega$, $\rho=-8+3\omega$ we have

$$
A=\frac{175-3\sqrt3\,i}{194},\quad
|A|=\sqrt{79/97}\simeq0.9024594.
$$

The following three addresses all represent $P=(25,67)$ on the first
curve. Rounding picks different lifts of the same companion.

| Supplied address $z$ | Nearest site $j$ | $j\bmod\Pi$ | Centered residual |
|---|---|---:|---|
| $6+3\omega$ | $5+2\omega$ | 36 | $-5-5\omega$ |
| $-5-5\omega$ | $-5-5\omega$ | 36 | $-5-5\omega$ |
| $14$ | $12-\omega$ | 36 | $-5-5\omega$ |

At $H$, the squared distances from $AH$ to the sites labelled 13 and
36 are $27/97$ and $25/97$. Without the rotation the nearest site is
$H$ itself, labelled 13. Scaling alone also fails to send the periods
to periods. The full map gives the [note 114](114_local-normalization.md)
partner $[36]S=(82,92)$.

## Why an ordinary donut sometimes chooses the wrong neighbor

For a circular donut with major radius 1 and tube radius $r$, write
$u=2\pi s$, $v=2\pi t$. Its normal is
$(\cos u\cos v,\sin u\cos v,\sin v)$. Moving along it changes $r$
while keeping $u,v$ fixed. But the squared length on the surface is

$$
(1+r\cos v)^2\,du^2+r^2\,dv^2.
$$

It varies with position and has no mixed term. No choice of $r$ makes
this the constant hexagonal metric in these coordinates.

A flat model retaining the three lattice directions uses three circular
phases in $\mathbb C^3$, or six real coordinates. The third phase is
determined by the first two, so the surface remains two-dimensional.

$$
X_b(s,t)=\frac{b}{2\pi\sqrt2}
\big(e^{2\pi i s},e^{2\pi i t},e^{2\pi i(s-t)}\big).
$$

The radius derivative $\partial_b X_b$ is orthogonal to both tangent
directions under the real Euclidean inner product. Its line connects
the two copies at $b=\sqrt N$ and $b=\sqrt p$. These copies sit on
concentric spheres in six dimensions. Differentiating gives

$$
\|dX_b\|^2=\tfrac{b^2}{2}\big(ds^2+dt^2+(ds-dt)^2\big)
=b^2\,|ds+\omega\,dt|^2.
$$

This realizes the marked normal projection with the correct tangent
metric. The uniform size of each embedded torus has no effect on
nearest-site rankings once the angles are fixed.

## Comparing the two embeddings

For every source site, transfer its fractional coordinates to the target
surface and select the target sample with smallest straight-line distance
in the embedding. Compare to exact lattice rounding. For the circular
model the source tube radius is 0.405 as in note 111. The target radius
is $0.405\sqrt{p/N}$. These counts depend on the embedding and markings.

| Group sizes | Circular donut | Three phases |
|---|---:|---:|
| 97 → 79 | 61 / 97 | 97 / 97 |
| 79 → 97 | 59 / 79 | 79 / 79 |
| 43 → 31 | 29 / 43 | 43 / 43 |
| 73 → 67 | 61 / 73 | 73 / 73 |
| 103 → 97 | 79 / 103 | 103 / 103 |
| 127 → 109 | 81 / 127 | 127 / 127 |
| 163 → 139 | 107 / 163 | 163 / 163 |
| 673 → 661 | 543 / 673 | 673 / 673 |

For example, source label 3 maps to 3 by lattice rounding. The circular
donut chooses 58. The exhaustive enumeration here is only a comparison
of distance rules. The toolkit performs a single nearest-lattice division.

## Why straight-line distance also works in six dimensions

Equality of tangent metrics alone would only establish an intrinsic
distance result. Here the finite sample spacing gives a stronger check.
Assume the split prime setting of note 112 with $p\ge19$. For a difference
of phases, take the centered representative $s+t\omega$ modulo
$\mathcal O$ and put $x=s^2+t^2-st$. Up to a positive common factor
the squared straight-line distance in the three-phase embedding is

$$
G=\frac{1}{4\pi^2}\sum_{a\in(s,t,s-t)}(1-\cos(2\pi a)).
$$

Let $x_0$ be the smallest squared flat distance. The target grid is
$\Pi^{-1}\mathcal O$ modulo $\mathcal O$, hence $x_0\le1/(3p)$.
Each squared distance is a multiple of $1/(Np)$ because each difference
is an Eisenstein integer divided by $\rho\Pi$. The closest site is
unique, so any other site has $x-x_0\ge1/(Np)$.

In the centered hexagon $|a|\le2/3$. The decreasing sinc function
on $[0,2\pi/3]$ gives $1-\cos(2\pi a)\ge27a^2/8$. Together with
$1-\cos v\le v^2/2$ this gives
$27x/(16\pi^2)\le G\le x$. Any site beating or tying the flat winner
must therefore have $x\le16\pi^2/(81p)<2/p$.

Now $\sum a^2=2x$, $\sum a^4=2x^2$ and
$\sum a^6\le(8/3)x^3$. The cosine bounds through fourth and sixth
order imply

$$
h(x)\le G\le h(x)+6x^3,\qquad h(x)=x-\pi^2x^2/3.
$$

For such a competitor,
$h(x)-h(x_0)=(x-x_0)(1-\pi^2(x+x_0)/3)>1/(2Np)$.
This exceeds $6x_0^3\le2/(9p^3)$ since $N\le(\sqrt p+1)^2<2p$.
Thus the flat winner also wins by straight-line distance in this model.

## What the normal needs as input

The normal projection needs a marked phase, equivalently an address
modulo $\rho$. The differential $v\mapsto Av$ is the same everywhere.
It cannot locate an unknown starting phase. The embedded normal contains
that location because the phase is already present in its coordinates.
The affine tangent $(2y,3x^2)$ on the finite curve is a different object.
We have no point-only formula taking it into this normal field. The
continuous correspondence is invertible, while snapping to the grid
still merges the two labels 5 and 6 from note 112.

[Note 116](116_tangent-and-normal.md) tests the affine tangent directly.
It recovers the companion phase when a transported tangent vector is
available and rules out a fixed linear map from the canonical quaternion
areas to the source normal in this example.

```sh
python3 -Werror -m notes.115_code.normals --example
python3 -Werror -m notes.115_code.normals
```
