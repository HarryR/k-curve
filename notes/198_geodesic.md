# One walk, four windings

[Open the viewer](198_code/geodesic.html) · [Checks](198_code/check.js) · [Three tori](197_closed-frames.md)

Select **Common**, click **+208** twice and watch the two clock hands.
They coincide at each stop. The common longitude advances one third
of a turn while the tube angle returns to zero. Drag **Smooth to circle**
from 0% to 100%. Both clocks continue to show the same marked samples.

## What can be unknotted?

Write $t=n/624$ in turns, $E=13t$, $F=16t$ modulo one. The letter $n$
counts doublings. The drawing interpolates between those integer samples.

| Display | First turn | Second turn | Winding | Minimum crossings |
|---|---|---|---|---:|
| Original | $E$ | $F$ | (13,16) | 192 |
| Difference | $E$ | $F-E$ | (13,3) | 24 |
| Common | $5E-4F$ | $F-E$ | (1,3) | 0 |
| Straightened | $5E-4F$ | $13F-16E$ | (1,0) | 0 |

Every row defines an integer torus automorphism of determinant one. In
common coordinates $C=5E-4F$, $D=F-E$, the inverse is $E=C+4D$,
$F=C+5D$. On the marked walk $D=3C$, so replacing $D$ by $D-3C$
sets the second angle to zero. This is the common phase from note 197.
The viewer uses the known step. These identities do not extract an angle
from an unlabelled affine point.

The first two rows use the [torus knot crossing formula](https://mathworld.wolfram.com/TorusKnot.html).
Changing coordinates **and re-embedding** the resulting angles changes how
the torus sits relative to the curve in the surrounding three-sphere.
A passive relabeling with the original embedding carried along would leave
the knot unchanged. Neither the camera nor the four-dimensional tilt can
undo the original knot.

## A smooth deformation for the common winding

Use radians $u,v$ corresponding to the displayed turns. With $L^2=a^2+b^2$
the product $(a\cos u,a\sin u,b\cos v,b\sin v)$ lies in the sphere
of radius $L$. The viewer rotates the second and fourth coordinates
before projecting $(x,y,z,w)$ to $L(x,y,z)/(L-w)$. The tilt range avoids
the projection pole for every radius setting. Indeed $|\sin(\text{tilt})|
\le 1/2$ while $a/L\ge 1/\sqrt{2}$.

In Common mode let $s$ go from 0 to 1, put $b_s=(1-s)b$ and
$a_s=\sqrt{L^2-b_s^2}$. In complex notation the path is

$$\gamma_s(t)=(a_s e^{2πit}, b_s e^{6πit}).$$

The first component alone separates every pair of distinct turns for all
$s$, and its derivative never vanishes. At $s=1$ the surface collapses
but the curve remains a smooth embedded circle. This gives an explicit
unknot deformation. Applying the same collapse to the original winding
would finish with a circle traversed thirteen times, losing injectivity.

Run `node notes/198_code/check.js` to check the 624 paired samples,
integer inverse maps, jump controls and numerical projection round trips.
