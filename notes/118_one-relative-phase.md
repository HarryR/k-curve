# One signed angle on the third torus

[Note 117](117_difference-torus.md) gives the difference phase $d=x-y$.
How much of $d$ would we actually have to observe? On the finite grid,
any **one** of its three signed turns suffices. On the continuous torus
one angle still leaves a circle of possibilities.

[Exact checks](118_code/phase.py) · `python3 -Werror -m notes.118_code.phase`

## A single winding through the samples

Let $L=\rho\Pi$, $M=Np$ and $\bar L=A+B\omega$. On the main example
$L=47-54\omega$, $M=7663$. Advance both labels by one at each step.
After $h$ steps the pair is $(h\bmod N,h\bmod p)$. Coprimality makes
this a single cycle through all pairs. The common address is $h$
since $\Pi h-\rho h=h$. Its three turns are

$$
(s,t,s-t)=\frac{h}{M}(A,B,A-B)\pmod 1
=\frac{h}{7663}(101,54,47)\pmod 1.
$$

This gives a closed geodesic through the grid. Other motions can visit
these same sites in a different order. In particular $h$ counts steps
along the simultaneous translation by the two marks.

Each frequency is a unit modulo $M$. If a prime dividing
$M=A^2-AB+B^2$ divided any one of $A,B,A-B$, it would divide both
$A$ and $B$, so its square would divide $M$. Here $M$ is squarefree.

For an observed first turn $s=j/7663$, multiplying by the inverse of
101 gives the simultaneous step $h=5311j\bmod7663$. Consequently

$$
(k,a)=(73j\bmod97,\ 18j\bmod79),\qquad
(t,s-t)=\frac{j}{7663}(3263,4401)\pmod 1.
$$

For example $j=-235$ gives $(14,36)$ and $j=444$ gives $(14,13)$.
Reversing the angle negates both labels. Keeping only the cosine leaves
3,832 distinct observations including the origin.

## A test for a geometric reading

For the first turn the marked reference gives

$$
s(k,a)=-\frac{11k}{97}+\frac{10a}{79}\pmod1.
$$

Two whole numbers of windings separate the projections exactly.

$$
79s=\frac{4k}{97},\qquad 97s=\frac{22a}{79}\pmod1.
$$

A candidate reading $f(P)$ in turns at the **centered** pairing can
therefore be tested using only the source translation by $R$. Write
$g(P)=79 f(P)\bmod1$. Require $g(O)=0$ and

$$
g(P+R)-g(P)=4/97\pmod1.
$$

The test survives every jump in the companion label, since those
jumps contribute whole turns to $g$. It fixes the source component.
It does not select the nearest companion. For a candidate defined on
the **whole product**, anchoring at $(O,O)$ and checking increments
$-11/97$ under $(R,O)$ and $10/79$ under $(O,S)$ suffices to fix it
everywhere because these translations generate the product.

These are tests for an independently observed angle. The angle itself
already encodes the scalar labels. Subtracting two angles calculated
from supplied labels cannot establish that it is observable from the
affine points. Relative changes alone also leave an additive offset
until a reference is fixed.

## The price of using one circle

One signed turn on the full grid has spacing $1/M$. Nearest rounding
requires absolute circular error below $1/(2M)$ for a uniform guarantee.
For the 97 centered pairs alone the smallest first-turn gap is $7/7663$,
attained by $(0,0)$ and $(26,47)$.

In the full flat metric the spacing is $1/\sqrt M$ because a shortest
nonzero difference is a lattice unit divided by $L$. This length is
also attained between centered pairs $(0,0)$ and $(1,1)$. Retaining
the coupled phases improves geometric separation even though any
single exact turn identifies the sample.
