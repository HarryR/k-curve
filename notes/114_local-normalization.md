# A local walk into the marked frame

[Note 113](113_measuring-carries.md) used every addition to find a
centered frame. Given **any one admissible labelling** from that note,
we can change frames one point at a time. Read the labelling at the
mark $R,2R,4R$ once. At a new point, read it at $P,2P,4P$.

[CarryFrame](../draft/carry_frame.py) implements the map.
[The experiment](114_code/normalize.py) compares it with the independent
row sums from note 113. The three readings are values of the same
function on three points. A transported tangent and its two doubles
generally give different data.

## The six points that move

Take the marked pair of [note 110](110_companion-curves.md), with
$R=(50,5)$, $S=(1,43)$, $\pi=-7+3\omega$ and $\rho=\pi-1$.
Among the 178 admissible labellings on the order-97 group, the two
smallest crossing counts are 3,924 and 3,960. The two labellings differ
on precisely the six orientations of $P=HR=(25,67)$, where $H=6+3\omega$.

| Observation | Point on $E$ | Second-best frame | Centered frame |
|---|---|---:|---:|
| $P$ | (25,67) | 13 | 36 |
| $2P$ | (31,66) | 49 | 49 |
| $4P$ | (39,25) | 19 | 19 |

Both frames read $(1,2,4)$ at the mark. In the second-best frame, the
two doubling corrections are $49-2\cdot13=23$ and $19-2\cdot49=0$
modulo 79. Their unit lifts are $\omega^2$ and 0. These data locate
the address $z=6+3\omega$ by the calculation below.

The six neighboring representatives of this address are $z-\rho u$.
Here are their squared lengths, alongside the cost of staying put.

| $u$ | 0 | 1 | $\omega$ | $\omega^2$ | $-1$ | $-\omega$ | $-\omega^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $|z-\rho u|^2$ | 27 | 196 | 151 | **25** | 52 | 97 | 223 |

Only one neighbor is closer. Move across that face.

$$
6+3\omega-\rho\omega^2=-5-5\omega,
\qquad 13\longmapsto 13+23=36\pmod{79}.
$$

The point on $E$ is unchanged. The squared length drops by two on
each of its six orientations. The energy identity from note 113 accounts
for the entire gap, $3\cdot6\cdot2=36$ fewer corrections.

## Two routes on the paired tori

In the [interactive view](111_code/paired-winding.html), choose the
$H$ walk, full points and fixed $E$. Compare step 1 with step 193.
The ordinary route visits $P$ with coefficients 13, 51 and 36 at steps
1, 97 and 193. The first return moves six slots and the second lands
at slot 12. The [closed loop](111_doubling-and-translation.md)
$L=(TB)^3(TD)^{-3}$ adds $[38]S$ while keeping $P$ fixed. Since
$11\cdot38=23\pmod{79}$, both routes end at the same pair.

$$
\mathcal H^{193}(R,S)=L^{11}\mathcal H(R,S)=((25,67),(82,92)).
$$

The coincidence of the initial reading 13 with the transported
coefficient holds here at $P$. At $2P$ the actual transported coefficient
at step 3 is 64, while the local labelling reads 49. Over all 1,248
states of this orbit, only **18 of the 96** nonzero first points ever
meet their centered partner. For instance $2R$ never does. The closed
loop can reach every companion because 38 is invertible modulo 79.

## How three readings locate a lattice address

Assume the hypotheses of note 113, including the global seven-correction
law for $f$, oddness, CM equivariance, $f(R)=1$, and distinct split
primes $p>16$ and $N>3$. Let $\mathcal O=\mathbb Z[\omega]$.
That note associates to $f$ an integral address $z(P)$ satisfying

$$
z(P)\equiv f(P)\pmod\pi,\quad |z(P)|<\sqrt N,\quad
2z(P)-z(2P)=\rho q(P,P).
$$

The strict bound follows directly from the row average, since every
lifted correction has length at most one and the identity term vanishes.
For readings $(a,b,c)=(f(P),f(2P),f(4P))$, lift $b-2a$ and $c-2b$
to their unique representatives $q_0,q_1$ among zero and the six units.
Applying the doubling relation twice gives

$$
4z(P)=\rho(2q_0+q_1)+z(4P).
$$

This restricts $4z(P)$ to a disk of radius $\sqrt N$ around
$\rho(2q_0+q_1)$. Its residue puts it in the translated lattice
$4w+4\pi\mathcal O$, with $w$ any lift of $a$. Lattice sites have
spacing $4\sqrt p$. Since $\sqrt N=|\pi-1|\le\sqrt p+1<2\sqrt p$,
the disk contains exactly one site under the hypothesis. A single nearest
lattice division finds it.

$$
z(P)=w+\pi\operatorname{round}_{\mathcal O}
\left(\frac{\rho(2q_0+q_1)-4w}{4\pi}\right).
$$

This is a sufficient length bound. No claim of minimality is needed.
The implementation also checks the radius bound at all three addresses.
A locally consistent triple cannot certify that its source is admissible.

## Why the mark needs its own calibration

The residue $z(P)\bmod\rho$ is additive. Its value at $R$ fixes the
scale and orientation of that map. Even with $f(R)=1$, we can have
$z(R)=1+\pi u$. The bound above gives
$|u|<(\sqrt N+1)/\sqrt p\le1+2/\sqrt p<\sqrt3$,
so $u$ is zero or a unit. The case $u=-1$ would violate the strict
radius bound. Because $\pi\equiv1\pmod\rho$, the reference factor
is $r=1+u$ modulo $\rho$. Its norm is 1, 3 or 4, all invertible modulo
$N$. Calibrate once, then express each address in the marked frame.

$$
\boxed{z_{\rm marked}(P)=\operatorname{rem}_{\rho}
\big(r^{-1} z(P)\big),\qquad a_{\rm marked}(P)=z_{\rm marked}(P)\bmod\pi.}
$$

Here $r^{-1}=\bar r\,N(r)^{-1}$ modulo $\rho$, using the integer norm
$N(r)=r\bar r$. The remainder chooses the nearest representative.
Geometrically, after calibration a representative $v$ is centered exactly
when none of the six neighbors $v-\rho u$ is shorter. These are the six
face tests of the hexagonal Voronoi cell.

On the main group 174 frames have $r=1$, three have $r=2$ and one has
$r=2+\omega$. For example one admissible frame reads $(1,3,7)$ at
the mark. This gives $z(R)=-6+3\omega$ and $r=2$. At $(1,2)$ it reads
$(5,11,45)$ and gives $z=-2+3\omega$. That address is already centered
in its own frame. Dividing by 2 modulo $\rho$ and centering gives 3 in
the marked frame. A nearest-neighbor test alone would miss the change
of scale.

## What has become local

The two geometric fits on the order-103 group in note 113 are useful
examples. Both gave 56 at $(2,42)$ instead of 92. One supplies the
reference triple $(1,2,65)$ and point triple $(56,51,40)$. The other
supplies $(1,2,4)$ and $(56,51,4)$. Both yield the address $-6-\omega$,
which centers to $3-3\omega$ and gives **92**. Both fits now give the
correct centered reading at every point. Their coefficients were still
obtained by exhaustive fitting.

With an admissible $f$ supplied, the reference calibration and each query
take a constant number of readings, point doublings and exact lattice
operations on inputs of logarithmic bit length. The cost of evaluating
$f$ itself must be included. The experiment obtains functions by the
exhaustive procedure of note 113. It checks all 669,109 point and
labelling combinations across seven groups, including the identity,
against the full row averages and the centered reference.

The remaining question is how to obtain **any** admissible reading
cheaply from a point. The measurement would no longer need to minimize
the global crossing count itself. Merely recording the $H$ walk or
doubling the companion does not supply these inputs.

[Note 115](115_nested-tori.md) gives a geometric interpretation of the
centering step as a projection between two marked tori.

```sh
python3 -Werror -m notes.114_code.normalize --example
python3 -Werror -m notes.114_code.normalize
```
