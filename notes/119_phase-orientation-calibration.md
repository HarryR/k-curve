# Phase, orientation and calibration

[Note 118](118_one-relative-phase.md) specifies the angle we want.
Can we measure it using only point addition and the two marked curves?
On the toy curves a global calculation succeeds. It separates a local
question about orientation from the cost of finding the right wave.

[Experiment](119_code/triangle.py) · `python3 -Werror -m notes.119_code.triangle`

## Orientation from a triangle

Use $C(P)=x(P)^3$ in the field, reserving a separate symbol for $O$.
This forgets both sign and rotation. Every nonidentity fiber consists
of $P,\phi P,\phi^2P$ and their negatives. The following counts use
ordered tuples of $C$ evaluated at the indicated points.

| Sites observed | Order 97 | Order 79 |
|---|---:|---:|
| $P$ | 17 | 14 |
| $P,P+R$ | 87 | 69 |
| $P,P+R,P-R$ | 93 | 75 |
| $P,P+R,P+\phi R$ | 97 | 79 |

Here $R$ denotes the relevant mark on each curve. For $(39,25)$ and
$(39,54)$ on the first curve the straight walk reads $(69,41,41)$ in
both cases. Stepping along $\phi R$ instead of $-R$ gives final
readings 33 and 69. The orientation is in the choice of the third site.

**Why the triangle works.** Assume a split prime group order $N>3$
and the six distinct unit actions above. Write $P=[k]R$ for the proof.
A collision between distinct $k,k'$ requires three units $a,b,c$ with

$$
k'=ak,\qquad k'+1=b(k+1),\qquad k'+\omega=c(k+\omega)
$$

in the scalar field, with $\omega$ acting as the eigenvalue of $\phi$.
None of $a,b,c$ can be 1, and $a$ cannot equal $b$ or $c$. Eliminating
$k$ forces $N$ to divide the Eisenstein norm of

$$
(a-c)(b-1)-\omega(a-b)(c-1).
$$

The 80 possible triples give just the norms
$3,7,9,12,13,19,21,27,36,37$. Hence the triangle separates all points
for every such prime order above 37. This fixed-size argument uses no
enumeration of the curve. It identifies a point within its orbit.
It gives no ordering of the orbits along a winding.

## Phase as a wave on the addition graph

At each point take six neighbors, adding the six rotations and signs
of the mark. Write $U=\{\pm1,\pm\omega,\pm\omega^2\}$ and let

$$
(Af)(P)=\sum_{u\in U} f(P+uR).
$$

For an orbit-invariant real function, this is a graph with just
$1+(N-1)/6$ vertices, one per $C$ value. Count repeated neighbors with
multiplicity. We construct it from point coordinates, rotation and
addition. Weight each vertex by its orbit size to obtain a symmetric
eigenproblem in rescaled coordinates.

The connection to the earlier geometry is direct. In the three-phase
embedding take the normalized inner product with the origin's three
unit circles. For a phase $(s,t)$ this gives

$$
f(P)=\tfrac13\big(\cos(2\pi s)+\cos(2\pi t)+\cos(2\pi(s-t))\big).
$$

Equivalently, with $e(v)=\exp(2\pi i v)$ and $m$ the signed frequency
of the first circle, $f([k]R)=\tfrac16\sum_{u\in U}e(muk/N)$.
Translating by all six neighbors permutes the frequencies in the sum,
giving $Af=6f(R)f$. This is a local equation for a proposed reading.

On the two examples the largest eigenvalue below the constant mode 6
selects exactly this wave. We check the frequency independently after
solving. We make no assumption about this ordering for other curves.

| Order | Signed frequency $m$ | Eigenvalue | Orbit count |
|---:|---:|---:|---:|
| 97 | −11 | 5.2132054585 | 17 |
| 79 | −10 | 5.0413895534 | 14 |

The norms of the centered Eisenstein lifts of $x$ and $y$ are two
natural orbit-invariant candidates. Set the identity to zero and
subtract the weighted mean. For each candidate $g$ measure
$\|Ag-6f(R)g\|/\|g\|$ with orbit weights. The two residuals are
6.298 and 6.707 on the source, 5.202 and 5.871 on the companion.
The computed waves satisfy the equation to below $10^{-13}$.
Matching the symmetries alone leaves substantial freedom.

## Calibration and the signed angle

Normalize $f(O)=1$. The graph by itself treats all six unit directions
equally. Choose the ordered rotations of the mark and the first
frequency given by the period basis. On the companion use the common
orientation of note 115. For each $P$ read six values
$6f(P+4uR)$, one for each unit $u$. They obey

$$
6f(P+4uR)=\sum_{v\in U} e(4muv/N) Z_v(P),
\qquad Z_v([k]R)=e(mvk/N).
$$

Solving this fixed six by six system gives the desired signed wave
$Z_1$. We chose the ring at four steps for numerical conditioning.
The condition numbers are 2.05 and 2.16. At one step they are about
75 and 50. The three-site test above establishes distinguishability,
while this six-site calculation explicitly separates the waves.

The code checks $Z_1(O)=1$ and the constant rotation under addition of
the mark at every point. Known multiples enter only for validation.
At $(25,67)$ the source angle is $40/97$ turns. Multiplying its wave
by the conjugate companion wave gives the first relative circle.

| Companion point | Relative turn |
|---|---:|
| (27,26) | $444/7663$ |
| (82,92) | $-235/7663$ |

All 7,663 pairs separate. A given source point alone still does not
specify the history of a companion visit.

## Cost and remaining test

The triangle takes two additions and a rotation. The six-wave solve is
constant size **given the calibrated values of the real wave**. Obtaining
those values here requires enumerating the toy curve, forming the orbit
graph and solving a dense eigenproblem. With $r=1+(N-1)/6$ the dense
implementation uses $O(r^2)$ storage and $O(r^3)$ numerical work.

The remaining question is whether the real three-cosine reading can
be evaluated locally. A candidate can be tested at a point and six
neighbors with the equation above, then checked at the origin and the
mark. Passing a few local tests would still require a global proof.

[Note 120](120_exact-phase.md) gives an exact modular equation and
proves that its calibrated solution is unique.
