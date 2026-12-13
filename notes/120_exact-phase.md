# An exact map from six neighbouring readings to the signed phase

[Note 119](119_phase-orientation-calibration.md) fitted a real wave to
the graph of point additions. We can replace the numerical eigenproblem
with an exact equation on the same graph. Calibration still uses the whole
graph. After calibration, three differences on opposite sides of a point
give its signed position.

[Experiment](120_code/exact.py) · [Three angles](118_one-relative-phase.md)

## The worked point first

Take $E_3/\mathbb F_{79}$ of order $N=97$ and $R=(50,5)$. The six
directions are $R,\phi R,\phi^2 R$ and their negatives. In the signed
frame of $R$ the three positive directions have labels $1,35,61$.
Use a single calibrated reading $H$ per orbit of six points. The next
section constructs $H$ from the graph.

For $P=(25,67)$ the center has $H(P)=8$. Around it we measure

| Direction $D$ | $H(P+D)$ | $H(P-D)$ | Weight |
|---|---:|---:|---:|
| $R$ | 12 | 89 | 1 |
| $\phi R$ | 47 | 79 | 35 |
| $\phi^2 R$ | 96 | 22 | 61 |

The unweighted sum is $6\cdot8+6$ modulo 97. The weighted differences
give the orientation.

$$
\frac{(12-89)+35(47-79)+61(96-22)}{36}
=\frac{19}{36}=14\pmod{97}.
$$

The signed label 14 gives the three source turns $(40,55,82)/97$.
The nearest companion from [note 117](117_difference-torus.md) has
label 36. A specified companion point gives its own relative phase.

| Companion point | Label | Signed difference turns in units of $1/7663$ |
|---|---:|---|
| (27,26) | 13 | $(444,465,-21)$ |
| (82,92) | 36 | $(-235,-505,270)$ |

The source phase selects the nearest partner once we impose that rule.
Either companion can occur along a transported walk.

## Calibration by a discrete Poisson equation

Work with a split prime-order curve as in note 119, $N>3$,
$N\equiv1\pmod6$. Write $U$ for the six scalar units
$\{\pm1,\pm\lambda,\pm\lambda^2\}$ where $\phi R=[\lambda]R$.
The point graph has six neighbours $P+[u]R$. Define the Laplacian by

$$
(\Delta H)(P)=\sum_{u\in U} H(P+[u]R)-6H(P).
$$

Group points by the original field value $x^3$ with one extra key
for $O$. On this quotient graph we impose

$$
\boxed{H(O)=0,\qquad \Delta H=6\quad\text{in }\mathbb F_N.}
$$

The keys live in the coordinate field $\mathbb F_p$. The readings live in
the distinct field $\mathbb F_N$. In this latter field the sum of the
constant right side over all $N$ points vanishes. Over the reals such
an equation on a finite graph would be inconsistent.

The implementation starts at the identity and visits one representative
per orbit. It counts the six neighbouring keys with multiplicity. The
counts are independent of the representative because a unit permutes
the directions. Delete the equation and column at the identity, solve
modulo $N$, then check every equation including the omitted one. The
identity equation also gives $H(R)=1$.

### Why the solution is unique

For the proof write $P=[k]R$. Every function of $k$ over $\mathbb F_N$
has a unique polynomial representative of degree at most $N-1$. Unit
invariance allows only powers divisible by six. The six directions
satisfy $\sum_{u\in U}u^j=0$ unless $6\mid j$, in which case the sum is 6.
Consequently

$$
\Delta k^6=6,\qquad
\Delta k^d=6\binom d6 k^{d-6}+\text{lower powers}
\quad(6\le d<N).
$$

The leading coefficient is nonzero. A nonconstant invariant polynomial
cannot be harmonic, so two solutions differ by a constant. The origin
fixes that constant. Thus

$$
\boxed{H([k]R)=k^6\pmod N.}
$$

Omitting the identity equation is safe because the orbit-size weighted
sum of the Laplacian rows is zero, with weight 1 at the identity.

## Orientation from a first moment

Use the same six sites with their directed weights.

$$
\boxed{K(P)=36^{-1}\sum_{u\in U}u H(P+[u]R)\pmod N.}
$$

In $\sum_u u(k+u)^6$, only the term $6k\sum_u u^6=36k$ survives.
Hence $K([k]R)=k$ exactly. No sixth root or branch search is required.
Reversing the mark preserves $H$ and negates $K$. Changing the mark
to $[c]R$, $c\ne0$, rescales $H$ by $c^{-6}$ and $K$ by $c^{-1}$.

## How this recovers the real wave

In note 119 the wave is a mean of six roots of unity. Store their
exponents as a multiset $B(P)=\{muK(P)\bmod N:u\in U\}$, where $m$
is the marked frequency. This is an exact representation of

$$
f(P)=\frac16\sum_{j\in B(P)}e^{2\pi i j/N}.
$$

The sixth moment of the **exponents** is $6m^6 H(P)$ in $\mathbb F_N$.
This operation uses the marked exponent representation. It does not
reduce a real cosine modulo $N$. The script verifies the real wave
equation symbolically by comparing the full multisets of exponents on
both sides, including multiplicities at the origin.

For the marked pair, the first relative turn is
$-11K_E(P)/97+10K_F(Q)/79$ modulo 1. The experiment checks the three
turns as exact fractions against the common cover for all 7,663 pairs.

## A single ring on the third torus

Combine the two calibrated readings into

$$
B(P,Q)=5530H_E(P)+2134H_F(Q)\pmod{7663}.
$$

The coefficients are $(1,0)$ and $(0,1)$ modulo $(97,79)$. Thus
$B=h^6$ for the simultaneous winding $h$ of note 118. In the common
orientation the rotation is $(\phi_E,\phi_F^2)$, with label
$w=4400\equiv(35,55)$. Its square is $3262$ modulo 7663.
Let $D=(R,S)$ and $V=\{\pm1,\pm w,\pm w^2\}$. One ordered ring of six
paired observations gives

$$
h=36^{-1}\sum_{v\in V}v\, B((P,Q)+[v]D)\pmod{7663}.
$$

This follows by reducing the equation separately modulo each prime.
The paired calibration uses just the two small tables. No uniqueness
assumption about a Poisson problem over the composite ring is needed.
For the centered example the winding is $984$, with residues 14 and 36.
Multiplying by the three frequencies $(101,54,47)$ and reducing modulo
7663 gives $(-235,-505,270)$. This winding counts simultaneous unit
translations from the origin. It differs from the step number in the
multiplicative walk of note 107.

## Can the calibration be local?

The equation gives a test for any proposed invariant measurement $g$.
If $\Delta g$ is constant and nonzero on the whole graph, subtract
$g(O)$ and scale by $6/(\Delta g)$ to obtain $H$. For a quick rejection
test, omit all rows that involve the identity, allowing any convention
for its value.

| Reading reduced modulo the group order | Distinct interior Laplacians on order 97 | On order 79 |
|---|---:|---:|
| Least nonnegative field representative of $x^3$ | 15 | 11 |
| Squared length of the centered lift of $x$ | 13 | 12 |
| Squared length of the centered lift of $y$ | 14 | 12 |

All three fail even after an affine change of scale. This leaves open
nonlinear constructions.

There is a sharp cost distinction. The graph has $1+(N-1)/6$ vertices.
For $r=(N-1)/6$ the demonstration uses $O(r^3)$ field operations and
$O(r^2)$ working storage. It retains $r+1$ readings. A simple walk
through the known multiples of $R$ could populate the same table in
$O(N)$ additions. The point of the graph solve is the characterization
of $H$ by a local equation.

After calibration the signed readout takes six point additions and six
lookups. A polylogarithmic evaluator for $H$ from the point and mark
alone would immediately give one for the discrete logarithm by the
weighted formula. Conversely the logarithm gives $H$ by a sixth power.
The exact reduction isolates this cost without removing it.

## Reproduce

```sh
python3 -Werror -m notes.120_code.exact --example
python3 -Werror -m notes.120_code.exact
```

The full run verifies the signed readout and wave identity at every
point of eight toy curves, including the identity. It also recalibrates
the order-97 curve at $2R$ to check the change of mark.
