# Which points admit a reversible match?

[Note 123](123_inside-out.md) constructs both grids with their marks
already chosen. The marks fix the meaning of a common step. Choosing
which **sites** to pair requires an additional rule.

[Search and checks](124_code/matching.py)

## What is bijective?

The continuous address tori correspond bijectively by
$z\mapsto (\Pi/\rho)z$ with inverse $y\mapsto (\rho/\Pi)y$. This
preserves normalized phase. In general the image of a sample lies
between samples of the other grid.

The full finite bijection is between a cover address and an ordered
pair of sites. The two component grids have sizes 97 and 79, so no
choice of marks can give a bijection of their entire point sets.
In fact, a rule sending $[k]R$ to $[k]S$ for every integer $k$ would
send the identity both to the identity and to $[97]S=[18]S$.
Any additive map between these coprime groups is zero.

## Fix the nearest projection and choose a return

Use $k$ for the outer label and $a$ for the inner label. In the
common axes, take the shortest address modulo the starting period
and read it modulo the other period.

$$
f(k)=(k\bmod\rho)\bmod\Pi,\qquad
g_*(a)=(a\bmod\Pi)\bmod\rho.
$$

These are the two nearest projections from [note 117](117_difference-torus.md).
For the main example $f$ reaches every inner site. There are 61 sites
with one preimage and 18 with two. All 79 inner sites satisfy
$f(g_*(a))=a$. The other order of composition fixes only 79 outer
sites. In general the test for a mutual nearest pair is membership
in both centered hexagons. The two shortest addresses must coincide
because they agree modulo both periods and are shortest on the cover.

For the marks $R=(50,5)$ and $S=(1,43)$ the familiar inner point
$[36]S=(82,92)$ illustrates the ambiguity.

| Outer label | Outer point | Centered address | Squared distance times 7,663 |
|---:|---|---|---:|
| 14 | (25,67) | $-5-5\omega$ | 25 |
| 75 | (41,6) | $5+2\omega$ | 19 |

Both project to 36. The reverse nearest rule chooses 75. We can
specify 14 instead and retain a reversible pairing on a different
subset. For a lossless encoding of **all 97** outer sites using $f$,
record one extra branch bit at the 18 ambiguous inner sites.

## Searching the possible choices

A section $g$ satisfies $f(g(a))=a$. It is a bijection from the inner
grid to its selected outer subset. Require $g(1)=1$ and compatibility
with all six units. In particular $g(55a)=35g(a)$ with labels reduced
in their respective groups. The 18 two-way choices form three orbits
of six. Choosing one branch per orbit gives exactly eight sections.
Requiring $g(36)=14$ fixes one orbit and leaves four.

The search compares total squared phase distance in units of $1/7663$,
the number of sites satisfying $g(2a)=2g(a)$, and the number satisfying
$g(a+1)=g(a)+1$. All counts include the origin.

| Selection | Total distance numerator | Doublings | Unit steps |
|---|---:|---:|---:|
| Mutual nearest | 864 | 19/79 | 68/79 |
| Least distance with $g(36)=14$ | 900 | 19/79 | 64/79 |
| Least distance among those maximizing doubling agreement | 906 | 25/79 | 64/79 |

No choice matching the generators can preserve every doubling, even
outside this search family. After 39 doublings the inner generator
returns to itself, while $2^{39}=18\pmod{97}$ on the outer grid.

Changing marks relabels the physical points and leaves these counts
unchanged. Changing the period can change the counts. On the 673 and
661 grids, only 655 pairs are mutually nearest. Four sections still
cover the smaller grid when we relax the reverse nearest requirement.

## Reproduce

```sh
python3 -Werror -m notes.124_code.matching --check
python3 -Werror -m notes.124_code.matching --pi -7 3 --pin 14 36
python3 -Werror -m notes.124_code.matching --pi 9 29
```

The search takes $\Pi$ in the orientation with the larger grid first.
Each optional pin is an outer and inner label. The experiment enumerates
the grids and searches a product of choices over ambiguous unit orbits.
The nearest projections themselves need only a lattice reduction and
a residue evaluation per supplied label.
