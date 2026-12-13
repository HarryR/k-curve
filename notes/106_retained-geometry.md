# What doubling retains and the norm-three action reverses

Run `python3 -Werror -m notes.106_code.retained --example` for the two
marked cycles. Omit `--example` for the [exact checks](106_code/retained.py).

## The question about two points

Given nonzero points $X,Y$ in a prime-order group, write $Y=[k]X$.
Our first question is whether $Y$ belongs to the doubling orbit of $X$.
On the [order-97 example](105_doubling-orbits.md), this asks whether
$k$ belongs to $\langle 2\rangle$ modulo 97. There are 48 elements in
that subgroup. It is exactly the subgroup of squares, since the
multiplicative group is cyclic and has a unique subgroup of index two.

A nonzero reading $J$ satisfying

$$
J(2X)=J(X),\qquad J(\Psi X)=-J(X),\qquad \Psi=\phi^2-\phi
$$

would give one bit of the relationship. The quotient $J(Y)/J(X)$
would be $+1$ for a square $k$ and $-1$ otherwise. This comparison is
independent of which point we call positive. Every point on the same
orbit still gives the same reading, so the doubling exponent remains
undetermined.

Here $\Psi=[26]$ exchanges the two orbits and $\Psi^2=[-3]=[2^{43}]$.
Indeed $\gcd(43,48)=1$, so on this example the second equation alone
implies the first by applying it twice. This implication uses the
marked group. The rest of the two-orbit argument only needs $\Psi$
to exchange the orbits.

## Exactly one independent changing sign

Let $D$ act by doubling. A $D$-invariant function is constant on each
of the two orbits. In characteristic different from two its two values
split uniquely as

$$
(a,b)=\tfrac12(a+b)(1,1)+\tfrac12(a-b)(1,-1).
$$

Applying $\Psi$ fixes the first term and negates the second. Thus all
scalar readings with the desired symmetry are multiples of a single
function. For vector measurements the statement applies componentwise.

With the tangent projection $c=1-3b/y^2$, each marked orbit descends
from 48 points to eight vertices. For any reading $h$ on the projected
points, write $S_h(X)=\sum_{i=0}^{r-1} h(2^i X)$ where $r=8$.
Then $S_h(X)-S_h(\Psi X)$ has the required symmetry. It may be zero.
This separates the symmetry question from nonvanishing and evaluation
cost.

## The area and the center of the polygon

In the [notation of note 105](105_doubling-orbits.md) put
$f(c(X))=c(2X)$ and $g(c(X))=c(\Psi X)$. A polygon vertex is
$(c,g(c))$. Its signed edge reading is
$e(c)=c\,g(f(c))-g(c)\,f(c)$. The first component alone gives a
second measurement. Summing the vertices from $X$ gives the pair
$(S_c(X),S_c(\Psi X))$ by commutation. Its projection onto $(1,-1)$
measures the difference of the two coordinates of the centroid, scaled
by $r$ when $r$ is invertible in the field.

For $P=(39,25)$ and $R=\Psi P=(50,5)$ over $\mathbb F_{79}$ we obtain the following readings.

| Reading | Starting at $P$ | Starting at $R$ |
|---|---:|---:|
| Local $c$ | 70 | 67 |
| Local edge $e$ | 59 | 1 |
| Sum of the eight vertices | $(62,26)$ | $(26,62)$ |
| Difference $B=S_c-S_c\circ\Psi$ | $36$ | $43=-36$ |
| Polygon area reading $\mathcal A=S_e$ | $69=-10$ | $10$ |
| Area after replacing each vertex $(x,y)$ by $(x^2,y^2)$ | $20$ | $47$ |

The edge itself varies around the first row through
$59,8,73,29,60,70,60,26$. The sign belongs to an accumulated
measurement. Squaring both vertex coordinates preserves the cyclic
action but changes the sum of the two areas from zero to 67.
Thus orbit exchange does not force an arbitrary polygon area to
reverse. For the original vertices $\mathcal A=48B\bmod79$ on all
96 nonzero points. This proportionality follows from the single
independent sign once both totals are known.

### Only one coordinate is needed

The [cubic period](100_torsion-components.md) gives a way to omit the
second coordinate. For our split prime-order models write
$\kappa=(-b)^{(p-1)/3}$. The sum of $c$ over the full rational group
is $\kappa^2$. Subtract $c(O)=1$ and divide by six for the six
orientations of each affine projection. When the two projected cycles
are distinct and exchanged, their combined sum is therefore

$$
T=\frac{\kappa^2-1}{6},\qquad
\boxed{B(X)=2\sum_{i=0}^{r-1}f^i(c(X))-T.}
$$

Here $\kappa=23$ and $T=9$. In particular $2\cdot62-9=36\bmod79$.
The streaming routine needs one projected doubling per vertex and
constant field storage. This removes the $g$ evaluations and determinants.
The cost still grows linearly with $r$.

## What happens to the quaternion area?

Use the [six Eisenstein planes](96_coordinate-potential.md) equivalent
to the two quaternion triples. Write the lift as $(u,v)$ with $u,v$
Eisenstein integers. For the edge $X\to2X$ there are two signed areas
within the individual coordinates, $\det(u,u')$ and $\det(v,v')$,
and four mixed areas. After 24 doublings the point is negated.
Negation sends $(u,v)$ to $(u,-v)$, so opposite edges in the
48-step orbit cancel exactly in all four mixed planes.

After eight doublings the point becomes $-\phi X$. On the two coordinates
this acts by $(u,v)\mapsto(\omega u,-v)$, preserving the two individual
determinants. Consequently the full sum in those planes is six times
the first eight terms. The code also checks the conversion of each full
sum against direct quaternion arithmetic.

| Eight-edge sums | First plane | Second plane |
|---|---:|---:|
| From $P$ | 21 | −22 |
| From $R$ | −35 | −4 |
| Shared part | −7 | −13 |
| Part reversed by $\Psi$, from $P$ | 28 | −9 |

Thus the signed part is $\pm(28,-9)$ in this fixed lift. These are
integer measurements. Their numerical values depend on the choice of
lift, unlike the rescaling-invariant $c$ coordinates.

## Can a local expression replace the sum?

We tested several specific families. The controls use all points to
evaluate proposed identities and ranks. They do not provide an
evaluation method with sublinear setup.

* **One vertex and its successor.** Over $\mathbb F_{79}$ form all
  monomials of total degree at most $d$ in $(c,g(c),f(c),g(f(c)))$.
  For $d=1,2,3$ their evaluation ranks on the 16 projections are
  $5,15,16$. Appending the desired sign column gives $6,16,16$.
  A quadratic cannot give the sign. Cubics already span every assignment
  to these 16 inputs. None of the 79 quadratic characters of $c-a$
  separates the two rows while staying constant along each.
* **Rational functions of $c$.** If $U/V$ takes two distinct constant
  values $a,b$ on the two rows, with no denominator zero, then
  $U-aV$ and $U-bV$ each have $r$ distinct roots. Neither polynomial
  is identically zero. Hence $\max(\deg U,\deg V)\ge r$. The bound
  is sharp for calibrated functions. With $L_+,L_-$ the two monic
  degree-$r$ root polynomials, $(L_--L_+)/(L_-+L_+)$ takes values
  $+1,-1$. A degree bound alone does not bound arithmetic circuit size.
* **Fixed linear combinations of samples.** For a signal $h$ put
  one column per offset $j$ with entries $h(2^j X)$, taking all starts
  $X$ as rows. Doubling the input rotates the coefficient vector.
  With independent columns, a doubling-invariant result requires
  constant coefficients across offsets. This remains true with an
  added constant. For the two integer plane signals on the marked
  model the joint matrix has rank 16 modulo 1009, proving full rank
  over the rationals. It has rank 16 over $\mathbb F_{79}$ too.
  A linear combination involving the mixed planes cannot bypass this
  test, since averaging the result at $X$ and $-X$ removes those
  planes and preserves any doubling invariant.

### Repeating the linear test across models

These are the eight exchanged examples selected by the same conditions
as note 105. The ordered sign uses the cycle containing the least
projected value as the first one. For each model $B$ is nonzero and
$\mathcal A=\alpha B$. On both cycles separately the $r$ shifted
samples of $c$ have rank $r$. The same holds for the edge $e$.
Thus using either signal alone with fixed linear weights requires all
$r$ offsets for a nonconstant invariant on these examples.

| $p$ | $N$ | $r$ | $B$ on first cycle | $\alpha$ | Joint rank of $c,g(c)$ |
|---:|---:|---:|---:|---:|---:|
| 79 | 97 | 8 | 36 | 48 | 16 |
| 103 | 97 | 8 | 30 | 9 | 16 |
| 379 | 409 | 34 | 231 | 10 | 68 |
| 967 | 1009 | 84 | 372 | 544 | 167 |
| 991 | 1009 | 84 | 146 | 874 | 168 |
| 1063 | 1129 | 94 | 232 | 337 | 188 |
| 1447 | 1489 | 124 | 146 | 597 | 248 |
| 1567 | 1489 | 124 | 505 | 212 | 248 |

At $p=967$ the joint matrix has a one-dimensional kernel. Set $w=97$
of order seven in $\mathbb F_{967}$. For every start the checks give

$$
\sum_{j=0}^{83}w^j\big(w^3c_j+g(c_j)\big)=0.
$$

Subtract this relation from the unweighted sum of the same expression.
The weights $1-w^j$ now vanish at all 12 multiples of seven. The
remaining sum $U$ gives $B=(2U-(w^3+1)T)/(w^3-1)$. This uses 72
two-coordinate terms and still needs the intervening doublings in a
sequential walk. It is not a speedup over the one-coordinate formula.

The tests leave open short nonlinear evaluations. They establish why
changing a fixed linear filter or adding more coordinates to a single
quadratic measurement does not yet supply such an evaluation in the
specific families tested here.
