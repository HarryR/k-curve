# Exact recovery across missing CF digits

Given a canonical frame with a known prefix and scale, the curve
equation, canonical height bound, and exact lift cell constrain the
missing digits. This follows the point-operation checks in
[Note 63](63_point-operations-and-reduced-frames.md).

## One missing digit gives an affine line

Suppose the exact prefixes and scales of two point frames are given,
with one CF digit missing from each. For a prefix with fold columns
$v,w$ and scale $s$, a child digit $q$ gives the lifted coordinate
vector $s(qv+w)$. In the base field this is an affine line parametrized
by $t=\operatorname{ev}(q)$. Its intersection with the curve is a
polynomial in $t$ of degree at most three. For each root, re-encode its
point and keep it only if the address appends exactly one digit to the
original prefix at the original scale. Thus an infinite set of
possible Eisenstein digits gives at most three candidate point
endpoints for each prefix.

The script finds two ambiguous prefixes on $y^2=x^3+164$ over
$\mathbb F_{2281}$, each varying both coordinates when a digit is
appended. A scan of this small curve provides independent expected
sets for checking the polynomial solver.

| Prefix | Exact scale | Valid child points |
| --- | --- | --- |
| $[5+2\omega,-1+\omega]$ | $1$ | $(102,377)$, $(1729,579)$ |
| $[-\omega]$ | $\omega$ | $(105,1097)$, $(204,1609)$, $(1308,1858)$ |

### Construct the two digits together

The known sum can enter the digit equations directly. Let $P(t)$ and
$Q(u)$ be the affine field lines for the two missing digit slots, and
put $T=-R$. For distinct endpoints off $T$, the relation $P+Q=R$
means that $P(t),Q(u),T$ are collinear. When $T$ is off both lines,
projection through $T$ sends a point on the first line to a point on
the second. In the two digit coordinates the collinearity equation
is $A(t)+B(t)u=0$, with $A$ and $B$ of degree at most one.

Substitute $u=-A(t)/B(t)$ into the right curve equation and clear the
denominator. The result is a polynomial in $t$ of degree at most
three. Take its gcd with the left curve polynomial *before* factoring
either one. A constant gcd rejects the construction outright. Roots
of a nonconstant gcd give the two field digit values together. The
exact frame check verifies the scale and every visible digit. Roots
with a pole in the projection are excluded. Repeated endpoints use
the tangent check. A centre on either line uses the two independent
line intersections as a fallback.

With the prefixes in the table above, the target $(368,1932)$
produced a linear gcd and constructed the single pair shown above.
The opposite target $(368,349)$ produced a constant gcd. The same
construction recovered $((102,377),(7,760))$ in a fixture with one
*interior* digit hidden in each frame. In that case the known suffix
is simply multiplied on the right before taking the first column, so
the dependence on the missing digit stays affine. On secp256k1, the
penultimate prefixes of `[5]G` and `[7]G` with target `[12]G` also
produced a linear gcd and recovered their exact endpoints.

This gives a local constructor with a specified sum and two specified
frame masks. Each mask has one free slot and a known scale. The curve
equations enforce base-field point membership. A subgroup restriction
would supply a further membership condition. At this
size, the independent endpoint lists already have at most three
entries, and no speed advantage has been established. The construction
supplies a compatibility test on the digit equations themselves. For
longer gaps the open question is whether a partial fold can enforce
enough of that relation to prune before either complete endpoint is
available.
[Coupled constructor](62_code/fold_spectrum.py)

With two unrestricted missing digits the vector is
$s((q_1q_2+1)v+q_2w)$. Over the base field, any coefficients
$(a,b)$ in the scaled-column basis with $b\ne0$ can be obtained by
setting the evaluated digits to $(a-1)/b$ and $b$. So the line
constraint is specific to one missing digit in the field model.

## The canonical height bound for longer suffixes

The exact Eisenstein digits are more restricted than their field
values. For the current and previous denominators $C,D$, appending
$q$ gives $C'=qC+D$. The canonical rule puts $C/C'$ in the
Voronoi hexagon of circumradius $1/\sqrt3$. Consequently
$N(C')\ge3N(C)$ at each step after the first digit.
[Canonical addressing proof](01_canonical-cf-proof.md)

The final lifted $y$ coordinate is $s C_{\rm end}$, represented in
the Voronoi cell of $\pi\mathbb Z[\omega]$ with $N(\pi)=p$. Its
norm is at most $p/3$. With $k$ digits still missing, the next
digit must therefore satisfy

$$
N(qC+D)\ \le\ \left\lfloor\frac{p}{3^k N(s)}\right\rfloor.
$$

This is a finite disk of Eisenstein digits centred at $-D/C$.
The script enumerates it using integer coordinates, applies
the canonical child rule, and carries the exact fold to the next
step. With one digit left it uses the lift cell test below when
the last-digit disk is small, and a line–curve solve on wider disks.
[Continuation solver](62_code/fold_spectrum.py)

On the toy curve above, the bounded search reproduced both complete
candidate sets from the independent point scan for the selected
two- and three-digit fixtures. The three-digit prefixes are the
parents of the two-digit prefixes. In both cases the left endpoints
were $(7,760)$ and $(2070,149)$, and the right endpoints were
$(10,807)$ and $(1105,318)$.

| Fixture | Digits missing | Height-admitted branches, left / right | Canonical rejections | Of which norm 3 or 4 | Leaf visits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Toy curve | 2 | 57 / 75 | 12 / 12 | 5 / 5 | 45 / 63 |
| Toy curve | 3 | 2,481 / 1,651 | 1,185 / 908 | 548 / 404 | 1,206 / 672 |
| secp256k1 | 2 | 124 / 133 | 14 / 12 | 7 / 5 | 110 / 121 |

The secp256k1 prefixes are at depths 77 and 72, respectively.
Each prefix had exactly one canonical endpoint.
These counts are for the stated fixtures. They show why suffix length
and prefix height matter together: the squared radius of the next-digit
disk is proportional to $p/(3^kN(s)N(C))$. With a late prefix it
can be small even over a large field. With an early prefix the
same bound can leave a large search.

## Asymptotic cost of a missing suffix

For a nonempty prefix and known scale, put
$H=p/(3N(s)N(C))$. This is the maximum factor by which the
denominator norm can still grow. A suffix of length $k$ requires
$H\ge3^k$. At level $j$ of the search, a surviving denominator
$C_j$ already has $N(C_j)\ge3^jN(C)$. Reserving the remaining
growth shows that every next-digit disk has squared radius at
most $H/3^{k-1}$. This bounds the branching, counting Eisenstein
lattice points, by $O(1+H/3^{k-1})$ per node.

There is also a bound on the total number of canonical nodes.
Write $r=D/C$ at the prefix, and let $(U,V)$ be the first column
of a length-$j$ suffix fold. The growth factor is
$A_j(r)=U+rV=\prod_{i=1}^j(q_i+r_{i-1})$, with
$r_0=r$ and $r_i=1/(q_i+r_{i-1})$. At the actual canonical prefix,
$|q_i+r_{i-1}|\ge\sqrt3$ and $|dr_i/dr|\le3^{-i}$. Thus

$$
\left|\frac{V}{U+rV}\right|
=\left|\frac{A'_j(r)}{A_j(r)}\right|
\le \frac1{\sqrt3}\sum_{i=0}^{j-1}3^{-i}
\le \frac{\sqrt3}{2}.
$$

Since $|r|\le1/\sqrt3$, both $U$ and $V$ are
$O(|A_j(r)|)$. A node with budget for the remaining $k-j$ steps has
$|A_j(r)|^2\le H/3^{k-j}$. The two Eisenstein coefficients together
give four lattice coordinates. Each pair $(U,V)$ fixes the full
first column, hence the canonical address. There are
$O((H/3^{k-j})^2)$ such nodes at each nonempty level, and the sum
over levels is $O(H^2)$. This counts canonical nodes. The loop
over rejected digits, integer arithmetic and polynomial factoring
have their own costs.

If the suffix length is unknown, the height bound still limits it to
$\lfloor\log_3 H\rfloor$. Without reserving growth for a particular
length, every visited node has $|A_j|^2\le H$. The pair $(U,V)$ is
unique across depths as well, giving the same $O(H^2)$ node upper
bound for a single traversal over all lengths. The experiments here
give the solver the length so it can use the tighter lookahead.

## Fixed gap length and visible suffixes

The search treats the last digit separately. A known suffix after
the gap preserves the affine dependence on that digit, since its
fold is a fixed right factor. Each leaf uses either a line
intersection or a disk of bounded radius.

Let $(U_S,V_S)$ be the first column of the visible suffix fold, of
length $\ell$. When the entire word is canonical, the suffix multiplies
the denominator by $A_S(r)=U_S+rV_S$ at the ratio $r$ just after
the gap. The derivative bound above gives
$|U_S|\le |A_S(r)|+|r||V_S|\le(3/2)|A_S(r)|$.
The suffix therefore consumes a factor of at least
$G=\max(3^\ell,4N(U_S)/9)$ in the denominator norm
bound. For a terminal gap set $G=1$.

For a contiguous gap of $k$ digits after a nonempty prefix, put
$B=H/(3^kG)$. If $B<1$ the mask is impossible. Otherwise, write
$g_i=N(C_i)/N(C_{i-1})$ for a gap step's growth. At depth $j$
the height test requires $\prod_{i=1}^j(g_i/3)\le B$.
Each enumerated step has $g_i\ge3$ if it passes the canonical
test. In the shell $2^e\le g_i/3<2^{e+1}$ there are $O(2^e)$
possible Eisenstein digits, by the area bound for a disk centred
at $-D/C$. For $j$ canonical steps the shell exponents sum to
at most $\lfloor\log_2 B\rfloor$. Counting tuples of exponents
with each possible sum gives $O_j(B(1+\log B)^{j-1})$
nodes at level $j\ge1$. The same bound covers tested digits at that
level by placing a rejected final step with $g_j<3$ into the first
shell. The cost of scanning the integer bounding box has the same
bound because its area is proportional to the disk area.

Taking $j\le k-1$ gives the following counts of digit tests and
leaf visits for fixed $k$. Arithmetic, checking the visible suffix,
factoring a polynomial of degree at most three, and re-encoding its
roots incur additional costs. The constants in the shell count depend
on $k$.

| Missing digits $k$ | Search work for this traversal as $B$ grows |
| ---: | ---: |
| 1 | One leaf |
| 2 | $\Theta(B)$ |
| 3 | $\Theta(B(1+\log B))$ |
| Fixed $k\ge2$ | $\Theta_k(B(1+\log B)^{k-2})$ |

For the matching lower bound on this traversal, use shells whose
exponents are all greater than a fixed constant. Each annulus
contains $\Omega(2^e)$ lattice points uniformly in its centre, and
the canonical child rule accepts every digit of norm greater than
four. Fix $j=k-1$ and sum the exponents to
$\lfloor\log_2 B\rfloor-j$. Every sequence of digits in those shells
fits under the budget, even at the upper edge of each shell. There
are $\Theta_j((1+\log B)^{j-1})$ such exponent tuples as $B$
grows, each producing $\Omega_j(B)$ leaves. The solver reaches
those leaves even if the final line intersection yields no valid
point. This lower bound measures the traversal, with no claim about
the cost of other algorithms.

If $N(s)N(C)$ grows as $p^\alpha$ and $G$ grows as $p^\beta$,
then for fixed $k$ and $\alpha+\beta<1$ the bound is
$O_k(p^{1-\alpha-\beta}(1+\log p)^{k-2})$ for $k\ge2$.
When $N(s)N(C)G$ is proportional to $p$, the number of search steps
is bounded independently of field size. The bounds cover known-scale
gaps with a nonempty prefix. The earlier $O(H^2)$ canonical-node bound
also applies when the suffix length varies.

## The lift cell restricts the last digit before a curve check

With one digit $q$ still free, the prefix, scale and visible suffix
give the exact lifts $X(q)=x_1q+x_0$ and $Y(q)=y_1q+y_0$.
Both coordinates must be the canonical representatives modulo
$\pi$. In particular, both norms are at most $p/3$. Each nonconstant
coordinate gives a disk for $q$, centred at $-x_0/x_1$ or $-y_0/y_1$.
The larger step norm gives the smaller disk. The solver enumerates
that disk when its squared radius is at most 16 and checks the
other norm bound, the canonical child rule for $q$ and every suffix
digit, and the exact lift of each resulting coordinate. Only
digits that satisfy all those tests reach the curve equation. The
radius cutoff is a work limit for this experiment. Wider disks use
the cubic intersection.

For the toy point $(7,760)$, keeping its first digit and hiding
the next two or three gives a single valid endpoint in both cases,
confirmed by the exhaustive point scan. The table counts the work
at the leaves. Direct checks evaluate the curve equation on digits
that passed the lattice and canonicality tests.

| Gap | Leaf visits | Leaves rejected before curve arithmetic | Polynomial solves | Lattice digits | Direct curve checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| Toy interior, two digits | 95 | 77 | 2 | 1,501 | 50 |
| Toy interior, three digits | 1,170 | 995 | 0 | 16,622 | 632 |
| secp256k1 terminal, depth 77 | 110 | 57 | 4 | 1,973 | 488 |
| secp256k1 terminal, depth 72 | 121 | 38 | 13 | 2,415 | 682 |

The measured effect is at the last digit. The norm and cell tests
screen exact digits before evaluating the curve and leave the
preceding traversal bound in place.

## Moving the gap and hiding the scale

With only one digit hidden, the line argument works anywhere in
the word. If $L$ is the prefix fold and $(u,v)$ is the first column
of the known suffix fold, the endpoint is
$sL(qu+v,u)^{\mathsf T}$. At fixed scale this is affine in the
field value of $q$. It intersects the curve in at most three
points, or gives a single projected point if it is constant.
Likewise, knowing the whole word while hiding the scale gives a
line through the origin and at most three affine point candidates.

Two separated gaps also usually remove the field-level line bound.
Let the known fold between the gaps have top row $(a,b)$, and
let the suffix after the second gap have first column $(u,v)$.
Just before applying the first missing digit the transformed
column is $(z,w)$ with $z=a(q_2u+v)+bu$ in the field. The first
missing digit turns it into $(q_1z+w,z)$. If $au\ne0$, one can
choose any $z\ne0$ with $q_2$ and then any first coordinate with
$q_1$. The condition $au=0$ is the exceptional case in which the
second coordinate is fixed. This is a statement about the field
parameters. Exact canonical addresses still constrain both digits.

To compare positions beyond that bound, the script catalogues all
affine points on the toy curve. It masks a block at the beginning,
middle or end of the canonical word. A candidate must have the same
total depth and visible digits, and the same scale when it is supplied.
Within each gap length the three placements use the same eligible
points, with at least two digits left visible. The output also reports
the common depth-five-or-more cohort, so the gap lengths can be
compared on the same points.

| Digits hidden | Eligible points | Ambiguous with known scale, first / middle / last | Ambiguous with hidden scale, first / middle / last |
| ---: | ---: | ---: | ---: |
| 1 | 2,022 | 0 / 16 / 60 | 174 / 361 / 468 |
| 2 | 1,182 | 108 / 233 / 450 | 452 / 812 / 882 |
| 3 | 126 | 6 / 2 / 72 | 18 / 39 / 114 |

With the whole word visible, hiding the scale alone left 15 of 2,367
points ambiguous, with up to three candidates per word. Hiding the
last two digits and the scale gave up to 23 candidates. On the same
126 depth-five-or-more points, hiding the tail left 0, 24 and 72
ambiguous points for one, two and three digits with known scale.
With hidden scale the counts were 0, 36 and 114. These are catalogue
results on one toy curve. The bounded solver above covers contiguous
interior gaps with a known scale. A multi-digit initial gap and a
hidden scale fall outside that bound.

## Reproduction

Run from the repository root.

```sh
python3 notes/62_code/fold_spectrum.py --canonical-gaps
python3 notes/62_code/fold_spectrum.py --coupled-construction
```

[Experiment script](62_code/fold_spectrum.py)
