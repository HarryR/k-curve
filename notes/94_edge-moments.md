# What disappears when three edges are added?

Run [the experiment](94_code/moments.py) with `python3 -m notes.94_code.moments`.
We revisit the [signed-volume collisions](93_signed-volume.md) using
the same three edges, with no fourth sample of the motion required.
For four positions $q_j=q(P+jT)$, write $K_j$ for the six-component
[area pair](92_quaternion-area.md) from $q_{j-1}$ to $q_j$.

## Separate traversal from variation

| Reading | Definition | On retracing the path |
|---|---|---|
| Total $S$ | $K_1+K_2+K_3$ | $-S$ |
| Outer difference $F$ | $K_3-K_1$ | $F$ |
| Second difference $H$ | $K_1-2K_2+K_3$ | $-H$ |

Retracing sends $(K_1,K_2,K_3)$ to $(-K_3,-K_2,-K_1)$.
The reversed start and step are $(P+3T,-T)$. Thus $F$ alone always
merges opposite steps in this odd-order experiment with unknown start.
All three readings transform under a common quaternion frame change by
the same linear action as an individual area pair.

On $y^2=x^3+3$ over $\mathbb F_{79}$, start and step both $(25,67)$,
the measured triples in Hamilton units are

| Reading | $A$ | $D$ |
|---|---|---|
| $S$ | $(-7,-15,-25)$ | $(5,33,-11)$ |
| $F$ | $(7,-13,-31)$ | $(-5,23,-17)$ |
| $H$ | $(11,39,29)$ | $(23,-21,43)$ |

Before normalization we recover every edge exactly.

$$
K_1=\frac{2S+H-3F}{6},\qquad K_2=\frac{S-H}{3},\qquad
K_3=\frac{2S+H+3F}{6}.
$$

One common direction for all three readings retains the three edges
up to one positive scale. Normalizing the readings individually would
discard their relative magnitudes.

## The order-97 CM collision

On the $b=34$ model over the same field all three windows have
$S=(5,-15,-15,-5,-5,-5)$ and signed volume 400.
Inspect just the $i$ component of the first quaternion triple.

| Start | Step | $F_{A,i}$ | $H_{A,i}$ |
|---|---|---:|---:|
| $(6,31)$ | $(38,1)$ | 51 | 59 |
| $(14,31)$ | $(36,1)$ | 39 | −49 |
| $(59,31)$ | $(5,1)$ | −18 | −22 |

The individual edges retained the differences that canceled in the sum.
Either column restores separation within this triple.

## All starts and steps

For split primes $7\le p<200$, take every $1\le b<p$ with prime group
order above 3. Compare windows within each model. A window counts as
ambiguous when the observation is shared by different steps, or when a
requested direction is zero. A direction divides the entire concatenated
tuple by its positive gcd. Raw values retain the scale. The code uses
doubled components throughout. The 26 twist representatives are a separate
overlapping check. The two columns below are disjoint.

| Ambiguous windows by observation | 167 models, $p<110$ | 182 models, $110\le p<200$ |
|---|---:|---:|
| Windows tested | 1,132,824 | 4,842,576 |
| Direction of $S$ | 114 | 0 |
| Direction of $F$ | 1,132,824 | 4,842,576 |
| Direction of $H$ | 168 | 60 |
| Direction of $(F,H)$ | 60 | 0 |
| Direction of $(S,F)$ or $(S,H)$ | 48 | 0 |
| Direction of $(S,F,H)$ | 48 | 0 |
| Direction of $S$ plus any one appended coordinate of $F$ or $H$ | 48 | 0 |
| Raw $S$ | 12 | 0 |
| Raw $S$ with any one appended coordinate of $F$ | 0 | 0 |
| Direction of $S$ with any one appended chord coordinate | 0 | 0 |

Each individual coordinate choice was checked separately. Appending
coordinates can only split existing nonzero rays, so the script rechecks
the ambiguous subset for these refinements, including all zero rows.
The larger models supply no new collisions of $S$ to test those fixes.

### Why the last 48 survive

On $(p,b)=(37,32)$ consider the two paths

- $(9,13)\to(1,25)\to O\to(1,12)$
- $(15,22)\to(9,13)\to O\to(9,24)$

The convention $q(O)=0$ makes the last two edge readings zero.
The first edges have values $(-4,2,-2,2,4,2)$ and four times that vector.
Thus $(S,F,H)=(K_1,-K_1,K_1)$ in both cases up to scale.
No linear combinations of these edges followed by common direction
normalization can separate this pair. All 48 residual windows touch $O$
on the models $(37,32)$ and $(109,30)$.

### A chord control

Let $C$ be the area pair from $q_0$ directly to $q_3$. This uses the same
observed positions and compares the condensed step $3T$ with the walk.
Appending one component $C_j$ to $S$ before normalization passed every
tested model. Keep the readings separate. In the smaller-field sweep
$S+C$ had 294 ambiguous windows and the closed polygon $S-C$ had 4,182.
Closing replaces the sum by the area of the quadrilateral and removes
its dependence on the quaternion origin.

The seven-coordinate comparison is an empirical result in this frame.
It assumes observed paths, exact coordinates and a labeled comparison
set. It gives no proof of minimality or universal recovery from endpoints.

## Combining longer blocks

For a block of $n$ observed edges indexed from zero, set $w_j=2j-(n-1)$.
Keep the length and the three centered moments

$$
B_r=\sum_j w_j^r K_{j+1},\qquad r=0,1,2.
$$

For three edges these are $S,2F,4(2S+H)/3$. Reversal multiplies $B_r$
by $(-1)^{r+1}$. When concatenating blocks $L,R$ of lengths $m,n$, the
left weights shift by $-n$ and the right weights by $m$. Expanding gives

$$
\begin{aligned}
B_0 &= L_0+R_0,\\
B_1 &= L_1-nL_0+R_1+mR_0,\\
B_2 &= L_2-2nL_1+n^2L_0+R_2+2mR_1+m^2R_0.
\end{aligned}
$$

This combines unnormalized summaries without replaying edges. It is
associative because the weights refer to the final block center.
The script compares every split of every prefix of the marked 97-edge
cycle against direct summation, 4,656 splits in total. Longer blocks
generally lose higher moments. This law summarizes an observed walk
and does not replace the walk by its endpoint chord.
