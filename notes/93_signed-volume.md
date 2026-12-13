# Signed volume on three successive edges

Run [the experiment](93_code/volume.py) with `python3 -m notes.93_code.volume`.
It uses the same quaternion lift and [area conventions](92_quaternion-area.md),
including $q(O)=0$. All determinants and direction comparisons are exact.

## What changes at three edges?

Write $q_j=q(P+jT)$ in Hamilton order $(1,i,j,k)$. Take $A,D$ to be the
two area triples **summed before squaring**, in actual Hamilton units.
For $K=\sum_j q_j\wedge q_{j+1}$, the component formulas in note 92 give

$$
V=\|A\|^2-\|D\|^2
=-16(K_{01}K_{23}+K_{02}K_{31}+K_{03}K_{12}).
$$

The parenthesis is the Pfaffian of the skew matrix of $K$. One edge is
simple, and two edges give $(q_0-q_2)\wedge q_1$. In both cases $V=0$.
For three edges only the first and third have no shared vertex. Hence

$$
\boxed{V(P,T)=-16\det(q_0,q_1,q_2,q_3).}
$$

Equivalently, the code takes the negative determinant of the four doubled
rows. The determinant measures the oriented parallelotope based at the
quaternion origin. Four positions alone span at most three affine dimensions.
For longer paths the formula sums determinants over all disjoint edge
pairs, so a four-edge total differs from a sliding three-edge reading.

For $E:y^2=x^3+3$ over $\mathbb F_{79}$ and $P=T=Q=(25,67)$, the window
$Q,2Q,3Q,4Q$ has $A=(-7,-15,-25)$ and $D=(5,33,-11)$. Thus
$V=899-1235=-336$ and the determinant is $21$. A direction alone retains
the sign and zero test. Scaling both triples by $c$ scales $V$ by $c^2$.

## Point addition and reversal

Sliding the start to $P+T$ drops the first row and appends $q_4$.
Moving the dropped row past the three shared rows costs a minus sign, so

$$
V(P+T,T)-V(P,T)=-16\det(q_1,q_2,q_3,q_4+q_0).
$$

The last sum is in quaternion coordinates. Point addition occurs before
lifting. The formula measures the change using the shared three positions
and the two outside positions.

| $m$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Slide the start, $V(mQ,Q)$ | −336 | 336 | 656 | −1592 | −464 | 304 |
| Change the step, $V(Q,mQ)$ | −336 | −56 | −4688 | 416 | 984 | 376 |

The sign can change while continuing forward. Doubling the point step
also fails to double the volume. For arbitrary $S$, the exact step-change
rule follows by expanding the determinant in rows $1,2,3$ with increments
$q(P+jT+jS)-q(P+jT)$. The first row stays fixed. The seven nonempty
choices of increment rows give the correction to $V(P,T)$ after multiplying
by $-16$.

| Operation | Effect on $V$ | Reason |
|---|---|---|
| Reverse the same path $(P,T)\mapsto(P+3T,-T)$ | Preserved | Both triples change sign, or equivalently the four rows reverse by six swaps |
| Negate all curve points $(P,T)\mapsto(-P,-T)$ | Preserved | $(u,v)\mapsto(u,-v)$ flips two real axes |
| Apply CM to both $(P,T)\mapsto(\phi P,\phi T)$ | Preserved | $(u,v)\mapsto(\omega u,v)$ has determinant one |
| Multiply every quaternion by fixed units $lq r$ | Preserved | Both multiplications preserve orientation and norm |
| Quaternion conjugation | Negated | Three imaginary axes flip and the two area triples exchange |
| General real linear frame change $g$ | Multiplied by $\det g$ | Determinant multiplicativity |

The code checks all 576 pairs of Hurwitz units and all 1,152 cell actions
on the marked window. Exactly 576 cell actions flip its volume. Curve
negation and quaternion conjugation are different involutions.

Changing $T$ to $-T$ at the **same** start generally samples a different
path. In fact $V(P,-T)=V(P-3T,T)$. Combining reversal with point negation gives

$$
V(P,T)=V(-P-3T,T).
$$

For odd group order, the volume as a function of window midpoint
$M=P+3T/2$ is even. This gives a precise reflection center for the trace.
On the marked curve, the 96 steps give 16 distinct histograms of volume
over all starts, exactly the 16 orbits under negation and CM. Summing each
histogram to just one total leaves 15 distinct totals.

## Does nonzero volume explain distinguishability?

For each model enumerate all starts and nonzero steps. A window is ambiguous
if its six-component direction vanishes or occurs for another step at any
start on the same model. Opposite rays remain distinct.

| Sample | Windows | Zero volume | Ambiguous with zero volume | Ambiguous with nonzero volume |
|---|---:|---:|---:|---:|
| Marked curve | 9,312 | 558 | 0 | 0 |
| 26 twist representatives | 257,022 | 10,470 | 24 | 0 |
| 167 models, all coefficients | 1,132,824 | 64,272 | 84 | 30 |

The sweeps overlap. Both keep prime group orders above 3 and split primes
$p\equiv1\pmod3$. The first uses the six representatives from note 92 for
$p<200$. The second takes every nonzero $b$ for $p<110$. All 24 ambiguous
windows in the first sweep touch $O$. In the second sweep 72 of the 84
ambiguous zero-volume windows touch $O$. On the marked curve 384 of 558
zero-volume windows touch $O$, leaving 174 other dependent quadruples.

### An exact nonzero collision

On $y^2=x^3+34$ over $\mathbb F_{79}$, each row below gives
$A=(5,-15,-15)$, $D=(-5,-5,-5)$ and $V=400$.

| Start | Step | Direction after adding a fourth edge |
|---|---|---|
| $(6,31)$ | $(38,1)$ | $(33,-15,4,-5,-10,-35)$ |
| $(14,31)$ | $(36,1)$ | $(-18,-13,2,-18,12,7)$ |
| $(59,31)$ | $(5,1)$ | $(21,23,-45,-5,-55,5)$ |

The rows form one CM orbit. In the two real coordinates of each Eisenstein
limb the mixed area matrix is

$$
\sum_{j=0}^2(u_jv_{j+1}^{\mathsf T}-u_{j+1}v_j^{\mathsf T})=0.
$$

Only the two within-limb plane areas remain. CM rotates the $u$ plane
with determinant one and fixes the $v$ plane. Both areas survive unchanged,
although their product is nonzero. A fourth edge separates these three
directions. The scalar volume trace stays identical for synchronized
CM-related paths at every length.

Nonzero volume certifies four independent lifted positions. The accumulated
area can still have a symmetry that the individual positions lack.
