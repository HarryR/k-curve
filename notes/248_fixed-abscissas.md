# Which terms can we omit before interpolation?

[Cutoff calculation](248_code/cutoff.py) · [20 links](248_code/cutoff.csv) · [Endpoint checks](248_code/probe.py) · [136 schedules](248_code/calls.csv)

**Hold the column abscissas fixed and deform the short Weierstrass
coefficients.** The differences of abscissas then cost no degree in
the deformation parameter. The apparent poles at vertical tangents
cancel in the confluent determinant. On the ten models this puts
the sufficient cutoff between 1,102 and 5,023. The previous
cutoffs ranged from 138,852,864 to 1,238,579,712.

[Note 247](247_rotations-and-twists.md) tested whether the sphere
annihilates individual formal Laurent powers. Here the surviving
powers can still contribute. We prove that the requested endpoint
can be recovered from a shorter prefix of the **combined** series.

## 1. A pencil with a split node

Use characteristic $p>3$ and the existing transformed columns
$(x_i,y_i)$ of $y^2=x^3+b$ with distinct abscissas and nonzero
ordinates. Choose $\gamma_0\ne0$, $d=\gamma_0^2/12$, avoiding
$d^3=-b$ and $x_i=d,-2d$. Set

$$
 E_S:\quad y^2=x^3+A(S)x+C(S),\qquad
 A=-3d^2(1-S),\qquad C=2d^3(1-S)+bS .
$$

At zero the cubic is $(x-d)^2(x+2d)$ with tangent slopes
$\pm\gamma_0/2$ at the node. The derivative of $4A^3+27C^2$
there is $108d^3(b+d^3)\ne0$. At one we recover the input.
Each $x_i$ is constant. Each initial ordinate square is nonzero.
A single quadratic extension suffices for all initial ordinates.
At most $2s+3$ values of $d$ are excluded for $s$ columns, so
the first $2s+4$ distinct nonzero square scales divided by twelve
suffice when available. The planner checks the actual choices.

In the [manuscript Tate coordinates][chart], complete the square
and remove the quadratic term. Put

$$
 a(t)=A_4(t)-1/48,\qquad c(t)=A_6(t)-A_4(t)/12+1/864.
$$

Then $x=\gamma^2(X+1/12)$ and $y=\gamma^3(Y+X/2)$ give the
short equation. Take $S=1+\gamma^4 a(t)/(3d^2)$ and solve
$C(S)-\gamma^6 c(t)=0$. At $t=0,\gamma=\gamma_0$ the derivative
in $\gamma$ is $-4(b+d^3)/\gamma_0$. Hence the chart exists by
coefficient recursion. Both discriminants have simple zeros, so
$S(t)$ has order one. The nodal parameters solve
$u_i/(1-u_i)^2=x_i/\gamma_0^2-1/12$. The exclusions above ensure
simple reciprocal roots and distinct pairs.

Retain [the two-ordinate projection][projection] in every column.
In the squarefree basis it replaces each remaining ordinate by
the input $y_i$ **after** all products have been reduced. We give
the degree bound for this projection below. No degree bound of
that size on a single branch is assumed.

## 2. Remove the apparent ordinate denominators

Work universally over $\mathbb F_p[A,C,x_1,\ldots,x_s]$ with
$y_i^2=f(x_i)=x_i^3+Ax_i+C$, free on the squarefree ordinate
monomials. For a nonzero integer index $v$ put

$$
 L_v=\prod_{i<j}(x_j-x_i)^{\max(0,v_i v_j)} .
$$

**Claim.** $L_v W_v$ is polynomial in this free algebra.

In the [confluent formula][net] the same-sign differences are
exactly $L_v$. For a cluster of $m=|v_i|$ rows, put $h=\binom m2$.
The formula also contains $(\pm2y_i)^h$ and the coefficient
rows of orders $0,\ldots,m-1$ in the local variable $x-x_i$.
This computation permits denominators supported on $f(x_i)$.

Now use the variable $y-\epsilon_i y_i$ for this cluster instead,
where $\epsilon_i$ is the sign of $v_i$. Solve for $x$ by formal
recursion with denominator $f'(x_i)=3x_i^2+A$. The triangular
change of rows multiplies the determinant by
$(2\epsilon_i y_i/f'(x_i))^h$. Thus the old determinant times
the ordinate factor can be written using only powers of $f'(x_i)$
in this cluster's denominator. The change is made on the generic
fibre where both charts work. No factorial division is involved.

Use the second chart in every cluster. Each squarefree coefficient
now has two denominator descriptions, supported on $\prod_i f(x_i)$
and on $\prod_i f'(x_i)$. These polynomials are coprime in the
universal polynomial ring since each $f(x_i)$ is monic linear in
$C$ and all derivatives are independent of $C$. Unique factorization
proves the claim. This cancellation occurs **before** substituting
the one-parameter family.

For the regular odd quotient $C_{m,v}$, the corresponding clearing
factor is $L_v^{m^2-1}$. To verify it use the [regular expression][regular]
in $W_v^2$ and $X_v=x_k W_v^2-W_{v+e_k}W_{v-e_k}$. For a given
pair $i,j$ choose $k$ outside that pair. Both indices $v\pm e_k$
have the same entries at $i,j$ as $v$. Either argument therefore
costs at most $2\max(0,v_i v_j)$ at that difference. The expression
has homogeneous argument degree $(m^2-1)/2$. The identity holds
with any $k$ because generically $X_v=W_v^2x(R_v)$. If needed,
adjoin an unused column for this proof, then use independence of
the dummy variable. At $v=0$ the regular quotient is $m$.

## 3. Bound the degree once per link

Use the usual weights $2,3,4,6$ on $x,y,A,C$. Reduction of
$y_i^2$ preserves weight. Write
$D_v=\sum_i v_i^2-\sum_{i<j}v_i v_j$. The weights of $W_v$
and $C_{m,v}$ are $D_v-1$ and $(m^2-1)D_v$ by the determinant
and composition identities, as in [note 241](241_cm-interpolation.md).
Clearing the pair differences replaces $D_v$ in both by

$$
 B_v=D_v+2\sum_{i<j}\max(0,v_i v_j)
     =\frac{\|v\|_1^2+\|v\|_2^2}{2}.
$$

All $L_v$ are nonzero **constants** on this pencil. We use them
to bound the degree of each term separately. No common product
of these factors has to be constructed. For each digit vector
add the weights $B_v-1$ for ordinary factors and $(m^2-1)B_v$
for quotients, counting multiplicities. The zero ordinary net
can be discarded. After reducing the whole product, the projection
replaces the remaining $x_i,y_i$ by constants. Each occurrence of
$A$ or $C$ costs at least four units of weight and contributes at
most one degree in $S$. The degree cap is the floor of **the total**
divided by four. Rounding each factor down early would miss products
of ordinates. External column multipliers and the CM phase are
independent of $S$.

For $v=a+Mx$ and $\|x\|^2=J$ the code uses

$$
 \begin{aligned}
 \|v\|_1 &\le \|a\|_1+
 \left\lfloor\sqrt{J\sum_j(\sum_i|M_{ij}|)^2}\right\rfloor,\\
 \|v\|_2^2 &\le \|a\|_2^2+
 \left\lfloor 2\sqrt J\|M^t a\|_2\right\rfloor+
 J\|M^tM\|_\infty .
 \end{aligned}
$$

These follow by Cauchy–Schwarz and the maximum absolute row sum
bound for the symmetric Gram matrix. Take the minimum with the
respective bounds from $|v_i|\le |a_i|+\lfloor\sqrt J\|M_{i,*}\|_2\rfloor$.
This costs polynomial work in the matrix dimensions. There is no
iteration over scalar candidates or sphere tuples.

For [the cone bounds][slopes] also keep $K\ge1$ and $K\ge m^2$
for each actual quotient multiplier. This suffices for the
reflected estimate $m\le\sqrt K$. The middle and last bounds
follow directly from the slope inequalities for any $K>0$.
The manuscript's convenient $4Y^2$ floor is unnecessary here.
The slope breakpoints must be rebuilt with the new $K$. The
upper bound $K\le Y^2 2^{O(\sqrt n)}$ remains valid. No new
leading exponent follows.

## 4. What disappears?

For the same ten mixed plans, center zero, width two, energy
five and $g=3$, the table counts the distinct Laurent powers of
each quotient through its link cutoff using [note 246](246_laurent-support.md).

| Link | Previous $K$ | Revised $K$ | Previous powers | Revised powers |
|---|---:|---:|---:|---:|
| $p=139$, first | 180,656,640 | 1,786 | 381,745 | 1,199 |
| $p=139$, second | 436,455,936 | 1,821 | 125,349 | 255 |
| $p=229$, first | 581,663,232 | 4,758 | 684,987 | 1,959 |
| $p=229$, second | 1,153,313,280 | 4,758 | 1,539,541 | 3,127 |
| Sum across 20 links | 10,410,877,440 | 59,519 | 11,351,059 | 28,265 |

Three links have no quotient. The other 17 have one each.
**11,322,794 quotient powers fall outside the new budgets.**
These counts describe an explicit Laurent representation.
The Gaussian schedule handles such powers implicitly and has
its own independent accounting below. The 193 degree-zero
powers in note 247 all remain.

There is also a whole group to omit. On a non-reflected slope
with degree at most $K$ we have $|\nu|\le
\lfloor(1+\sqrt{1+8K})/2\rfloor$ and $|k+1/2|\ge1/2$.
Thus any slope group starting at $B^{2j}/(4K)$ is empty if

$$
 B^{2j}>8K\left\lfloor(1+\sqrt{1+8K})/2\right\rfloor .
$$

This strict test avoids all boundary conventions. At $j=g$
it discards the final slope on all 17 quotient links. Those
last groups were already outside the paired split comparison
in note 245, so we claim no double saving.

### The cost that remains

[The schedule calculation](248_code/schedule_cost.py) recomputes
the 136 rows of [note 245](245_spectral-support.md), including
both parity branches where required. It keeps the previous
redundant digit levels, recomputes the enlarged supports, node
counts, weights, intervals and window budgets, and rounds the
required interpolation extension up to a multiple of the initial
ordinate extension degree. The chosen six-column pencils all
need a quadratic extension for the initial ordinates. The revised
node plans all fit in relative degree six.

The total planned nodes per row fall by factors between 944 and
918,350. The revised upper count of unrestricted Gaussian calls
is below the previous lower count divided by 512 in every row.
For the first unsplit reflected group over $p=139$ the base-two
logarithm of planned calls falls from 348.35 to 333.52.
Even the smallest revised lower count exceeds $2^{321}$ calls.
The comparison retains one ordinate branch, one side, one
auxiliary evaluation and one outer frequency per node. It excludes
full CRT, arithmetic per call and branch recombination. The large
schedules have not been executed. Neither an end-to-end speedup
nor a crossover with rho follows from these counts.

## 5. Verification

[The probe](248_code/probe.py) solves the new chart and both
ordinate branches on two fixed columns. For this separate check
it chooses a split scale so all series arithmetic stays in the
base field. It projects all four branches of six ordinary nets,
three quotients and three products on each model. For the quotient
checks $W_{(1,-1)}$ is a unit. The proof in section 2 uses the
regular quotient even at zeros. The probe checks coefficients
through degree 60, beyond every proposed cap in this test, then
uses only the prefix through the cap to evaluate at $S=1$.
All 120 values equal the independent fixed-index Ward calculation.
These are small direct tests, separate from the large symbolic
plans and the proof for arbitrary indices.

~~~sh
python3 -IBS notes/248_code/cutoff.py --sphere 0 2 5 --levels 3
python3 -IBS notes/248_code/probe.py
python3 -IBS notes/248_code/schedule_cost.py --sphere 0 2 5 --levels 3
python3 -BS -m unittest discover -s notes/248_code
~~~

[net]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L32-L62
[regular]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L74-L104
[projection]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L8-L39
[chart]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L41-L81
[slopes]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L72-L130
