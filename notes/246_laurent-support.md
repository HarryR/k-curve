# Can we keep the Tate quotient algebraic?

[Note 245](245_spectral-support.md) · [Exact support](246_code/laurent.py) · [Mixed plans](246_code/measure.py) · [20 links](246_code/modes.csv)

**One quotient can be handled without a Gaussian.** For an odd
multiplier $b>1$, exactly one residue class of Laurent exponents
is missing forever, $w=-1\bmod (b+1)$. Every other exponent enters
with coefficient $1$ or $-1$ at a computable degree. We can count
the support through a large cutoff $K$ with logarithmically many
integer comparisons.

**Collecting equal powers across a whole link has a limit.** In
the mixed chain there is a link with more than $\sqrt{r/27}$
distinct formal scalar-dependent powers already at degree zero,
where $r$ is the group order. This counts entries in an explicit
expansion. The same expression has a short factored description.
The cost of summing that description on a scalar sphere remains open.

## 1. Start before the signed cones

Use the [December 16 Tate formulas][tate]. Fix one ordinate branch
and keep the unit prefactors of each net outside the calculation
below. Write $T_j=j(j-1)/2$ and

$$
 \Theta(Z,t)=\sum_{j\in\mathbb Z}(-1)^j t^{T_j} Z^j,\qquad
 H_b(Z,t)=\frac{\Theta(Z^b,t)}{\Theta(Z,t)}
         =\sum_{n\ge0}h_n(Z)t^n=\sum_w c_w(t)Z^w .
$$

Let $\theta_n=[t^n]\Theta$. Comparing coefficients gives

$$
 h_n=\frac{\theta_n(Z^b)-\sum_{i=1}^n\theta_i(Z)h_{n-i}(Z)}
             {1-Z},\qquad h_0=1+Z+\cdots+Z^{b-1}.
$$

The triple product gives $\Theta=(1-Z)J$ with $J$ a unit in
$\mathbb Z[Z,Z^{-1}][[t]]$. This proves exact divisibility at
every step, including when the intended specialization is $Z=1$.
The code divides by cumulative sums of Laurent coefficients and
checks a zero remainder. It works over the integers before any
specialization. The ordinary net and regular quotient prefactors,
the scalar sphere and the final combination of branches are still
required. The quotient here is $H_b$, so it carries no extra
$\Lambda^{-1}$ from the alternative cone expansion.

A direct table through the large $K$ of note 241 would already be
expensive. We use division for independent checks at small degrees
and derive the support symbolically for the actual budgets.

## 2. The first coefficient of every Laurent power

For $b=1$ only $c_0=1$ survives. Otherwise put $D=b^2-1$ and use
Euclidean division, also for negative $w$,

$$
 w=hD+u,\quad 0\le u<D,\qquad u=bj+s,\quad 0\le s<b.
$$

Define $F=h(u+T_b)+DT_h$. The exact result for odd $b>1$ is

| Condition | First degree of $c_w$ | First coefficient |
|---|---:|---:|
| $s<j-1$ | $F+T_j+1+s$ | $(-1)^{j+1}$ |
| $s=j-1$ | No term at any degree | $0$ |
| $s>j-1$ | $F+T_{j+1}$ | $(-1)^j$ |

In particular the full support through degree $K$ survives reduction
in every characteristic. An individual later coefficient may vanish.

### 2.1 Reduce to one period

The theta transformation $\Theta(tZ,t)=-Z^{-1}\Theta(Z,t)$ gives

$$
 H_b(tZ,t)=t^{-T_b} Z^{-D}H_b(Z,t),\qquad
 c_{w+D}=t^{w+T_b}c_w.
$$

For coefficient comparison one can first fix $0<|t|<1$. The triple
product shows that every denominator zero in $\mathbb C^*$ cancels.
Extract Laurent coefficients on a fixed circle away from $Z=1$
and expand near $t=0$. Iterating in either direction gives $F$.
Inverting $Z$ also gives $c_{b-1-w}=c_w$.

### 2.2 Find the minimum and settle the tie

For the proof use the [signed cone identity][cone] for $\Lambda H_b$.
The series $\Lambda$ starts at one. At exponent $u=bj+s$ put
$k=u-bl$. Here $0\le j\le b-1$.

* For $\nu=0$, reflection leaves $l=-a$, $a\ge0$ and
  $-ba\le u<b(a+1)$. The first contribution is $a=j$, of
  degree $T_{j+1}$ and sign $(-1)^j$.
* For $\nu>0$ we need $l\le j$. The minimum uses $\nu=1$ and
  $l=j$, with degree $T_j+1+s$ and sign $(-1)^{j+1}$.
  Indeed increasing $l$ by one changes $T_l+1+u-bl$ by $l-b<0$
  up to that endpoint.
* For $\nu<0$ we need $l\ge j+1$. The minimum uses $\nu=-1$ and
  $l=j+1$, giving $T_{j+1}+b-s>T_{j+1}$.

Away from the tie these minima prove the table. At $s=j-1$, write
$l=j+a$. The degree becomes

$$
 T_j+T_a+T_\nu+j(a+\nu)-ba\nu .
$$

It is symmetric in $a,\nu$, as is the sign $(-1)^{j+a+\nu}$.
The signed indicator is $[\,\nu\ge0\,]-[\,a\ge1\,]$. Adding its
transpose gives $[\,a=0\,]+[\,\nu=0\,]$. Either axis contributes
$\sum_l(-1)^lt^{T_l}=0$ by $l\leftrightarrow1-l$.
This proves twice the coefficient is zero over the integers,
hence the coefficient vanishes identically before reduction.
All rearrangements are finite at each degree on the indicated cones
and axes. The tied exponents are exactly $(b+1)j-1$ in a period,
and $b+1$ divides $D$.

### 2.3 Count without generating the support

The nonnegative live exponents in order are $w_i=i+\lfloor i/b\rfloor$.
Their first degrees are nondecreasing. Within one $j$ row they
increase to $T_{j+1}$ and then stay there, before adding $F$.
The next row starts at least that high. The last live slot of
the base period has degree $T_b-1$, followed by $T_b$ at $D$.
For later periods the shift adds a nonnegative slope $h$ inside
the period, with the boundary increment also positive.

Find the greatest $i$ with first degree at most $K$ by doubling
and bisection. Reflection gives the exact support

$$
 \{w:b-1-w_i\le w\le w_i,\quad w\not\equiv-1\bmod b+1\},
 \qquad N_b(K)=2(i+1)-b .
$$

The subtraction removes the shared $b$ slots at degree zero.
Uniformly for odd $b\ge3$, $N_b(K)=\Theta(b\sqrt{K+1})$.
Within the first period the degree lies between $T_j$ and
$T_{j+1}$ and each row has between $b-2$ and $b$ live slots.
Beyond it, period $h\ge1$ has degrees of order $h^2b^2$ and
$b(b-1)$ live slots. This also explains why the old linear-in-$K$
range estimate was loose for small $b$. A multiplier of order
$\sqrt K$ can still give order $K$ slots.

## 3. How many powers coincide across factors?

The [mixed construction](241_code/sqrt6.py) gives
$Z_f(x)=\prod_j U_j^{v_{fj}(x)}$ with each $v_{fj}$ affine in
the scalar digits. Work first with formal independent $U_j$.
For a tuple of Laurent powers $w_f$, collect

$$
 \sum_f w_f v_f(x)=a+\sum_i x_i d_i.
$$

The **affine key** includes $a$ and every $d_i$. The **slope key**
keeps the $d_i$ and accumulates the intercept monomials in its
coefficient. Both are local to a link, with the common external
prefactor left in place. Rank means rational rank of the flattened
integer vectors. It does not assume independence of the actual
specialized Tate units, or distinct characters on the finite sphere.

Use [note 245](245_spectral-support.md) to drop normalized factors
and keep each square as one Laurent polynomial. For $\Theta^2$ the
first degree of $Z^w$ is $\lfloor(w-1)^2/4\rfloor$ by balancing
the two indices. The first coefficient has magnitude one or two
with common sign $(-1)^w$. All fields in the cohort are odd.

For $m$ remaining factors, give each factor degree $\lfloor K/m\rfloor$
for the lower count and $K$ for the upper count. Both rectangles
can be counted exactly. The true joint truncation lies between
them. In all 20 links the affine vectors are independent, so
different Laurent tuples retain distinct formal monomials.
In particular, two terms with the same slope and different intercepts
cannot cancel as formal coefficients. This argument stops at
specialization.

Nine links have one slope dependency. The ordinary bridge slope is
$\pm b$ times the quotient slope. If the bridge has $L$ consecutive
powers, the combined powers are $L$ translates of the quotient
support spaced by $b$. At $K=0$ they tile. At $K\ge1$ the quotient
span is at least $2b$, and adjacent translates miss different
classes modulo $b+1$. Only the two outer strips of width $b$
can retain holes. This gives the exact rectangle count using just
two integer divisions per strip. The remaining directions are
independent. The [planner](246_code/measure.py) checks these
conditions and rejects unclassified dependencies.

### 3.1 Data from the same ten models

Use center zero, two free digits, energy five and three levels.
These are 20 links before any cone choices or block splits.
Seventeen contain a quotient. The exact quotient supports at their
original $K$ range from 70,701 to 1,539,541 powers. Nine links
have ranks $3\to2$, nine have $2\to2$ and two have $1\to1$.

For the first model, $p=139$, the two links give

| Quantity | First link | Second link |
|---|---:|---:|
| $b$ | 11 | 3 |
| $K$ | 180,656,640 | 436,455,936 |
| Quotient powers | 381,745 | 125,349 |
| Affine keys, lower | 150,156,527,395,068 | 3,703,524,840 |
| Affine keys, upper | 780,231,124,632,960 | 7,406,872,410 |
| Slope keys, lower | 14,957,167,932 | 3,703,524,840 |
| Slope keys, upper | 44,871,244,956 | 7,406,872,410 |

Across the nine dependencies the ratio of upper rectangle sizes
ranges from about 12,131 to 32,108. Storing one coefficient per
slope would still leave billions of entries. These are formal
counts, with no timing or numerical Gaussian evaluation implied.

## 4. A square-root obstruction already at degree zero

This argument applies beyond the single-place comparison in section 3.
Take a mixed search with at least one free digit and group order
$r=A^2-AB+B^2$ for annihilator coefficients $A,B$. Here $B$ denotes
the second coefficient only in this formula. Let
$M=\max(|A|,|B|)\ge\sqrt{r/3}$. Write its leading base-$Y$ digit
as $d$ at place $h$, so $M<(d+1)Y^h$. The [chain](241_code/annihilator.py)
uses the first odd step $c=d$ for odd $d$ and $c=d-1$ for even $d$.
In both cases $3c\ge d+1$.

The corresponding link has $h$ quotient multipliers $Y$ and
one multiplier $c$ if $c>1$. At degree zero their product is

$$
 \prod_{j<h}(1+Z_j+\cdots+Z_j^{Y-1})
 \ (1+Z_h+\cdots+Z_h^{c-1}).
$$

For $c=1$ the last factor is one. The coefficient of $x_0$ in
each quotient index selects a distinct radix column on the chosen
axis. The column shifts are invertible integer row operations.
Thus the product already has $cY^h$ distinct slopes.

Could the other nets cancel them? Undo the column shifts. Take
the intercept of the first original base column and subtract
its $x_0$ coefficient times the lowest signed radix digit of the
known center. This linear functional reads precisely the additive
offset in [the raw index](240_code/manuscript.py). It gives zero
on every quotient, one on the endpoint nets and two on the bridge.
At $t=0$ each ordinary theta is $1-Z$. Only the choice of all
constant terms has grade zero. Therefore all quotient monomials
survive in that grade of the formal link, with distinct slopes,
even after grouping the other grades by slope. Common prefactors
are left outside throughout.

$$
 \boxed{\#\{\text{formal slope keys in this link}\}
        \ \ge cY^h>M/3\ge\sqrt{r/27}.}
$$

For a full-size order this exceeds $Y^{O(1)}2^{O(\sqrt n)}$
asymptotically. This rules out that target for a procedure that
**materializes every formal slope** in each link. It gives no
running-time bound for an algorithm retaining the product.
At degree zero even a single geometric factor has a short circuit
using $S_{2m}(Z)=(1+Z^m)S_m(Z)$ and $S_{2m+1}=S_{2m}+Z^{2m}$,
where $S_m=\sum_{j<m,\ j\ge0}Z^j$. This works at $Z=1$ too.

## 5. A small circuit for the entire quotient at one argument

In fact the geometric sum suffices beyond degree zero too. Pair
$j$ with $1-j$ in the defining theta series. For a unit series
$Z=Z(t)$ the regular factor is

$$
 J(Z,t)=1+\sum_{j\ge2,\ T_j\le K}
 (-1)^{j+1}t^{T_j}Z^{1-j}S_{2j-1}(Z)
 \pmod {t^{K+1}}.
$$

Compute $(Z^m,S_m(Z))$ together by binary doubling. Then use
$H_b=S_b(Z)J(Z^b,t)J(Z,t)^{-1}$. The last inverse always exists
because $J$ has constant term one. This also works when $1-Z$ is
a nonunit, including $Z(0)=1$.

[The factored evaluator](246_code/factored.py) uses
$O(\log b+\sqrt K\log(K+2))$ truncated series operations and a
constant number of series buffers. One operation can cost
$O((K+1)^2)$ coefficient operations with the schoolbook arithmetic
used here. The bound applies with $Z(t)$ supplied. It charges
neither the construction of the Tate branch nor any sum over $x$.
It shows how a short expression and large formal support coexist.

The remaining question is whether one can apply the sphere sum
to the factored expression with a small intermediate representation.
Specialization of the $U_j$, cancellation between whole links and
the common scalar-dependent prefactors all matter there. The
formal support result neither requires the Gaussian route nor
provides a faster replacement for that last sum.

## 6. Reproduction and scope

~~~sh
python3 -IBS notes/246_code/measure.py --sphere 0 2 5 --levels 3
python3 -BS -m unittest discover -s notes/246_code
~~~

[Tests](246_code/test_laurent.py) compare formal division through
degree 128 for every odd multiplier from 1 through 17, check large
period boundaries, compare small products against both key counts
and reproduce the [saved data](246_code/modes.csv). For $3\le b\le17$
odd, every live integer coefficient kept the same sign and remained
nonzero through degree 128 after it first appeared. That stronger
observation is empirical. The proof concerns the first term only.

The factored calculation is checked against independent division
through degree 12 at constant and moving arguments modulo 2, 3, 9
and 17, including $Z=1$ and $Z=1+t-t^2$.

The ten CM plans all have single-place steps. A separate test
uses synthetic steps on an actual column basis at places 1, 2
and 4 on both axes, including even leading digits and a nonzero
center. It tests the grade and column argument only. No extra
curve orders are inferred. The large tables are counted without
building them or iterating over points, scalar candidates or
sphere tuples.

[tate]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L81-L118
[cone]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L121-L136
