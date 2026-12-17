# Where does the point relation go in the Gaussian calculation?

[Grouped calculation](#grouped-sphere-calculation) · [Degree bound](#how-sections-3-to-5-bound-the-degree) · [Signed quotient](#how-section-5-makes-the-signed-quotient-finite) · [Section 6](#section-6-exact-shell-weights-for-the-grouped-calculation) · [Section 7](#section-7-from-a-cleared-sum-to-the-value-at-one) · [Section 8.1](#section-81-integer-reconstruction) · [Section 8.2](#section-82-damped-congruences-for-multiple-constraints) · [Section 9](#section-9-joint-evaluation-of-affine-intervals) · [Open mathematical obligations](#open-mathematical-obligations)

The reference for the $\sqrt{12}$ argument is the December 16
[proof guide][guide16]. The [version comparison](#what-the-two-manuscripts-already-do-at-one),
[coefficient identity](#evaluating-at-one-as-a-single-coefficient) and
[one-link measurements](#actual-degrees-on-the-eight-bit-cm-curves)
are separate from that argument.

**Replication is incomplete.** The [grouped sphere calculation](#grouped-sphere-calculation)
now connects the chain, transformed indices, signed Tate exponents
and redundant digit bounds to the [exact shell tables](#section-6-exact-shell-weights-for-the-grouped-calculation),
lifting moduli and Section 7 node counts. The current toy fields
lack the required interpolation nodes. The earlier
single-link audit remains separate.

See [why the nodes run out](240_code/asymptotic-crux.md) for the
field-size test and [note 241](241_cm-interpolation.md) for separate
experiments with shell weights, interpolation and simultaneous CM rotation.

## Grouped sphere calculation

From the repository root, supply the center $C$, number of free
digits $k_0$ and squared norm $J$ in that order. Add `--order`
for the rank-one order expression. The default sphere uses the
rank-two expression $v=(i,-1)$.

~~~sh
python3 -IBS notes/240_code/check.py --sphere 0 2 5
python3 -IBS notes/240_code/check.py --sphere 0 2 5 --all
~~~

These commands call the [sphere construction][spheres] directly.
I kept the earlier center, width and energy for comparison and
derived the radix from the [paper's parameters][parameters].
The toy inputs already certify a prime order distinct from the
characteristic. In the full manuscript all ten would exit at
the small-order test. The commands run no search for the order,
center or scalar and skip that enumeration.

1. [manuscript.py](240_code/manuscript.py) splits $M$ into
   positive odd links, least significant place first. For each
   summand it keeps the squared nets from all other endpoints and
   splits the quotient by composition. The columns for the whole
   query are the union of the places used by these factors, ordered
   by input point and then by place. Column shifts are subtracted
   from the first affine row.
2. [nets.py](240_code/nets.py) computes the fixed $W_{t_i}$ and
   $W_{t_i+t_j}$ by the [rank-one or rank-two recurrence][search].
   A child has maximum norm at most half the parent's plus two.
   Stop at norm four, so the [confluent determinant][confluent]
   has at most eight rows. The cache belongs to this point list.
   External powers use $A_i,B_{ij}$ for ordinary nets and
   $(b^2-1)A_i,(b^2-1)B_{ij}$ for a quotient of multiplier $b$.
3. [groups.py](240_code/groups.py) constructs the exponent forms
   for each signed slope group. Slope $-1$ uses the reflected
   coordinates $L,w$, $0$ through $g-1$ are middle differences
   and $g$ is the last. The forms retain the indicator tests,
   signs, digit energy, shell norms, top norm and $t$ exponent
   separately from the powers of units. Branch choices affect the
   unit values and leave these exponent forms unchanged.
4. The [Section 7 basis][basis] needs $\binom{s_z+2}{2}$ probes
   for $s_z$ integer variables. These recover the coefficients
   of the unit powers without visiting the sphere. Count one
   shifted pair per nonzero coefficient, omitting fixed column
   bases equal to one. As in the manuscript, the $t$ exponent
   contributes via $E_*$ instead of $r_0$. The code rounds the
   low-digit and top-variable bounds upwards and uses the enlarged
   support for $C$ in $J_0=C^2+1$.

On the first generated model the chain has endpoints
$0,9,10,163$. The shared transformed net has five columns.
The [clearing and cutoff formulas][cutoff] give the following
results for the first command.

| Link | Quotient multipliers | $H_W$ | $H_C$ | $e_0$ | $K$ | Slope groups |
|---|---|---:|---:|---:|---:|---:|
| $0\to9$ | $9$ | 134 | 7 | 96,341 | 308,294,400 | 3 |
| $9\to10$ | none | 135 | 1 | 91,125 | 291,603,200 | 1 |
| $10\to163$ | $17,9$ | 205 | 7 | 240,095 | 768,307,200 | 9 |

All 138 slope groups across the ten models exceed $p-1$ in the
[specified interpolation schedule][nodes]. Each group is counted
once across branches. These are sufficient node counts for this
construction. They give no lower bound on the actual degree or
on another schedule. Even the common floor $K\ge4Y^2$ already
exceeds $p-1$ for this cohort.

The [tests](240_code/test_manuscript.py) check the chain term by
term on rank-one queries after changing to rank two, including
the regular value at zero. They check the rank-two input's
affine indices with a forced column collision, and check reflection,
slope signs and finite differences on the resulting group forms.
They do not certify every transformed sum numerically.

The grouped run constructs the shell tables once per radix and
maximum width and reuses them within the process. It does not
allocate arrays indexed by $K$ or $N$. Values of the lifted units,
exact node sums and the final specialization at $S=1$ remain
uncomputed.

## How Sections 3 to 5 bound the degree

This is a reading of the large-order branch of the proof. Section 4
requires $r>8aB$ to proceed past its [direct order test][smallorder].
All [ten toy models](#what-the-eight-bit-experiment-measures) exit
there. No result from their two-digit audit is used below.

1. **Section 3, Proposition 3.2.** The [telescoping identity][nets]
   establishes the support of the chain weight. With $t$ links each
   summand contains one terminal net and $t-1$ squared nets. Counting
   multiplicity gives $h_0=1+2(t-1)$. Omitting factors equal to one
   can only decrease that count.
2. **Section 4, large multiples with short coefficients.** The
   [base-$Y$ split][short16] gives $t\le 2d$, hence $h_0\le4d-1$.
   A link $cY^h$ has $h$ quotient factors of multiplier $Y$ and
   at most one of multiplier $c$. Since $h<d$, this gives
   $h_1\le d$ and $\sum_\nu b_\nu^2\le dY^2$ per summand.
3. **Section 4, change of columns.** In the [transformed sum][normal16],
   an ordinary net index incorporates the endpoint digits. A quotient
   index incorporates the place shift only. Its multiplier $b_\nu$
   remains outside that index. This is why the manuscript gives
   different bounds $H_W\le YD_*$ and $H_C\le D_*$, where
   $D_*=2^{O(\sqrt n)}$ follows the paper's convention. The
   [change-of-column factors][search] still contribute to the sum.
   Section 5 holds their bases fixed in the input field.
4. **Section 5, projection to the chosen ordinates.** Substituting
   these counts into the [clearing exponent][cutoff] gives

   $$e_0\le (4d-1)H_W^2+dY^2(H_C+2)^2\le Y^2D_*.$$

   With $s=O(\sqrt n)$ columns, the prescribed choice
   $K=\max(4Y^2,128s^2(e_0+1))$ is also at most $Y^2D_*$.
   The notation absorbs fixed products of $D_*$ and polynomial
   factors in $n$. Charging the multiplier inside $H_C$ as well
   would count it twice.

The degree statement concerns **one transformed sum**. Each has
its own clearing exponent and cutoff. Section 7 [specializes each
recovered sum separately][late] before adding the results in the
input field.

## How Section 5 makes the signed quotient finite

There are three different specializations here. $Z$ is the argument
of one theta quotient, $t$ is the local expansion parameter, and
$S=1$ is the smooth curve. Resolving a zero at $Z=1$ makes the
branch expansion well defined. We still need its contribution to
the [projected polynomial][tate] to evaluate at $S=1$.

### Where the two signs come from

Take one positive multiplier $b$ from the [transformed sum][normal16].
Write $T_l=l(l-1)/2$, $\Theta(Z,t)=\sum_l(-1)^l t^{T_l}Z^l$,
$\Lambda(t)=\prod_{a\ge1}(1-t^a)^3$ and
$H_b=\Theta(Z^b,t)/\Theta(Z,t)$. The $k$ below is a geometric
series index. It has no scalar information attached to it.

Section 5's [partial fraction argument][cone] starts with

$$
F(Z)=\sum_{\nu\in\mathbb Z}
 \frac{(-1)^\nu t^{T_{\nu+1}}}{1-t^\nu Z}.
$$

Shifting the index gives $F(tZ)+ZF(Z)=-\Theta(1,t)=0$.
Since $\Theta(tZ,t)=-Z^{-1}\Theta(Z,t)$, the product
$F(Z)\Theta(Z,t)$ is invariant. The theta zeros remove the poles,
so the product is constant on the compact torus. At $Z=1$ only
the $\nu=0$ pole contributes, giving $\Lambda(t)$ by the
[triple product][regular16]. Multiply $F(Z)$ by $\Theta(Z^b,t)$
and expand on $|t|<|Z|<1$. For $\nu\ge0$ the geometric series
runs over $k\ge0$ with sign $+1$. For $\nu<0$ it runs over
$k<0$ with sign $-1$. Combining them gives the signed quotient

$$
\Lambda H_b=\sum_{l,\nu,k}(-1)^{l+\nu}
 \bigl([\nu\ge0]-[k<0]\bigr)t^{E} Z^w,\qquad
E=T_l+T_{\nu+1}+\nu k,\quad w=bl+k.
$$

The cone supplies **$\Lambda H_b$**. The unit $\Lambda^{-1}$
remains outside it once per quotient. On the nonzero signed support
with $\nu\ne0$, put $m=|\nu|$ and $r=k$ for $\nu>0$ or $r=-1-k$
for $\nu<0$. In both cases $E=T_l+T_{m+1}+mr$ with $r\ge0$.
A fixed degree thus bounds all three indices. At $\nu=0$ it
bounds only $l$.

### Exactly which terms survive at zero

At $\nu=0$ and degree $T_{j+1}$, $j\ge0$, the two possible indices on this
slice are $l=-j$ and $l=j+1$. Compare the two tails at the **same**
Laurent power $w$.

| $l$ | Sign | Condition $k=w-bl\ge0$ |
|---|---|---|
| $-j$ | $(-1)^j$ | $w\ge-bj$ |
| $j+1$ | $-(-1)^j$ | $w\ge b(j+1)$ |

The tails cancel from $w=b(j+1)$ onwards. Equivalently
$(l,k)\mapsto(1-l,k+b(2l-1))$ preserves $E,w$ and reverses the
sign whenever both $k$ values are nonnegative. With
$[m]_Z=1+Z+\cdots+Z^{m-1}$ the remainder is exactly

$$
(-1)^j t^{T_{j+1}} Z^{-bj}[b(2j+1)]_Z,
\qquad -bj\le w<b(j+1).
$$

Cutting both tails at the same **$k$** would leave a spurious
second interval at the far end. Through degree $K$ the largest
$j$ is $J_*=\lfloor(\sqrt{8K+1}-1)/2\rfloor$. One quotient's
zero slice alone has $b(J_*+1)^2$ surviving $(j,w)$ pairs,
before multiplication or specialization. This follows by summing
the odd lengths. It explains why a finite formula can still be
expensive to expand. Section 6 keeps $w$ as a variable.

The [regular quotient][regular16] also explains what happens at a
zero. Put $J(Z,t)=\Theta(Z,t)/(1-Z)$. It has constant term one in
$t$, so $H_b=[b]_Z J(Z^b,t)J(Z,t)^{-1}$ over the integral Laurent
series ring. Thus $H_b(1,t)=b$, even after reduction when $p\mid b$.
If only $Z(0)=1$, substitute the **whole unit series** $Z(t)$
into this regular expression. Replacing it by $1$ can lose terms.

For a check by hand, the $t^0$ coefficient of $\Lambda H_b$ is
$[b]_Z$. At $t^1$ the zero slice gives $-Z^{-b}[3b]_Z$.
The only other $(\nu,k)$ are $(1,0)$ and $(-1,-1)$, each with
$l=0,1$. Together they give $(1-Z^b)(Z^{-1}-1)$. Therefore

$$
[t]\Lambda H_b
=-Z^{-b}[3b]_Z+(1-Z^b)(Z^{-1}-1)
=[b]_Z(Z+Z^{-1}-Z^b-Z^{-b}-3).
$$

This agrees with $J(Z,t)=1-(1+Z+Z^{-1})t+O(t^2)$ and
$\Lambda=1-3t+O(t^2)$. At $Z=1$ the coefficient is $-3b$,
which becomes zero after putting back $\Lambda^{-1}$.

### Why the Section 6 truncation preserves the pairing

The [first slope difference][slopes16] is
$[\nu\ge0]-[8K\nu\ge 2k+1]$. On its support,
$|\nu|\le |k+1/2|/(4K)$. For $E\le K$ the bound
$|\nu|\,|k+1/2|\le E$ implies $\nu^2\le1/4$.
Thus this entire part through degree $K$ reduces to $\nu=0$
and $k\ge0$. At $\nu=0$ all later differences vanish.

The manuscript represents $L=2l-1$ and $w$ with $g$ and $2g$
low digit levels respectively. On the required remainder,
$L^2=8T_l+1\le8K+1$ and $|w|\le b(J_*+1)$.
Since $b\le Y\le\sqrt K$, these fit the stated $5\sqrt K,4K$
bounds. To see why the [top ball][finite16] loses no representation,
write either output as $y=\sum_{i<m}B^i(v_i+u w_i)+B^m z_y$.
Each digit pair contributes at most $H_*$ to its level's sum of
squares, where $H_*$ is the largest permitted shell radius squared.
The geometric sum of the low places gives

$$
|z_y|\le\frac{|y|}{B^m}
   +\frac{(1+|u|)\sqrt{2H_*}}{B-1}.
$$

Summing the squares of the rounded upper bounds over all coordinates
gives the manuscript's single top constraint.

The enlarged support admits extra terms. Negating every digit and
the top coordinate of $L$ while fixing $w$ implements the reflection.
Each level's sum of squares and the top norm stay unchanged, hence
so does every shell weight. Even after imposing odd parity by
$v_0=1+2z'-\sum_i(c_i\bmod 2)x_i$, negating the other $L$ digits
$x_i$ and sending $z'\mapsto-1-z'$ gives exactly $-v_0$.
In a product, reflect the first eligible factor. It remains the
first eligible factor on the return trip, so each pair cancels once.

Assuming the [common weights identity][weights16], fixing the output
integers fixes the lowest residues. Summing their representations
has weight one. Subtract those digits and divide by $B$ to obtain
the next targets, whose representations again have weight one.
Induction gives weight one for each required tuple, or $D_{\rm w}$
after clearing the level denominators. This proves the pairing
step conditional on that identity. It also explains why the
[shared lifts][lifts16] must agree across representations.

Section 7 only needs this equality **modulo $t^{K+1}$**.
The [interpolation degree][nodes] must still cover the enlarged
digit support. At a unit node the shifted representatives of
inverse series need not be inverses, and reflected terms need
not cancel there. What cancels pointwise is a term common to
both sides of a separated indicator difference. The manuscript
interpolates before discarding the high coefficients and dividing.

The [bounded checks](240_code/test_cone.py) probe the endpoints
and a distant paired term in the raw one-link forms. They also
check the affine parity substitution on zero and the unit vectors
for one and two levels. They construct no Laurent intervals or
shell tables. The grouped calculation constructs the tables below.

## Section 6, exact shell weights for the grouped calculation

The [construction in the manuscript][weights16] uses one polynomial
per residue. Write $A=A_{\rm rad}$, $B=A^2+1$ and let $h$ be the
number of active coordinates at one level. Set
$H_h=\lfloor h(4B)^2/12\rfloor$. [shells.py](240_code/shells.py)
counts the single-coordinate pairs $(v,w)$ with $v^2+w^2\le H_h$
by residue $r=v+Aw\bmod B$ and squared norm, giving $V_r(X)$.
This is the manuscript's finite digit-pair enumeration. No scalar
points or vectors of $h$ residue labels are enumerated.

Start with $(1,1)$. At each stage multiply the polynomial in each
retained pair by each $V_r$, keeping its second component unchanged,
and retain a maximal independent sublist over $\mathbb Q$. Products
are truncated through the prescribed degree. Multiplication by each
$V_r$ is linear in this ring, so the next retained list spans every
product at that stage. Equal polynomials and permutations of the same
factors give identical pairs. At the final stage solve for the
functional sending each retained product to one. Any discarded pair
has the same linear combination in its last coordinate, so the same
functional works for **every label**. The code checks this equality
on every retained product after clearing the denominators.

### How the exact elimination is checked

The code packs a polynomial as an integer in a power-of-two radix.
At stage $i$ the largest one-coordinate coefficient sum raised to
$i$ bounds every product coefficient. Choosing a larger radix means
ordinary integer multiplication followed by a mask implements
truncated polynomial multiplication without carries.

A nonzero pivot in a prefix proves independence. To discard an
image the code also checks the **entire** dependence. It carries
the integer row relation through elimination and checks the last
coordinate and the packed polynomial sum. If the coefficient
bound times the sum of absolute relation coefficients is below
the packing radix, zero packed sum implies zero polynomial by
successive reduction modulo that radix, even for signed relations.
Otherwise elimination extends to more columns, up to the full
cutoff. The initial prefix is a work partition only.

One pass uses the largest width required by the query. Projection
to a smaller level's cutoff commutes with multiplication. If all
pivots survive the projection the same retained products are a
basis there. Otherwise the smaller width is recomputed in its own
ring. The free weights are set to zero and the denominator is the
least common multiple of the solved fractions' denominators.
Different pivot choices can give different denominators.

### Measured weights and lifting precision

For the grouped query above, $B=17$. These are the widths used
by the 138 groups. Rank counts retained products at that width.

| Active coordinates $h$ | $H_h$ | Rank | Common denominator |
|---:|---:|---:|---:|
| 1 | 385 | 5 | 1 |
| 2 | 770 | 15 | 1 |
| 5 | 1,926 | 66 | 32,996 |
| 7 | 2,697 | 98 | 3,271,329 |
| 8 | 3,082 | 114 | 11,101,686 |
| 9 | 3,468 | 130 | 1,100,652,487 |
| 10 | 3,853 | 146 | 10,853,411,193 |
| 11 | 4,238 | 162 | 154,710,168,820 |

[lifting.py](240_code/lifting.py) multiplies the denominators
of the actual levels, factors out the characteristic and reduces
each cleared table modulo $M_0=p^{1+v_p(D_{\rm w})}$. Of the
138 groups, 136 use $M_0=p$. The two models over $\mathbb F_{163}$
each have one group with both quotients in the last slope and
a single level of width eleven. For these weights,

$$
D_{\rm w}=154710168820=163\cdot949142140,\qquad
D_{\rm w}\bmod 163^2=24287,\qquad M_0=26569.
$$

The cleared mass vanishes modulo $163$ but still carries the
required digit modulo $163^2$. This demonstrates the need for
late division with the chosen weights. It does not prove that
every rational functional for this level needs the same precision.

The [tests](240_code/test_shells.py) independently sum the
coefficient counts over all labels using the ordinary series
for $2h$ squares. The weighted total must be $B^h$ times the
denominator. This checks normalization separately from the
basis verification. The tests also check reduction and exact
coordinate division using the real group denominators.

## Section 7, from a cleared sum to the value at one

The [manuscript][lifts16] fixes **one transformed sum, one ordinate
branch $\epsilon$ and one choice of slope differences**. Call the
last choice a group. The sphere variables remain free. The branch
multiplier $W_\epsilon(S)$ waits until the groups have been recovered.

There are two denominators to keep separate.

| Factor | What it clears | Where it is removed |
|---|---|---|
| $D_{\rm w}$ | Rational shell weights for one group | Low coefficients in the lifted ring |
| $D(S)^{e_0}$ | Net denominators for a transformed sum | At $S=1$ in the input field |

The key claim about the ordinary polynomial $\widehat H$ evaluated
at the nodes is

$$
[\widehat H]_K=D_{\rm w}H_{\rm can}
\quad\text{in }R[t]/(t^{K+1}),\qquad \deg\widehat H<N.
$$

Here $[\,\cdot\,]_K$ keeps powers through $K$. $H_{\rm can}$ is
the target group series with fixed lifts, before introducing
redundant representations. The first equality explains what to
recover. The degree bound explains how many samples suffice.

### 1. Choose the precision and share the lifts

If level $i$ has denominator $d_i$, then $D_{\rm w}=\prod_i d_i$
and $e=\sum_i v_p(d_i)$. There are at most $2g$ levels. In the
[manuscript's shell example][late] each level clears a factor of
three. At $p=3$ one level requires modulus nine, two require
twenty-seven. In general $\log_2 M_0\le\log_2 D_{\rm w}+\log_2 p$.

Write $D_{\rm w}=p^eD'$ with $p\nmid D'$. For input field
$k=\mathbb F_p[t_0]/(f)$ of size $q=p^m$, take

$$
M_0=p^{e+1},\qquad R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f).
$$

The monic lift $\widetilde f$ leaves $1,t_0,\ldots,t_0^{m-1}$ as
a free basis. The variable $t_0$ specifies the field representation.
The variable $t$ measures series order. Reduction modulo $p$ maps
$R$ onto $k$. If $ab=1-u$ with $u\in pR$, then $u^{e+1}=0$,
so $b(1+u+\cdots+u^e)$ inverts $a$. This proves that nonzero
residue suffices for invertibility. For $e=0$ we are already in $k$.

Choose one lift through degree $K$ of each original unit, including
$\Lambda^{-1}$ and the fixed column factors. Compute its powers
and inverse series from that lift. Keep $t^E$, the signs and the
indicators separate. No curve over $R$ is required.

Why share the lifts? For a given output the Section 6 weights
sum to $D_{\rm w}$ after clearing. Factoring out the same lifted
summand gives the desired multiple. Congruence of the summands
modulo $p$ alone would lose information. In the [paper's example][late],
two copies of $1$ modulo four sum to $2$, while the lifts $1,3$
sum to $0$ modulo four. Dividing by two gives different residues.
The [finite expansion lemma][finite16] supplies the weighted equality
in the truncated ring. Section 7 assumes that lemma.

### 2. Turn truncated powers into ordinary polynomials

Evaluation at a unit $\lambda$ cannot be defined by substituting
into a class modulo $t^{K+1}$. The zero class also has representative
$t^{K+1}$, whose value there is a unit. Section 7 therefore specifies
the ordinary polynomial **before** sampling it.

Bound all digit coordinates by $C\ge1$ on the full quadratic
constraints, including the parity change. For each exponent use the
[integral basis][basis] $1,z_i,\binom{z_i}{2},z_i z_j$ with $i<j$.
Each basis element $P$ satisfies $|P(z)|\le C^2$, since even at
$z_i=-C$ the binomial is $C(C+1)/2\le C^2$.
For an exponent $A$, the coefficient of $\binom{z_i}{2}$ is
$A(2e_i)-2A(e_i)+A(0)$. The cross coefficient is
$A(e_i+e_j)-A(e_i)-A(e_j)+A(0)$. These are integer differences
before reduction, so they work even in characteristic two.

For one factor $V^{aP(z)}$ the [positive shift][positive16] takes

$$
U=[V^a]_K,\qquad U'=[V^{-a}]_K,\qquad J_0=C^2+1,
\qquad U^{P(z)+J_0}(U')^{J_0}.
$$

Both exponents are positive. Modulo $t^{K+1}$ the extra factor
$(UU')^{J_0}$ equals one and the product gives $V^{aP(z)}$,
including for negative $P(z)$. As ordinary polynomials, their
product can have a high-degree tail. In the manuscript's
[example modulo nine][pair16], $U=1+2t$, $U'=1-2t+4t^2$ give
$UU'=1+8t^3$. At $t=2$ the values are $5,4$, though $5^{-1}=2$.
At $t=1$ both values are nonunits. Evaluate both representatives
independently. A zero value kills the group at that node because
every term uses both factors to positive powers.

### 3. Derive the number of nodes

Keep the indicator differences intact. Their support has $E\ge0$.
To bound $E$ above, use the [full digit ranges][finite16], including
outputs whose order exceeds $K$. For instance, write $L_l,L_\nu,L_k$
for absolute bounds on $l,\nu,k$ obtained from the digit lengths.
One ordinary theta or zero slice contributes at most $L_l(L_l+1)/2$.
A middle or last cone also contributes at most
$L_\nu(L_\nu+1)/2+L_\nu L_k$. In a middle part the two digit
lengths $j,2g-j$ give $B^j B^{2g-j}=Y^2$ in the product bound.
Sum the contributions to get $E_*\le Y^2 D_*$.

Each shifted pair contributes degree at most $K(2J_0+P)\le3KJ_0$.
For $r_0$ such pairs the [degree calculation][nodes] gives

$$
\deg\widehat H\le E_*+3Kr_0J_0,\qquad
N=1+E_*+3Kr_0J_0\le Y^2D_*.
$$

$K$ is the order required by the projection. $N$ covers the ordinary
interpoland, including its high powers. The pairs for $\lambda^E$
formed **at** a node are excluded from $r_0$ since $E_*$ already
accounts for that degree. The [array budget][arrays] charges
$D_*NK$ operations for fixed polynomial evaluations, $O(N^3)$ ring
operations for their Lagrange schedule and $D_*(K+N)$ live bits
for the long arrays. The work inside a node is separate.

### 4. Evaluate at units and interpolate

Choose $N$ distinct nonzero **residues** in $k$ and lift each to
$R$. This requires $N\le q-1$. The manuscript uses $\log_2 N=o(n)$
for eventual availability. More precision never increases $q$.

Only now separate the indicator differences. An individual side
can have $E<0$. The power $\lambda^E$ exists since $\lambda$ is
a unit. For $E=\sum_j e_jP_j$ the node uses the pairs
$\lambda^{e_j},\lambda^{-e_j}$ with the same positive shift. These
are exact inverses in $R$. Off the signed support identical terms
cancel at that node. This differs from reflection in Section 5, which only
needs to work through order $K$. The [node calculation][node]
returns one value $\widehat H(\lambda)$ in $R$. Its exact evaluation
is the input Section 7 requires from Section 8.

The differences $\lambda_i-\lambda_j$ have nonzero residue and
are units. The Vandermonde determinant is their product up to
sign, hence invertible even in this ring. Consequently

$$
\widehat H(t)=\sum_i\widehat H(\lambda_i)
 \prod_{j\ne i}\frac{t-\lambda_j}{\lambda_i-\lambda_j}.
$$

Two lifts of the same residue would spoil this argument. The
values $\widehat H(\lambda_i)$ themselves need no inverse.

### 5. Divide the low coordinates and return to the curve

For each degree $0\le j\le K$ take one power-basis coordinate
$c$ of $[t^j]\widehat H$. For the corresponding coordinate $h$
of $H_{\rm can}$ the cleared identity gives

$$
c\equiv p^eD'h\pmod{p^{e+1}}
\quad\Longrightarrow\quad
h\bmod p=\left(\frac{c}{p^e}\bmod p\right)(D'\bmod p)^{-1}.
$$

Take $c$ in $[0,M_0)$ and divide as an integer. A change by $M_0$
changes the quotient by $p$. Precision $p^e$ alone would erase
every cleared coordinate. The extra digit is exactly what survives
division. Nothing in this argument guarantees divisibility of a
high coefficient or an individual node value.

Recover each group with its own denominator. Sum the resulting
series within a branch in $k[t]/(t^{K+1})$, obtaining $H_\epsilon$.
Then [return to the family][tate] by

$$
G(S)\equiv\sum_\epsilon W_\epsilon(S)H_\epsilon(t(S))
\pmod{S^{K+1}}.
$$

Since $t(S)=-S+O(S^2)$, discarded terms remain above order $K$.
The Section 5 bound $\deg G\le K$ makes this the full polynomial.
Only now can we evaluate at one. The transformed sum is
$G(1)/D(1)^{e_0}$ with $D(1)\ne0$. Repeat with each transformed
sum's own $K,e_0$ and add in $k$. This is why setting $t=1$
at a node cannot substitute for the final $S=1$ operation.

### A bounded check of the Section 7 identity

The [test](240_code/test_lifting.py) isolates the lifting argument
over the prime fields of our toy models. It reverses the pair in
the [source example][pair16], taking $V=1-2t+4t^2$ and $K=2$.
I chose $V^{z^2}$ to exercise the integral basis with two different
representations of the same power. Write $z^2=z+2\binom z2$.
For $z=\pm1$ the two shifted pairs give

$$
F_z=V^{z+2}(1+2t)^2
  (1-4t+12t^2)^{\binom z2+2}(1+4t+4t^2)^2 .
$$

Both give $V$ through order two. Their ordinary difference has
the factor $V^2-[V^2]_2=16t^3(t-1)$. Give the two copies integer
weights $1,D_{\rm w}-1$. The resulting sum reduces to
$D_{\rm w}V$ through order two. When $p\mid D_{\rm w}$ its value
at $t=2$ reduces to $F_1(2)-F_{-1}(2)\ne0$ in these fields.
This exposes the late division issue using the shifted powers
themselves.

Here $C=1$, $J_0=2$, $r_0=2$, $E_*=0$ give $N=25$ independently
of the field. The test uses $D_{\rm w}=1,p,2p^2$ to cover empty
clearing, a single factor of $p$ and a nontrivial coprime part.
These weights are algebraic test inputs. The test assumes the
cleared mass and supplies the polynomial values directly. It
does not construct shell tables, evaluate a curve query or
exercise extension-field multiplication.

## Section 8, what one node requires

The [node input in the manuscript][node] is fixed by Sections 4–7.
It contains the lifted ring and node, both evaluated representatives
of every shifted pair, the exponent forms and shifts, the signs and
affine tests, and each quadratic restriction with its bound and
cleared weight table. The scalar sphere and top ball remain in force.
The output is one element $\widehat H(\lambda)\in R$ before division.
The [Section 7 test](240_code/test_lifting.py) supplies its own
polynomial values and never forms this input.

### Section 8.1, integer reconstruction

Fix one choice of sides after expanding the signed differences at
$\lambda$. [Section 8.1][arithmetic] reduces its value in $R$ to a
family of bounded integer sums. The reduction is exact. The evaluation
of those sums is the remaining input from Section 8.2 onwards.

#### 1. Lift one separated sum to an integer polynomial

Let $\mathcal D$ contain the integer tuples satisfying the quadratic
bounds $J_i(z)\le m_i$ and the affine tests $p_\nu(z)\in I_\nu$.
There are $s$ integer variables and $h$ quadratic bounds. Keep the
scalar sphere, every low-level table and the top ball on each side.
The quadratic bounds give $|z_i|\le C$. Write $A_{i,j}$ for each
cleared weight represented in $[0,M_0)$.

For every [shifted pair][positive16] at this node take both values
$b_j,b'_j\in R$. Include the pairs formed from $\lambda^E$, so
the count $r$ here can exceed $r_0$ in Section 7's degree bound.
A zero base kills the group at this node since both exponents are
positive on the allowed tuples. A nonzero nonunit stays in the sum.

Replace each base by its power-basis representative $V_j(X)$ or
$V'_j(X)$ in $\mathbb Z[X]$, using coefficients in $[0,M_0)$.
The polynomial for this side is

$$
Z(X)=\sum_{z\in\mathcal D}(-1)^{\sigma(z)}
 \prod_{i=1}^h A_{i,J_i(z)}
 \prod_{j=1}^r V_j(X)^{P_j(z)+J_0}V'_j(X)^{J_0}.
$$

This formula describes $Z$ without listing $\mathcal D$. Reducing
its coefficients modulo $M_0$ and sending $X$ to $t_0$ modulo
$\widetilde f$ is a ring homomorphism. It sends each term back to
the [node expression][node]. Individual choices of integer
representative need not preserve products before that reduction.
For $\ell\ne p$ there is no unital ring map from $R$ to
$\mathbb F_\ell$, since $M_0\cdot1$ vanishes only in the former.
The auxiliary primes therefore evaluate the same integer polynomial
chosen before any auxiliary reduction.

#### 2. Bound every coefficient before choosing primes

Each pair has total exponent $P_j(z)+2J_0\le3J_0$. Put $W=3J_0r$.
Each base has degree at most $m-1$ and coefficient norm
$\|V\|_1=\sum_a|[X^a]V|\le mM_0$. Degrees add under multiplication
and the triangle inequality on each convolution gives
$\|UV\|_1\le\|U\|_1\|V\|_1$. Each of the $h$ weights costs at most
a factor $M_0$. At most $(2C+1)^s$ tuples can contribute. Hence

$$
\begin{aligned}
\deg Z &\le D_Z=(m-1)W,\\
|[X^a]Z| &\le\|Z\|_1\le U_Z=(2C+1)^s M_0^h(mM_0)^W.
\end{aligned}
$$

The tuple count enters the bound through $s\log_2(2C+1)$ bits.
The manuscript bounds $D_Z$ and the **bit length** of $U_Z$ by
$D_*$. It never requires a table of $U_Z$ entries.

#### 3. Obtain enough auxiliary evaluations for signed CRT

Let $\mathcal V$ list both representatives of every pair. Take
odd primes $\ell>L$ with $L=D_Z+\sum_{V\in\mathcal V}\deg V+2$.
Skip a prime if some $V$ becomes the zero polynomial. At a retained
prime the union of the root sets has size at most $\sum_V\deg V$,
so there are at least $D_Z+1$ distinct usable points $\xi$.
Avoiding these roots is what permits the power indices in step 4.

Values $Z(\xi)\bmod\ell$ at those points determine all coefficients
modulo $\ell$. Stop when the product $Q$ of retained primes exceeds
$2U_Z$. Two possible signed coefficients differ by at most $2U_Z<Q$,
so they cannot be distinct and congruent modulo $Q$. The centered
CRT representative recovers each coefficient exactly.

The [prime supply argument][primes16] also bounds this loop.
Choose a nonzero coefficient of each $V$. Every skipped prime
divides the product of their absolute values, so its bit length
$b_0$ bounds the number skipped. With $b$ the bit length of $2U_Z$,
put $T=L+b_0+b+4$ and $J=16T^2$. For each prime $u$ the valuation
of $\binom J{J/2}$ is a sum of differences
$\lfloor J/u^k\rfloor-2\lfloor J/(2u^k)\rfloor$, each zero or one.
Thus each prime contributes a factor at most $J$. The central
coefficient is at least the average of all $J+1$ coefficients, so

$$
\pi(J)\ge\frac{J-\log_2(J+1)}{\log_2 J}\ge2T.
$$

The last step uses $\log_2 J\le4T$ and $\log_2(J+1)\le J/2$.
Trial division through $J$ therefore suffices. Discarding primes
through $L$ and the skipped primes leaves at
least $b$ primes, enough since $2^b>2U_Z$. Stopping on the first
crossing gives $Q\le2U_Z\ell_{\max}$. The [CRT storage bound][crt16]
is consequently $O((D_Z+1)(\log_2(2U_Z)+\log_2\ell_{\max}+1))$
bits for all coefficients together.

#### 4. Combine the powers at one auxiliary point

Fix a retained $\ell$ and a usable $\xi$. The manuscript explicitly
enumerates the powers of a primitive root $\rho$ of $\mathbb F_\ell$.
The table has $\ell-1$ entries and belongs to the auxiliary field.
Its size and construction count toward the [node cost][crt16].
It contains no elliptic-curve points or scalar addresses.

Read the indices $d_j,d'_j$ of $V_j(\xi),V'_j(\xi)$ separately.
Even when the original series were inverses, taking $d'_j=-d_j$
would require an inverse relation at this point. Section 7 gives
no such guarantee. Since $\rho^{(\ell-1)/2}=-1$, the complete
[exponent at this point][phase16] is

$$
P(z)=\frac{\ell-1}{2}\sigma(z)
 +\sum_{j=1}^r\bigl(d_jP_j(z)+J_0(d_j+d'_j)\bigr).
$$

Here $\sigma$ includes the theta indices, the $\nu$ indices and
the number of negative sides chosen. Include this sign once, even
in input characteristic two. The $P_j$ have degree at most two
and $\sigma$ is affine. Thus $P$ is integer-valued quadratic.
Form $\binom{z_i}{2}$ in the integers before reducing modulo
$\ell-1$, where two has no inverse.

Keep the weight tables separate. For a low level use

$$
a_{i,j}=A_{i,j}\bmod\ell
       =\bigl((D_i c_{i,j})\bmod M_0\bigr)\bmod\ell.
$$

For a negative cleared weight, replacing its chosen representative
by the original integer can change its value modulo $\ell$ by a
multiple of $M_0$. The CRT calculation must use the representatives
that define $Z$. The sphere table is a point mass at the requested
energy and the top ball has weight one inside its bound.

#### 5. Identify the exact integer needed from Section 8.2

Let $f_j$ be the representative in $[0,\ell)$ of $\rho^j$.
The target at this prime and point is

$$
S_{\ell,\xi}=\sum_{z\in\mathbb Z^s}
 f_{P(z)\bmod(\ell-1)}
 \prod_\nu [p_\nu(z)\in I_\nu]
 \prod_{i=1}^h a_{i,J_i(z)}[J_i(z)\le m_i].
$$

Out-of-range weights are zero. Term by term the power table
reproduces the signed base product modulo $\ell$, giving

$$
0\le S_{\ell,\xi}\le(2C+1)^s\ell^{h+1},\qquad
S_{\ell,\xi}\equiv Z(\xi)\pmod\ell.
$$

The integer has at most $1+s\log_2(2C+1)+(h+1)\log_2\ell$ bits.
In particular the bound passed to the numerical calculation uses
$\ell$ for each table entry, even when the [lifted modulus][crt16]
has a much larger bit length.

This integer can differ from the signed value $Z(\xi)$ by many
multiples of $\ell$. An absolute error below $1/4$ suffices to
round to $S_{\ell,\xi}$. Only then reduce modulo $\ell$,
interpolate in $X$, reconstruct signed coefficients by CRT and
reduce into $R$. Adding the already signed sides returns
$\widehat H(\lambda)$ to Section 7. Division by the shell denominator
still waits for the outer interpolation in $t$.

For our prime fields $m=1$, so $D_Z=0$ and $U_Z=(2C+1)^s M_0^{h+W}$.
One auxiliary value per retained prime suffices. The constrained
sum and the outer interpolation in $t$ remain. The proof now owes
an evaluation of $S_{\ell,\xi}$ to the stated accuracy without
iterating over $\mathcal D$. This is the starting point of
[Section 8.2][damping16]. No current code path produces this
integer from the manuscript's node input.

### Section 8.2, damped congruences for multiple constraints

Fix $\ell,\xi$ as in Section 8.1. Write $e(x)=\exp(2\pi i x)$ and
$I(z)=\prod_\nu[p_\nu(z)\in I_\nu]$. The goal is to recover
$S_{\ell,\xi}$ by rounding. The [manuscript][damping16] keeps the
affine tests $I(z)$ throughout this step. It turns the quadratic
table restrictions into a Gaussian and a finite list of phases.

#### 1. Separate the periodic power table

The source derives the filter with $f$ omitted. When $f$ is present
it specifies [expanding it first][fourier]. With $H=\ell-1$,

$$
\widehat f_b=\frac1H\sum_{j=0}^{H-1}f_j e(-bj/H),\qquad
f_{P(z)\bmod H}=\sum_{b=0}^{H-1}\widehat f_b e(bP(z)/H).
$$

Each $|\widehat f_b|\le\ell$, so $\sum_b|\widehat f_b|\le\ell^2$.
For each $b$ the inner target is

$$
T_b=\sum_{z\in\mathbb Z^s} I(z)e(bP(z)/H)
 \prod_{i=1}^h a_{i,J_i(z)}[J_i(z)\le m_i],
\qquad S_{\ell,\xi}=\sum_{b=0}^{H-1}\widehat f_b T_b.
$$

Here and below a table is zero beyond its range. The paper takes
$P_0=8+2\lceil\log_2\ell\rceil$, so $\ell^2 2^{-P_0}\le2^{-8}$.
This pays for recombining the $H$ results.

#### 2. Bound the mass before relaxing a restriction

Put $V(z)=\sum_i J_i(z)/(m_i+1)$. Each $J_i$ is nonnegative on
real space and integer-valued on the lattice. For $T_b$ the initial
Gaussian exponent is $G_0=0$ and $A_*=\ell$ bounds the absolute
table entries after Section 8.1's two reductions. Section 8.2 allows
a starting factor $e^{-\pi G_0(z)}$ and signed rational weights
because [Section 9 reuses the filter][reuse16].

The required bound is

$$
\sum_{z\in\mathbb Z^s} e^{-\pi(G_0(z)+V(z)/2)}\le B_*.
$$

For our input the scalar sphere, low digit norms and top ball together
cover every coordinate. A direction of zero quadratic cost would
have to vanish in every block. The [parity substitution][finite16]
is invertible over the reals, so this remains true in the new
coordinates. Thus the quadratic part of $G_0+V/2$ is positive definite.

To obtain the stated $B_*$, complete the square with matrix $A$,
center $c$ and real minimum at least $-\delta$. If $U\ge1$ bounds
the largest absolute row sum of $A^{-1}$, then
$(z-c)^t A(z-c)\ge\|z-c\|^2/U$. Each translated one-dimensional
Gaussian sum is at most its peak plus its integral, $1+\sqrt U$.
This gives the paper's bound

$$
B_*=2^{5\lceil\delta\rceil}(1+\lceil\sqrt U\rceil)^s.
$$

Here $\delta=0$ suffices. The same mass bound works after increasing
the coefficient of $V$ from $1/2$ to any $P_f\ge1$.

#### 3. Keep the intended entries and suppress the repeated ones

For $h>0$ set

$$
P_f=P_0+\lceil\log_2 B_*\rceil+h\lceil\log_2 A_*\rceil+12,
\qquad L_i'=8h(m_i+1).
$$

Replace the $i$th restricted weight by the [damped congruence][damping16]

$$
F_i(z)=e^{-\pi P_f J_i(z)/(m_i+1)}
 \sum_{j=0}^{m_i}a_{i,j}e^{\pi P_f j/(m_i+1)}
 [J_i(z)\equiv j\pmod{L_i'}].
$$

Since $L_i'>m_i$, at most one $j$ matches. If $J_i(z)\le m_i$,
that index is $J_i(z)$ and the exponentials cancel exactly.
Otherwise a match requires $J_i(z)=j+kL_i'$ with $k\ge1$.
Its weight is exactly $a_{i,j}e^{-8\pi P_f hk}$. Thus the first
unwanted copy already has $J_i(z)/(m_i+1)\ge8h$.

There can be infinitely many lattice points outside the bounds.
To control all of them together, retain $G_0+V/2$ for the mass
estimate. The compensating exponentials contribute at most
$e^{\pi P_f h}$ in total. Wherever an unwanted product survives,
$V\ge8h$ and $(P_f-1/2)V\ge4P_f h$. Hence the error per $b$ is at most

$$
B_* A_*^h e^{\pi P_f h-4\pi P_f h}<2^{-P_0-5}.
$$

Indeed $B_*A_*^h\le 2^{P_f-P_0-12}$ and
$e^{-3\pi P_f h}\le 2^{-P_f}$. More precision increases $P_f$
while the periods $L_i'$ stay fixed. For $h=0$ the source omits
the filter entirely.

#### 4. Apply finite Fourier inversion to each congruence

For $0\le b_i<L_i'$ put

$$
c_i(b_i)=\frac1{L_i'}\sum_{j=0}^{m_i}
 a_{i,j}e^{\pi P_f j/(m_i+1)}e(-b_i j/L_i').
$$

The identity $[L\mid u]=L^{-1}\sum_{v=0}^{L-1}e(vu/L)$ supplies
the opposite sign on $J_i(z)$. Write $\mathbf b=(b_1,\ldots,b_h)$.
The filtered version of $T_b$ is exactly

$$
\begin{aligned}
\widetilde T_b&=\sum_{\mathbf b}
 \left(\prod_i c_i(b_i)\right)\mathcal W_{b,\mathbf b},\\
\mathcal W_{b,\mathbf b}&=\sum_{z\in\mathbb Z^s}
 I(z)e^{-\pi G(z)}e(Q_{b,\mathbf b}(z)),\\
G&=G_0+P_f V,\\
Q_{b,\mathbf b}&=\frac{bP}{\ell-1}+\sum_i\frac{b_iJ_i}{L_i'} .
\end{aligned}
$$

The finite transforms introduce no approximation in these identities.
The only change to the exact target so far is the mass outside the
constraints. Every $\mathcal W_{b,\mathbf b}$ has absolute value
at most $B_*$. It still contains the affine intervals, which are
the subject of [Section 9][windows].

There are $N_f=\prod_i L_i'$ tuples for each $b$. For each table,
summing $|c_i|$ over its frequencies cancels the normalization in
the triangle bound. Since $e^{\pi P_f}\le2^{5P_f}$,

$$
\sum_{\mathbf b}\left|\prod_i c_i(b_i)\right|
\le W_f=\prod_i[(m_i+1)2^{5P_f}A_*].
$$

#### 5. Check the precision through the final rounding

The [precision calculation][precision16] assigns the product of
table coefficients and the interval sum an absolute tolerance
$\eta$ each, with a tighter tolerance $\theta$ per table,

$$
\eta=\frac{2^{-P_0-8}}{N_f(1+B_*)(1+W_f)},\qquad
\theta=\frac{\eta}{4hW_f}\quad(h>0).
$$

Each individual bound in the product defining $W_f$ is at least
one. Perturbing each factor by at most $\theta$ changes the product
by at most $W_f((1+\theta)^h-1)\le\eta/2$, using
$e^{h\theta}-1\le2h\theta$ here. Multiplying the two approximations
and summing all tuples costs at most

$$
N_f\eta(B_*+W_f+1)\le2^{-P_0-8}.
$$

For the table coefficients the manuscript reduces the phase modulo
one and writes the argument as $w=\pi(\gamma+2i\alpha)$ with
$0\le\gamma\le P_f$ and $|\alpha|\le1$. It gives $\pi$ the bit budget

$$
q_*=\lceil\log_2(1/\theta)\rceil+\lceil\log_2 A_*\rceil+
 5P_f+\lceil\log_2(P_f+2)\rceil+16.
$$

This limits the argument perturbation to $(P_f+2)2^{-q_*}$.
For the rational approximation $\widehat w$, taking $j$ Taylor
terms with $j\ge\max(6|\widehat w|,q_*)$ gives
$|\widehat w|^j/j!\le2^{-j}$ by $j!\ge(j/e)^j$. The exponential
derivative and remainder prefactor are bounded by $2^{5P_f+2}$.
This leaves room to round each weighted term within $\theta/2$.
Sum the dyadics exactly, divide by $L_i'$ and round within another
$\theta/2$. There are at most $L_i'$ terms, so the normalized error
is at most $\theta$.

Finally each $\widehat f_b$ needs absolute error at most
$2^{-P_0-8}/((\ell+1)(1+B_*W_f))$. The computed inner values
have magnitude at most $B_*W_f+1$. Thus the total error from
these outer coefficients is below $2^{-P_0-8}$. Combining the
outside mass, tuple errors, outer coefficient errors and last
dyadic rounding gives

$$
\ell^2(2^{-P_0-5}+2^{-P_0-8})+2^{-P_0-8}+2^{-P_0-4}
\le\frac{26}{65536}<\frac14.
$$

The fraction $26/65536$ follows from using $\ell^2 2^{-P_0}\le2^{-8}$
and $2^{-P_0}\le2^{-8}$ in the paper's error terms.
It assumes each interval sum meets its requested accuracy.
Rounding the real part then recovers the integer $S_{\ell,\xi}$.
The remaining reductions follow Section 8.1.

#### 6. Count calls separately from live storage

The [frequency proposition][frequencies16] uses at most $2g$ low
levels plus the scalar sphere and top ball. The [shell bound][weights16]
gives $m_i+1\le B^2 n^{O(1)}$ per low level. The two other lengths
are at most $D_*$. Since $h\le2g+2$ and $g=O(\sqrt{\log n})$,

$$
N_f=(8h)^h\prod_i(m_i+1)
\le D_* B^{4g}=D_*Y^4.
$$

The powers of $n$ across the low levels and $(8h)^h$ fit in $D_*$.
So do the auxiliary primes, interpolation points and $\ell-1$
outer frequencies. The result is at most $D_*Y^4$ **interval-sum
calls per node**. Each call still has its own cost.

The [storage calculation][localcost] scans the tables separately
for the current tuple and uses a mixed-radix counter of
$O(1+\log_2 N_f)$ bits. The product of the periods counts visits.
The sum of the table lengths determines the scan for one coefficient.
The manuscript does not store the Cartesian product.

For [Section 9][windows] the precision request is
$M=\lceil\log_2(1/\eta)\rceil$. Here $G\ge0$ and the mass is at
most $B_*$, so its integer mass parameter can be
$\lceil\log_2 B_*\rceil$. The rational forms $G,Q_{b,\mathbf b}$
and at most $d$ [affine intervals][finite16] travel with those
bounds. The current code has no evaluator for this input at the
required absolute precision.

## Section 9, joint evaluation of affine intervals

One call from Section 8.2 asks for

$$
\mathcal W=\sum_{z\in\mathbb Z^s} e^{-\pi G(z)}e(Q(z))
   \prod_{i=1}^d[a_i\le p_i(z)<a_i+L_i]
$$

to absolute error $2^{-M}$. As above $e(u)=\exp(2\pi i u)$.
In [Section 9][windows], $d$ counts the intervals in this call,
$L\ge\max_i L_i$, and $b$ bounds both the negative part of the real
minimum of $G$ and the base-two logarithm of its Gaussian mass.
The $p_i$ are integral affine and may be dependent. An empty interval
kills the sum. With no intervals the [Appendix A theorem][gaussian]
applies directly.

The proof starts with a lemma for **additional variables in a short
box**. The original $p_i(z)$ need not be coordinates or have short
ranges. The rest of Section 9 constructs exactly the extra variables
to which the lemma applies.

### 1. Remove a short box using joint norm bounds

In the [short-box lemma][shortbox16], $x\in\mathbb Z^m$ has interval
endpoints of absolute value at most $B_0=n^{O(1)}$. The Gaussian
factor is $e^{-\pi(G_0(z)+G_1(x))}$, where $G_1$ is a sum of
nonnegatively weighted affine squares. The phase may couple $z$
and $x$.

Retain $\|x\|^2\le mB_0^2$, which contains the box. Write each
interval as $H(x_i-a)-H(x_i-b')$ for its endpoints $a,b'$, with
$H(y)=[y\ge0]$. In each of the $2^m$ signed terms the argument
vector satisfies $\|y\|^2\le mW^2$ with $W=2B_0$, by the triangle
inequality. Keeping the ball makes this bound valid even where
the expanded terms cancel.

At one step choose the least even $A\ge W^{1/5}$ and $T=A^2+1$.
Use the [common shell identity][weights16] with radix $T$ in
dimension $m$. In the notation of Section 9,

$$
1=\sum_{v,w\in\mathbb Z^m,\ R\le H_T}c_R,\qquad
r=y-Tw-Av,\quad R=\|r\|^2+\|v\|^2,\quad
H_T=\lfloor m(4T)^2/12\rfloor.
$$

For each pair $r,v$ with $r+Av\equiv y\pmod T$ there is exactly
one $w=(y-r-Av)/T$.
For the error vector $u=y-Tw=r+Av$, Cauchy–Schwarz gives
$\|u\|^2\le TR$. Since $Tw=y-u$,

$$
\|u\|^2\le\tfrac43mT^3,\qquad
\|w\|^2\le2mW^2/T^2+\tfrac83mT.
$$

Now write $H(y_i)=H(w_i)+(H(y_i)-H(w_i))$. Choose a subset $I$
of indices using the difference. For a nonzero product each such
index has $y_i$ and $Tw_i$ on opposite sides of the half-line
boundary, so $|y_i|\le|u_i|$. Insert the single constraint

$$
\sum_{i\in I}y_i^2\le T H_T
$$

**before separating the differences**. Each of the resulting
$\sum_I 2^{|I|}=3^m$ terms uses an argument vector $y'$ made of
$w_i$ and possibly $y_i$ for $i\in I$. Even where the separated
terms cancel, $\|y'\|^2\le TH_T+\|w\|^2$. With
$W^{2/5}\le T\le10W^{2/5}$ this is below $1400mW^{6/5}$.
The choice $T\asymp W^{2/5}$ balances the two leading terms
$mT^3$ and $mW^2/T^2$.
The next radius parameter is $W'=\lceil40W^{3/5}\rceil$.
The factor $m$ stays outside the recurrence.

### 2. Account for the short-box paths

Use the first $\ell$ with
$(3/5)^\ell\lceil\log_2(2B_0)\rceil\le1$. Here $\ell$ counts
steps, distinct from the auxiliary prime in Section 8. Since
$W'\le41W^{3/5}$, iterating gives $W_\ell\le2\cdot41^{5/2}$
after $O(\log\log(n+4))$ steps.

The [terminal step][paths16] explicitly enumerates nonnegative
integer vectors $u$ with $\|u\|^2\le mW_\ell^2$ and imposes
$\|y^{(\ell)}-u\|^2\le0$. This enforces the remaining half-lines
by equality to exactly one such vector. The number of choices is
at most $[e^\pi(1+W_\ell)]^m$, by majorizing the ball indicator
by $e^{\pi m-\pi\|u\|^2/W_\ell^2}$ and summing coordinatewise.
Enumeration proceeds one coordinate at a time, subtracting its
square from the residual budget. Every feasible prefix extends by
zeros. The terminal radius bound is independent of $B_0$, though
the count is still exponential in $m$.

Each path has the initial ball, at most two quadratic constraints
per step and the final equality. Apply [Section 8.2][damping16]
once to all of them, with the signed rational shell weights.
The initial ball controls $x$. In a common null direction each
successive $R$ forces the new $v$ and then $w$ to vanish, so
together with $G_0$ the Gaussian is positive definite.

The two new table lengths per step are at most $1+4mT^2/3$ and
$1+4mT^3/3$. The recurrence gives
$\sum_{j<\ell}\log_2(2W_j)=O(\log_2(2B_0)+\ell)$, so the
product of filter periods is at most
$(2B_0)^{O(1)}(2hm)^{O(\ell+1)}$ with $h\le2\ell+2$.
For a short-box precision request $M_{\rm box}$, the paper uses

$$
N_p=\bigl(2\cdot3^\ell\lceil24(1+W_\ell)\rceil\bigr)^m,\qquad
P_0=M_{\rm box}+\lceil\log_2 N_p\rceil+4
$$

to cover all paths. Each frequency now requires an unrestricted
Gaussian in $s+m+2m\ell$ variables. The lemma charges
$2^{O(s+m\log\log(n+4))}n^{O(1)}$ bit time and space, conditional
on the shell and unrestricted Gaussian results.

### 3. Decompose each original interval by scale

Return to the original $d$ intervals. For one, set $\beta=a_i-1/2$,
$\Phi(x)=\int_{-\infty}^x e^{-\pi v^2}\,dv$ and $F=\Phi-1/2$.
The [smoothed interval][scales16] is

$$
E_\sigma(u)=\Phi((u-\beta)/\sigma)-
             \Phi((u-\beta-L_i)/\sigma).
$$

Both boundaries are half-integers. Every integer argument is at
least $1/2$ from either one. Set $T_0=M+b+d+32$, take the least
power of two $A_0$ with $A_0^2\ge4T_0$, and put
$\sigma_j=L_i/2^j$, $J_i=\lceil\log_2(2A_0L_i)\rceil$.
The final width is at most $1/(2A_0)$, giving pointwise error
below $2^{-4T_0}$. The product costs at most $d2^{b-4T_0}$
after summing with the Gaussian mass bound.

Telescope $E_{\sigma_0}+\sum_{j=1}^{J_i}(E_{\sigma_j}-E_{2\sigma_j})$.
The coarse term gives $F(x_i)-F(x_i-1)$. A finer term gives
$F(x_i)-F(x_i/2)$ at the left endpoint minus the same expression
at the right endpoint.
In both cases $x_i=(p_i(z)-e_i)/\sigma_j$ for a chosen half-integer
endpoint $e_i$. Thus each group contains factors
$f_i(x_i)=F(x_i)-F(y_i)$ with $y_i=x_i-1$ or $x_i/2$, and

$$
N_G=\prod_i(1+2J_i)
\le[O(1+\log_2(2L)+\log_2(n+2))]^d .
$$

This counts one coarse choice and two choices per finer scale.
It is the source of the length dependence in the theorem.

### 4. Introduce one damping parameter for the whole group

Both endpoint differences obey $|f_i(x)|\le 2^5 e^{-\pi x^2/4}$.
The [shared extrapolation][epsilon16] uses

$$
H(\epsilon)=\sum_z e^{-\pi G(z)}e(Q(z))
             \prod_i e^{-\pi\epsilon x_i^2} f_i(x_i).
$$

Keeping each endpoint difference together matters here. Its
individual $F$ terms approach nonzero limits at infinity.
The decay of the difference gives uniform absolute convergence for
$\Re\epsilon>-1/8$ and $|H|\le2^{b+5d}$. We want $H(0)$.
The paper evaluates the **combined differences** at

$$
\begin{aligned}
\Lambda_0&=M+b+5d+\lceil\log_2 N_G\rceil+32,\\
l_0&=1024\Lambda_0,\qquad
\epsilon_j=2+j/(64l_0),\quad 0\le j\le l_0.
\end{aligned}
$$

On the circle centered at $2$ of radius $2+1/16$, the ratio in
the Cauchy interpolation remainder is at most
$(2+1/64)/(2+1/16-1/64)=129/131$. The error at zero is at most
$33\cdot2^{b+5d}(129/131)^{l_0+1}<2^{-10\Lambda_0}$.
The exact Lagrange weights have absolute sum below $2^{10l_0}$,
so requesting $P=16l_0$ bits of absolute accuracy per value
contributes at most $2^{-6l_0}$. One interpolation serves all
$d$ factors in each group.

### 5. Use half-integer frequencies

At a fixed $\epsilon_j$ put $R=P+b+20d+32$, $D=8R$, $J=DR$
and $r_j=2j+1$ with $j$ now a frequency index. Integrating the
[shifted Poisson formula][halfgrid16]

$$
\frac1D\sum_{j\in\mathbb Z} e^{-\pi r_j^2/(4D^2)}e(r_j u/(2D))
=\sum_{k\in\mathbb Z}(-1)^k e^{-\pi(u-kD)^2}
$$

from $y$ to $x$ gives $F(x)-F(y)$ from the $k=0$ term.
Truncating the left side gives the finite approximation

$$
\mathcal F(x,y)=\sum_{j=-J}^{J-1} e^{-\pi r_j^2/(4D^2)}
 \frac{e(r_jx/(2D))-e(r_jy/(2D))}{\pi i r_j}.
$$

The half shift makes every $r_j$ odd. There is no zero frequency,
and the same oddness will make the next geometric sum exact.

On $|x|\le R$ the integration segment lies in $|u|\le2R$. The
translated Gaussian copies in Poisson summation cost at most
$4e^{-\pi(D-2R)^2}$ there, and the discarded frequency tail costs
at most $4e^{-\pi R^2}$. Integration gives error at most
$32R e^{-\pi R^2}$. For $|x|>R$ the shared damping gives the
bound $(4J+1)e^{-2\pi R^2}$. Thus the **damped** error is below
$2^{-2R}$ uniformly. The damped approximants have modulus at most
two, so replacing all factors costs less than
$d2^{b+d-2R}<2^{-P-6}$.

### 6. Remove all reciprocals with one more interpolation

Expanding the frequency vectors explicitly would cost $(2J)^d$.
Keeping $j_i$ as variables leaves a reciprocal $1/(\pi i r_{j_i})$
that is outside the Gaussian form. The [second interpolation][recip16]
replaces every reciprocal with the same parameter $t$,

$$
A(t,r)=\frac{t}{e(rt/2)-1},\qquad A(0,r)=\frac1{\pi i r}.
$$

This local $t$ is independent of the Tate parameter. For the
combined sum $\mathcal H(t)$ set

$$
\begin{aligned}
B_2&=2^b(8J)^d,\qquad l_1=8(P+\lceil\log_2 B_2\rceil+32),\\
A_1&=64J+4l_1,\qquad P_j=A_1+j,\qquad t_j=1/P_j
\quad(0\le j\le l_1).
\end{aligned}
$$

On the disk centered at $1/A_1$ of radius $2/A_1$ we have
$|\pi i r t|\le6\pi J/A_1<1/3$. Removing the singularity at zero
gives $|A|\le2/(\pi|r|)\le1$ and $|\mathcal H|\le B_2$.
The nodes are within $1/(5A_1)$ of the center, giving the
Cauchy ratio at most $5/9$. Extrapolation to zero costs at most
$2B_2(5/9)^{l_1+1}<2^{-P-6}$. The weights are

$$
\omega_j=\frac{(-1)^{l_1-j}P_j^{l_1}}{j!(l_1-j)!},\qquad
\sum_j|\omega_j|\le W_2=[2(A_1+l_1)]^{l_1}.
$$

At $P'=P_j$ put $q=e(r/(2P'))$. Since $q^{P'}=-1$ for every odd
$r$, the geometric sum equals $2/(1-q)$. Consequently

$$
A(1/P',r)=-\frac1{2P'}\sum_{k=0}^{P'-1}e(rk/(2P')).
$$

At the interpolation nodes the reciprocal factor has become a
sum of phases with the product $(2j+1)k$. This has degree two
in the frequency index and the new bounded index.

### 7. Identify the exact short box and combine the errors

For each of $2^d$ choices $X_i=x_i$ or $y_i$, the [resulting sum][boxend16]
has ranges $z\in\mathbb Z^s$, $-J\le j_i<J$, $0\le k_i<P'$
and summand $e^{-\pi G'}e(Q')$. Within the signed scale group,
choosing $y_i$ at $u$ positions gives outer factor
$(-1)^{d+u}(2P')^{-d}$ from the geometric sums and endpoint
subtractions. Its forms are

$$
\begin{aligned}
G'&=G(z)+\epsilon\sum_i x_i(z)^2+\sum_i\frac{(2j_i+1)^2}{4D^2},\\
Q'&=Q(z)+\sum_i\frac{(2j_i+1)X_i(z)}{2D}
         +\sum_i\frac{(2j_i+1)k_i}{2P'}.
\end{aligned}
$$

The damping always uses $x_i$, even when $X_i=y_i$. The phase
has degree at most two because $X_i$ is affine. The $k_i$ have
no Gaussian decay here. They are bounded by the box and later
controlled by the short-box lemma's initial ball. That lemma
now applies with $m=2d$ and $B_0=\max(J,P')$, polynomial in $n$.
The original interval lengths enter the scale count and rational
coefficients without becoming box side lengths.

The endpoint coefficients have absolute sum $2^d/(2P')^d\le1$.
Take $M_{\rm box}=P+12+\lceil\log_2 W_2\rceil$. After extrapolating
in $t$ the propagated error is at most $2^{-P-12}$. Together
with the half-grid error and the second interpolation remainder
this is below $2^{-P}$ per $H(\epsilon_j)$. Extrapolate in
$\epsilon$, add the scale groups and allow for final rounding.
The [total absolute error][finish16] is bounded by

$$
d2^{b-4T_0}+N_G(2^{-10\Lambda_0}+2^{-6l_0})+2^{-M-2}<2^{-M}.
$$

Both interpolation grids are shared across groups. The manuscript
uses exact rational interpolation weights and a common dyadic grid
for the inner results. It visits groups, paths and frequencies
sequentially. Combining the short-box bound with $N_G$ yields

$$
\begin{aligned}
\text{bit time}&\le 2^{O(s+d\log\log(n+4))}
 (1+\log_2(2L)+\log_2(n+2))^d n^{O(1)},\\
\text{working bits}&\le 2^{O(s+d\log\log(n+4))}n^{O(1)}.
\end{aligned}
$$

With Section 8's bounds this is [at most $D_* n^{d/2}$][localcost]
per interval-sum call. The remaining input from Appendix A is an
unrestricted Gaussian evaluator in dimension
$s+2d+4d\ell=O(\sqrt n)$ with certified absolute error.
These are the manuscript's conditional bounds. Note 240 has no
implementation of the joint interval evaluator.

## Bounds on intermediate representations

Without `--sphere` the [audit](240_code/check.py) runs the earlier
single-link experiment. Run it from the repository root.

~~~sh
python3 -IBS notes/240_code/check.py
python3 -IBS notes/240_code/check.py --all
python3 -IBS notes/240_code/check.py --field 211 --b 29 --radix 7
~~~

Each [query](240_code/bounds.py) carries a certified toy model and
a balanced two-digit radix. The field determines the available
interpolation residues. The order and radix determine the exponent
bounds, packing width and clearing power. The degree experiment
uses the same query for each family.

By default the audit uses the first matching model. Use `--all` to
include every matching model, including different orders in the same
field. For this toy study I chose the largest $B=4^k+1$, $k\ge1$,
satisfying $4J_{\max}(1+B^2)<M^2$, where
$J_{\max}=2\lfloor B/2\rfloor^2$. This keeps the span of each
sphere below the order and gives $B=5$ on the ten models. It is
a choice for the two-digit experiment. The paper selects its
parameters using the input bit length. An explicit `--radix`
overrides this choice for the audit, which reports whether the
span condition holds.

The default run constructs the raw exponent polynomials for one
whole product, checks their size and checks a necessary condition
for the ungrouped interpolation plan. It stops at the first failed
condition. **The audit computes neither a smooth aggregate nor a scalar.**
A rejected plan ends the calculation.

## Open mathematical obligations

The reproduction target is the manuscript's [chain weight][nets],
summed over a digit sphere and expressed with [all column
multipliers][search]. The separate two-digit audit uses
$v=(x_0+B x_1,-1)$ and $e=(1,0)$ and studies

$$A_J(1)=\sum_{x_0^2+x_1^2=J} C_{M,v}W_{Mv+2e}$$

on the smooth curve. Intermediate squared nets in the chain can
change the summand values even when the support agrees. The
[one-link degree certificates](#actual-degrees-on-the-eight-bit-cm-curves)
therefore cannot certify the grouped calculation. The following
obligations concern this reproduction.

| Stage | Evidence still needed |
|---|---|
| Grouping | The [grouped calculation](#grouped-sphere-calculation) now derives the bounds for one supplied query. Check the transformed rank-two products through branch evaluation with the same column multipliers. |
| Shell weights and truncation | The [common weights](#section-6-exact-shell-weights-for-the-grouped-calculation) are computed and checked for these groups. The general existence proof and the full support bounds for every slope still need independent review. |
| Node evaluation | Produce the aggregate at each node with the digit variables still symbolic. Bound all frequency visits, live tables, arithmetic precision and rounding error. A Gram identity alone does not certify a rounded result. |
| Reconstruction | Apply the [Section 7 argument](#section-7-from-a-cleared-sum-to-the-value-at-one) to an actual transformed sum. Certify the full digit bounds, denominators, node capacity and exact node values for each group before combining branches. |
| Restricted queries | Derive the parent and restricted sums within the same budget. Check that the children partition the parent and prove when cancellation permits a witness to be isolated. |

The work of verification counts too. A final equality $[k]P=Q$
can check a proposed witness but cannot certify any of the preceding
steps. The audit and degree experiment read only public curve and
query data. The CSV is a recorded output used for regression checks.

## What the two manuscripts already do at one

**The December 15 preprint already combines the final operations
into one linear functional.** The [query overview][oldguide] places
it after the auxiliary interpolation. The [original notes, equation
(2)][oldnotes] explicitly use $[S^K]G(S)/(1-S)=G(1)$, and
[One outer node at a time][oldtranspose] gives a weight for each
interpolation node. The December 16 [discussion of earlier
versions][versions] explains the different storage and machine
models. The two schedules should be distinguished.

### December 15, one outer node at a time

Write $B_\lambda(t)$ for the Lagrange basis polynomial called
$L_\lambda$ there, to distinguish it from our $L_K$ below.
For branch $\epsilon$ and node $\lambda$, the manuscript weights
the returned node value $\widehat H_\epsilon(\lambda)$ by

$$
\alpha_{\epsilon,\lambda}
=[S^K]\, W_\epsilon(S)(1+S+\cdots+S^K) B_\lambda(t(S)).
$$

Here $W_\epsilon$ includes the clearing power and the ordinate
projection. Summing these weighted values over the nodes, signed
groups and branches produces the numerator at one. The degree
bound applies to the combined numerator. An individual branch
need only agree through the truncation order.

The equality with our coefficient formula follows directly.
Using $s(t(S))=S$ and keeping only terms through degree $K$ gives

$$
\alpha_{\epsilon,\lambda}
=[t^K]\, L_K(t) W_\epsilon(s(t)) B_\lambda(t).
$$

This is the same functional evaluated on a different basis. Our
test passes an already combined series to the functional. The
manuscript applies it to the basis polynomials before accumulating
the node values. Its [finite residue formula][oldresidue] supplies
a different implementation for implicit substitutions. We have
not reproduced the earlier streaming algorithm.

These weights sit **outside** the numerical Gaussian sum. The
[earlier cost proof][oldcost] charges the fixed bases and output
weight once per outer node, separately from its auxiliary
frequencies. It explicitly identifies the term
$6/\alpha+\alpha/2$ as the reason that cheaper fixed-series work
alone cannot improve its $\sqrt{12}$ bound. Streaming weights
still requires enough [distinct interpolation nodes][oldnodes].

### December 16, interpolate before division

The [single-head schedule][schedule] stores truncated unit arrays
and returns one ring element per node. The [lifting step][late]
interpolates over the lifted ring, keeps coefficients through $K$,
divides their cleared coordinates and reduces to the input field.
It then changes parameter, applies branch weights and adds branches
to reconstruct $G(S)$. The last step is evaluation at one and
division by $D(1)^{e_0}$. The [array budget][arrays] explicitly
charges for the long arrays, composition and interpolation.

In particular the division by a power of the characteristic
cannot generally be moved to each node. The manuscript's example
$3+t^{K+1}$ is divisible by three through degree $K$, while its
value at $t=1$ is four modulo nine. The earlier field formula does
not justify dividing individual lifted values. The [bounded lifting
check](#a-bounded-check-of-the-section-7-identity) and the later
field calculation exercise separate stages.

### What the eight-bit experiment measures

All ten fixtures have $n=3+\lceil\log_2 p\rceil=11$. Applying the
[December 16 parameters][parameters] gives $a=4$, $d=6$, $g=1$
and $B=Y=17$. Every tested order lies below $8aB=544$. The
[order step][smallorder] would therefore finish by enumeration.
We deliberately exclude this path. Even forcing the later
schedule would give a prescribed $K\ge4Y^2=1156$, already above
the available nonzero residues for a nonconstant node calculation.
This is a limitation of instantiating this schedule at eight bits.
It gives no lower bound on the true degree.

Our radix-five, one-link degree measurements do not test the
manuscript's grouped degree bound. Moreover, for a chain with
interior endpoints $A_h$ the [telescoping identity][nets] gives

$$
\Omega_{\rm chain}(v)=\Omega_{\rm one}(v)
  \prod_{h=1}^{t-1} W_{A_hv+e}^2 .
$$

Under the annihilation hypothesis both weights have the same
support. Their numerical values and the sums over spheres can
differ. The [column change][search] then preserves the chosen
chain expression when its multipliers are included. The relevant
comparison is between the chosen chain and its transformed
expression, with degree and node counts derived for each resulting
sum. Requiring agreement with the old one-link weight would be
a mistaken test.

## Evaluating at one as a single coefficient

For a polynomial $G(S)$ of certified degree at most $K$, write
$S=s(t)$ with $s(0)=0$ and $s'(0)\ne0$. Set $F(t)=G(s(t))$.
The quantity needed at the smooth curve can be written

$$
G(1)=[S^K]\frac{G(S)}{1-S}
    =[t^K] F(t)\,L_K(t),\qquad
L_K(t)=\frac{s'(t)}{1-s(t)}
       \left(\frac{t}{s(t)}\right)^{K+1}.
$$

The first identity adds exactly the coefficients of $G$. For the
second, write the coefficient as the residue of
$G(S)\,dS/((1-S)S^{K+1})$ at zero and substitute $S=s(t)$.
This also works in positive characteristic. For example, prove the
identity first over the rationals with indeterminate coefficients
of $s$. Each coefficient is integral in those indeterminates and
the inverse of the linear coefficient, so the identity reduces
modulo the field characteristic. No division by a series index
is required.

The weights on $[t^j]F$ are $[t^{K-j}]L_K$. They depend on the
change of parameter and the bound, and can be shared by polynomials
with that same bound. This avoids solving for all the coefficients
in the $S$ basis. It does **not** allow setting $t=1$ in a formal
series or multiplying the separately projected factors at zero.

### What the experiment establishes

[The implementation](240_code/deformation.py) uses $s(t)$ through
order $K+1$ for the derivative and unit quotient. With $K=55$ it
uses 56 field weights for the small cleared polynomials. It applies
the same functional to their common denominator and divides once
that denominator has been checked at one. [The tests](240_code/test_degrees.py)
disable the triangular substitution during this step. All 90 values
on the first family of each of the ten models agree with the
division polynomials and tangent formulas. The independent
coefficient check uses the same input series.

The boundary is sharp for arbitrary polynomials. On the original
family the functional sends each $s(t)^j$, $0\le j\le55$, to one
and $s(t)^{56}$ to zero. In general $S^{K+1}$ is indistinguishable
from zero through order $K$ at zero and equals one at the endpoint.
Thus this is a linear functional on a degree-bounded input, and
multiplication may exceed the bound. Even an exact leading
coefficient plus a short prefix is insufficient in general. Adding
$cS^j$ at any missing interior degree preserves both and shifts
the endpoint by $c$.

### What remains for the full sum

Let $F_J(t)=G_J(s(t))$ include the clearing factor, branch weights
and the whole signed sum. On the original $J=5$ example,
$D(1)=(4y_1^2)(4y_2^2)(x_2-x_1)=44$ in the input field.
Here $D(1)^{e_0}=55$ and its inverse is 91. The exact target is

$$
A_5(1)=91\,[t^K]F_5(t)L_K(t)\pmod{139},
\qquad K=113\,824\,805.
$$

This specifies the missing computation for the ungrouped experiment. The small-net
test does not supply $F_5$. A dense implementation of the final
dot product alone would visit $K+1$ entries. No such array is
allocated here. The grouped expression now has a symbolic description.
Production of the weighted coefficient remains open in this code.
The functional still needs $s(t)$ and either the combined series or
its action on the interpolation basis. It does not resolve the
separate interpolation and division within the lifting stage.

## What counts as bounded

Use the [paper's notation][scales] in this section only. For field
size $q$, let $n=3+\lceil\log_2 q\rceil$, $X=\sqrt{n\log_2 n}$
and write $F=2^{O(\sqrt n)}$. The [digit parameters][parameters]
are $a=\lceil\sqrt n\rceil$ small digits of radix $B$, grouped
into $d\sim\sqrt{12n/\log_2 n}$ blocks of radix $Y$, with
$\log_2 Y\sim X/\sqrt{12}$. The fixed experiment uses two
digits of radix five by choice. It does not instantiate this schedule.

Record the index set, bit width, peak live copies and total visits
for each array or loop. Include caches, temporary products and
suspended recursion frames. The [paper's bounds][space] give these
targets for a reproduction.

| Quantity | Claimed upper bound |
|---|---:|
| All live storage in bits, including outer series and interpolation | $F Y^2$ |
| All live storage in bits inside one node | $F$ |
| Node evaluations across the search | $F Y^2$ |
| Auxiliary frequency tuples visited per node | $F Y^4$ |
| Short-record operations per node | $F Y^4 n^{d/2}$ |
| Total single-tape time | $F(Y^{10}+Y^6 n^{d/2})$ |

In particular the outer space target has leading constant
$2/\sqrt{12}=1/\sqrt3$ on the $X$ scale. Local space has
leading constant zero. These asymptotic statements give no exact
byte cap at eight bits. Counting a packed integer as one entry
would hide its width. Streaming a table saves space but still
charges every visit. The [frequency loop][localcost] explicitly
charges the product of periods in work while storing separate tables.

For this reproduction keep digit variables symbolic through each
node. Each node returns a single ring element for the aggregate.
Interpolate, project and specialize the aggregate before reading
any digit. An unaccounted stage leaves the complexity claim open.

| Route excluded from bounded recovery | Cost or obstruction |
|---|---|
| Dense smooth endpoint | One spectrum has $6^2=36$ entries for 25 digit pairs. Extending it to $a$ independent axes with periods at least $B$ needs $B^a>2^n$ entries even before caches. Streaming all those entries still violates the time bound. |
| Nodal monomials | The loop visits $2M$ powers per branch before collection. It already takes exponential work for group orders $M$ comparable to $q$. |
| Point matching | The two-digit split generalizes to about $B^{a/2}$ half-vectors. This also grows exponentially in $n$. |
| Literal single link | With $H_C\ge1$, the chosen clearing budget already includes a term proportional to $M^2$. The manuscript [splits the chain and changes columns][search] before taking its degree bound. |

A compact expression can take more bytes than a dense table on
a tiny input. The distinction is how its size and the cost of
constructing it grow. No condition here compares bytes to the
number of solutions.

### Exact size before the first lifting step

[The toy description](240_code/bounds.py) combines the [Tate
product][nodal] with the [signed quotient][cone] for
$C_{M,v}W_{Mv+2e}$, $v=(x_0+5x_1,-1)$. Leave six variables free,
$z=(x_0,x_1,r,\ell,\nu,k)$. The terminal theta index is $r$.
The other three indices belong to the quotient. The signed
indicator $[\nu\ge0]-[k<0]$ and the common $\Lambda^{-1}$
are fixed in the schema. No term of this raw expression is summed.
The reflection at $\nu=0$ would still be needed before truncation.

The six exponents of $\gamma\Lambda,U_1,U_2,\Theta(U_1),
\Theta(U_2),\Theta(U_1U_2)$, the power of $t$, the sign exponent
and the digit energy are integer-valued quadratics. For instance
the power of $t$ is $T_r+T_\ell+T_{\nu+1}+\nu k$. Each form has
at most $\binom{s+2}{2}$ coefficients for $s$ variables in the
[integral basis][basis]. For $s=6$, finite differences require
exactly 28 evaluations of the **exponents** at zero, unit vectors
and sums of two unit vectors. These evaluations involve no curve
points, weights or digit searches.

At those probes the net indices have magnitude at most
$R=M(2B+2)+2$. In the expressions in the code, $|i|\le2B$,
$|M\ell+k|\le 2M+2$ and each triangular term on an index
of magnitude at most $R$ is at most $R^2$. Each raw exponent
is bounded in magnitude by $16R^2$ by the triangle inequality.
Second differences have absolute coefficient sum four, so
$64R^2$ suffices for every stored entry. This gives a signed
width of 29 bits here.

$$9\cdot28\cdot29=7\,308\text{ bits},\qquad
\lceil7\,308/8\rceil=914\text{ bytes}.$$

This 914-byte figure applies to the first model. With the same
default radix the ten models take 29 or 30 bits per coefficient
(914 or 945 bytes). The explicit radix-seven example above takes
31 bits (977 bytes). This is the packed coefficient payload only. It excludes Python
object overhead, the shared schema, unit series, branch multipliers,
shell tables and all later stages. The [tests](240_code/test_bounds.py)
check the probe count, round-trip the payload, reject oversized
descriptions and check that a failed capacity test ends the audit.

### Where the literal plan fails

For the [ungrouped cutoff](#cost-of-expanding-the-entire-product)
the chosen $K$ is $6\,997\,120\,512$. The [interpolation schedule][nodes]
uses $N=1+E_*+3Kr_0J_0$ distinct nonzero residues. Already
$N\ge K+1$ since at least one shifted pair is required and
$J_0\ge1$. There are only 138 choices in $\mathbb F_{139}$. Lifting
two copies of the same residue gives a nonunit difference. The
audit rejects this plan before allocating any series. This tests
one sufficient cutoff and one interpolation schedule. It gives
no lower bound on the true degree. The paper assumes sufficiently
large inputs at this step and explicitly allows small cases to
be handled separately.

## Actual degrees on the eight-bit CM curves

For the original $p=139$, $b=2$, $M=163$ fixture and the energy-five
query, **the cleared aggregate has degree 113,824,805**. The earlier
6,997,120,512 was a sufficient precision budget. The highest
coefficient is $2$ in the input field. This does not determine
the value at $S=1$.

Run [degrees.py](240_code/degrees.py) for the table or reproduce
[all 120 rows](240_code/degrees.csv) with the second command.
The third command checks a separate cancellation case.

~~~sh
python3 -IBS notes/240_code/degrees.py
python3 -IBS notes/240_code/degrees.py --csv
python3 -IBS notes/240_code/degrees.py --cancellation
~~~

### What varies

Use the first $b$ for each distinct prime order $M$ on
$y^2=x^3+b$ over split primes $128<p<256$, as in note 239.
The [toy setup](240_code/toy.py) uses Cornacchia's algorithm for
$p=u^2+3v^2$ and the six possible traces $\pm 2u,\pm(u+3v),\pm(u-3v)$.
Equal sextic characters give isomorphic curves. Choose the first two
distinct abscissae with the smaller ordinate by taking square roots
only for those two inputs. No scalar label is used. For each model take the first
three positive $\xi$ outside the two input abscissae for which
$1+4\xi$ is a nonzero square. This gives split nodal ordinates.
Keep the first $\xi$ and pair it with each of the next two.

**Verification costs.** For supplied coordinates the membership
test is a range check and $y^2=x^3+b$ in the field, a constant
number of field operations. For a claimed prime order $M$ first
check primality and the Hasse interval. Then $[M]P=O$ for an
affine $P$ and $2M>p+1+2\sqrt p$ certify the full order. This takes
one binary multiplication with at most $2\operatorname{bitlength}(M)$
group operations. Checking a proposed scalar separately uses
$[k]P=Q$. None of these checks generates other input points.

The study visits the split prime candidates in the fixed eight-bit
interval once. Fixture selection allows at most eight noncube
probes per field, 32 twist labels per field, eight abscissae per
selected twist and 16 nodal abscissae per model. These limits cover
this sample only. Setup raises an error on exhaustion. It examined
13 twists and extracted 26 square roots to obtain the ten models.
No table of field residues is built.

Hold the center at zero, the radix at five and the width at two.
Use the same one-link expression and common $e_0$ for every sphere
of a model. Write $A_J$ for the projected aggregate before clearing,
$G_J=D^{e_0}A_J$, and $g_J$ for the pole order of $A_J$ at infinity.
The actual degree in this experiment is
$K_{\rm actual}=\deg_S G_J=e_0\deg D+g_J$. This is specific to the
query, the deformation and the clearing convention. The degree
of the lifted interpoland is a separate quantity.

| $p$ | $b$ | $M$ | trace | $g_5$ | $K_{\rm actual}$ first family | second family |
|---:|---:|---:|---:|---:|---:|---:|
| 139 | 2 | 163 | -23 | 4,494,805 | 113,824,805 | 127,491,055 |
| 163 | 2 | 139 | 25 | 3,269,197 | 92,723,239 | 92,723,239 |
| 163 | 3 | 181 | -17 | 5,541,775 | 157,191,937 | 157,191,937 |
| 181 | 18 | 163 | 19 | 4,494,805 | 113,824,805 | 127,491,055 |
| 199 | 3 | 211 | -11 | 7,530,085 | 213,598,207 | 190,701,749 |
| 211 | 2 | 199 | 13 | 6,698,257 | 189,999,979 | 189,999,979 |
| 211 | 29 | 241 | -29 | 9,822,595 | 278,635,477 | 278,635,477 |
| 223 | 5 | 229 | -5 | 8,864,809 | 251,584,849 | 251,584,849 |
| 229 | 6 | 223 | 7 | 8,410,585 | 238,577,395 | 238,577,395 |
| 241 | 13 | 211 | 31 | 7,530,085 | 190,701,749 | 213,598,207 |

**Two effects separate cleanly.** For the 20 main families,
$g_5=169M^2+29M-83$. In particular the two models of order 163 have
different fields and traces but identical growth. Within a model
the clearing degree can change. Put $d_j=x_j-\xi_j$ in the field
and $\delta=\deg_S(x_2(S)-x_1(S))=[d_1\ne d_2]$. Each $E_j$ has
degree four with leading coefficient $d_j^2$, so $\deg D=8+\delta$.
The change on the first row is exactly one copy of
$e_0=(15M+2)^2+(17M)^2=13,666,250$.

Over the six nonempty spheres per family the clearing accounts
for at least 95.37 percent of the degree. Even the smallest
$g_J$ in the CSV exceeds the number of nonzero field residues.
Multiplying $A_J$ by **any** nonzero polynomial clearing its poles
adds the degree of that polynomial to $g_J$. Reducing the clearing
alone cannot make the literal interpolation schedule fit. This
conclusion applies to the fixed ungrouped expression. The paper
changes the expression before it interpolates.

### A certificate from infinity

We only need the highest nonzero coefficient. Put $z=1/S$ and
scale $x,y$ by $z^2,z^3$. The new coefficients are
$a_1=z-1$, $a_6=(b-1)z^4+z^5$. On the scaled curve the two
ordinates at each $x'_j=d_jz+\xi_jz^2$ have orders two and one.
Call them small and large respectively. The input ordinate for
projection is $z^3y_j$. Thus the small branch has interpolation
weight $1+O(z)$ and the large branch has weight $O(z)$.

The [Tate equations][nodal] at this second node give scale
$\gamma=-1+z+O(z^4)$ and period $T=(1-b)z^4+O(z^5)$.
Indeed the nodal change of coordinates with $a_6=0$ has
$\gamma=a_1$, zero translations and zero period. The first change
in $a_6$ is $-\gamma^6 T$. The small branches have parameters
$U_j=d_jz+O(z^2)$ from the leading term of $X(U_j,T)$.
The series converge formally since $0<\operatorname{ord}_z U_j<4$.
The other branches correspond to negating the points.

For the small pair and net index $(n,m)$ put $n+m=4h+r$ with
$0\le r<4$. Write $Z=U_1^n U_2^m=T^h V$ and
$w=d_1^n d_2^m(1-b)^{-h}$. The theta shift gives

$$\Theta(Z,T)=(-1)^h T^{-h(h-1)/2} V^{-h}\Theta(V,T).$$

The last theta has constant term $1$ for $r>0$ and $1-w$ for
$r=0$. The other theta bases in the net denominator are units
with constant term one. Including the inverse scaling of weight
$n^2+m^2-nm-1$, the largest possible exponent of $S$ is

$$H(n,m)=\left\lfloor\frac{5n^2+5m^2-6nm-4}{8}\right\rfloor.$$

Indeed the triangular powers of $U_1,U_2$ contribute $T_n+T_m$
to the valuation in $z$ and the theta shift contributes
$-2h(h-1)-hr$. The code evaluates the coefficient at this bound
in the actual field. A bound alone never certifies equality.

For $C_{M,v}$ the bound is $H(Mv)-H(v)$. At a possible zero of
the denominator theta, shift its argument to valuation zero.
The potentially singular ratio reduces to
$(1-V^M)/(1-V)=1+\cdots+V^{M-1}$ times units by the theta product.
It cannot add a pole. This justifies the bound even for the terms
whose leading coefficients we do not compute.

### Why the aggregate has the certified degree

Negating both points preserves the growth bound. Negating just
one changes it to $H(n,-m)-\delta nm$. This follows from the
net normalization under $Q\mapsto-Q$, which replaces $m$ by
$-m$ and introduces $(x_2-x_1)^{-nm}$ up to sign. Thus the
cross coefficient in the numerator of $H$ becomes $6-8\delta$.
Its absolute value is at most six. For odd $M$ the fractional parts
in $H(Mv)-H(v)$ cancel since $M^2=1\bmod 8$, including after a flip.

On a nonempty sphere let $I$ maximize $x_0+5x_1$. For energies
$0,1,2,4,5,8$ the unique maxima are $0,5,6,10,11,12$ respectively,
by the squares $0,1,4$. Energies $3,6,7$ give zero polynomials.
For every index $i$ the quotient bound is at most
$(M^2-1)(5I^2+5+6I)/8$ because $|i|\le I$.
For the terminal net $|Mi+2|\le MI+2$, with equality only at $I$.
The two upper bounds are attained together on the small pair at
$I$, provided the leading terms survive. Flipping one point at
$I$ strictly lowers the terminal bound since its index has
opposite signs. Flipping both loses at least two powers through
projection. All other indices lose more than one power from
the terminal bound alone for these orders. Hence the unique
highest term cannot cancel against another digit or branch.

In the main sample all three needed net coefficients are nonzero.
The pole order follows directly from

$$g_J=H(MI,-M)+H(MI+2,-M)-H(I,-1).$$

The leading coefficient of $G_J$ is the corresponding product
and quotient of the three net coefficients times
$\operatorname{lc}(D)^{e_0}$. Finding $I$ here only identifies
the highest power at infinity. It gives no test of the value at
$S=1$ or of which digit pair survives there.

### A cancellation with the same curve and clearing degree

As a separate stress test on $p=139,b=2,J=5$ choose
$(\xi_1,\xi_2)=(1,128)$. The terminal index $(1795,-163)$ has
$h=408$, $r=0$ and $w=1$. For the next coefficient the relative
linear corrections to $U_j$ and $T$ are respectively

$$u_j=\xi_j/d_j+2-2d_j,\qquad t_1=6+1/(b-1).$$

These follow by expanding $X=U+2U^2+O(z^3)$ and
$T=-a_6/\gamma^6+O(z^8)$. The coefficient of $z$ in $1-V$ is
$ht_1-nu_1-mu_2=-20\bmod139$, nonzero. The degree drops exactly
one to **127,491,054**, with leading coefficient 6. This is why
the order and $\deg D$ alone cannot certify the degree. The code
reports an inconclusive result if more precision would be needed.

[Tests](240_code/test_degrees.py) check the order again on the
second point, bound competing terms by the largest possible index,
and check the cost of membership and order verification.
They compare the [small polynomials](#bounded-polynomial-checks)
with the leading coefficients for six indices and reproduce the CSV.
They compute the
first two coefficients at large indices via the [Ward recurrence][ward]
starting from direct small theta sums. This checks the cancellation
without relying on the large-index theta shift. The degree calculation
uses three net terms per nonempty query and no arrays indexed by
the degree, the group order or the Cartesian product of digits.

## The relation lattice and the Gaussian lattice

For the application to notes 83, 229 and 230 see
[One additional observation fixes the affine scale](#one-additional-observation-fixes-the-affine-scale).

The [shell review](239_cm-shells.md) left a misleading comparison.
For points generating a group of order $q$, the relation lattice has
index $q$. The Gaussian appendix uses a rational lattice of covolume
one. **There is no change of basis between these two lattices in the
manuscript.** What passes between the stages is a sum. Its summands,
variables and coefficient rings change several times.

I use $q$ for the point group order, following our notes. The
manuscript uses $q$ for field size. Below $s$ is the dimension at
one Gaussian call, not the number of supplied curve points.

## Follow one quantity through the source

For $\Phi(v)=\sum_i[v_i]P_i$ the first isomorphism theorem gives
$\mathbb Z^m/\ker\Phi\simeq\langle P_i\rangle$. If the image has
order $q$, the kernel has full rank $m$ and index $q$. Membership
is a point calculation. Knowing this index gives no basis.

| Stage | What is carried forward |
|---|---|
| [Net identity][nets] | Under the stated hypotheses $\Omega(v)\ne0$ precisely on $\ker\Phi$. The example gives different weights at indices 0 and 9 representing the same point. Even knowing the support would not specify the sum. |
| [Sphere and change of variables][search] | The query restricts indices to an affine family on a digit sphere. Changing net columns introduces a multiplicative factor with quadratic exponents. There is no basis for $\ker\Phi$ in this expression. |
| [Branch interpolation][tate] | The input ordinates occur explicitly in the outer multipliers $W_\epsilon$. The branch values alone do not specify their weighted combination. |
| [Local evaluation][node] and [auxiliary arithmetic][arithmetic] | The node receives evaluated bases, exponent polynomials, signed restrictions and tables. The power table on line 22 is over an auxiliary prime field. Its indices refer to the evaluated bases in that field. |
| [Fourier inversion][fourier] | The shell tables give outer Fourier coefficients and quadratic phases. The periods here belong to auxiliary congruences. The remaining interval restrictions are handled [separately][windows]. |
| [Gaussian appendix][gaussian] | A call with a quadratic phase leads to products of child sums. Poisson summation in one set of variables gives an explicit rank-$2s$ lattice, a metric, translation, frequency and a scalar prefactor. |

An equality for an aggregate does not identify individual lattice
vectors between stages. In particular the nearest vectors in the
appendix are defined by the auxiliary metric and translate. Their
number is not the number of solutions on the original sphere.

## What the determinant misses

In [the block formula][blocks] write

$$F=\begin{pmatrix}I&0\\-D^t&I\end{pmatrix},\quad
G=\begin{pmatrix}B&0\\0&B^{-1}\end{pmatrix},\quad
H=F^t G F,\quad J=\begin{pmatrix}0&I\\-I&0\end{pmatrix}.$$

Here $B$ is a symmetric positive definite matrix, unrelated to the
digit radix. $D$ is symmetric because it is four times the symmetric
quadratic coefficient matrix. The triangular form alone gives
$\det F=1$. The two metric blocks give $\det G=1$.

There is a stronger check suggested by the alternating form in
[note 27](27_symplectic-navigator.md). Direct block multiplication gives

$$ F^t J F=J,\qquad GJG=J,\qquad HJH=J. $$

Thus $H^{-1}=J^t H J$. If $Hv=\lambda v$ then $H(Jv)=\lambda^{-1}Jv$.
The eigenvalues occur in reciprocal pairs. The identity detects a
nonsymmetric shear that the determinant test misses. This is a
symmetry of the auxiliary geometry. It gives no identification with
elliptic torsion. In particular the quarter-turn exchanges the metric
with its inverse and need not preserve lengths in the original metric.

### The actual finite index for the rational shear

Compare $L=F\mathbb Z^{2s}$ to the integer grid $Z=\mathbb Z^{2s}$
in these coordinates. Neither need contain the other. For $mD^t=A$
integral, let $I=L\cap Z$. Then

$$[L:I]=[Z:I]=|\operatorname{im}(A\bmod m)|\le m^s.$$

Indeed a lattice point $(u,v-D^tu)$ is integral exactly when
$Au=0\bmod m$. The fractional part of the lower block realizes
the image up to sign and scaling by $1/m$. The same congruence
on the upper block decides membership of an integer point in $L$.
This proves both equalities, including for composite $m$.

For $s=1$ and a reduced fraction $D=a/m$, both indices equal $m$.
They can be arbitrarily large at fixed covolume one. Their meaning
depends on the reference grid. Nothing in this identity equates $m$
with the order of a point. Likewise, the denominator used to separate
[squared distances][distances] includes the metric and translates,
so it is a different quantity again.

## Two different losses of phase

**Fixing the entire lattice and metric still leaves the frequency.**
Take $F=G=I_2$, $c=(1/2,0)$ and write $e(t)=\exp(2\pi i t)$.
Compare

$$T(\xi)=\sum_{x\in\mathbb Z^2+c} e^{-\pi\|x\|^2}e(\xi^t x).$$

At $\xi=0$ every term is positive. At $\xi=(1/2,0)$ reflecting
$x_1$ to $-x_1$ pairs equal Gaussian factors with opposite phases.
Every shell cancels exactly, so $T(\xi)=0$. This is an example for
the appendix's sum, without any claim that these calls arise from
particular curves. Even a complete list of distances and multiplicities
would give identical input in the two cases.

**A second Gram matrix appears in the recursion.** It is
$K_{\epsilon\eta}=A_\epsilon\overline{A_\eta}$ for complex child
sums, quite distinct from $H$. Multiplying every child by the same
unit complex number leaves $K$ unchanged. This is the ambiguity in
[notes 82](82_oriented-metrics.md) and [83](83_following-the-chord.md#parallel-chords-with-identical-joint-gram-data)
in another setting. In fact adding a constant $\theta$ to the phase
polynomial multiplies every child by $e(\theta)$ and the parent by
the same factor. All the child products remain identical.

The [single recursive call][pivot] supplies that missing phase.
In exact arithmetic, for any nonzero pivot $A_*$,

$$ \sum_\epsilon A_\epsilon=
   \frac{\sum_\epsilon K_{\epsilon *}}{\overline{A_*}}. $$

The manuscript separately handles near-zero diagonals and rounding.
The common phase ambiguity explains why the products alone are
insufficient. It is not a proof that this particular recursion is optimal.

## What changes in the earlier interpretation?

* [Note 193](193_clock-hulls.md) distinguishes a reduced period basis
  from the supplied visit. The [LLL step][lll] here reduces a basis
  in a specified metric. Even the shift and frequency are separate
  inputs to the sum.
* [Note 51](51_three-transforms-and-the-leftover-frequency.md#the-unifying-principle)
  needs a qualification. A character of order coprime to a prime
  $\ell$ restricts trivially to $\mu_\ell$. Conversely a faithful
  restriction separates elements, but evaluating it need not output
  their integer exponents. The identity character on complex
  $\mu_\ell$ already separates every element. Also, the manuscript
  transforms auxiliary tables, not just functions on the point orbit.
  The earlier observation about characters cannot rule out such sums.
* [Note 239](239_cm-shells.md) checks rotational invariance of some
  counts. To claim equality of two full sums by a bijection one must
  also account for the translated domain, restrictions, phases and
  outer factors. The reflection above preserves lengths but reverses
  the sign of every term.

The concrete improvement is a stronger check on the block formula
and a way to reject proposed identifications of sums from geometry
alone. These do not establish a reduction in the leading time constant.

## One additional observation fixes the affine scale

Let $H(P)$ now denote the four point readings of
[note 82](82_oriented-metrics.md#two-more-readings-recover-the-gram-matrix).
For $P=(x,y)$, the readings give $t(P)=y/x$ by reducing the
cross term $\bar u v/N(u)$ in the coordinate field. This uses
the curve's specified choice of cube root in the evaluation map.
The tangent slope and the normalized tangent of
[note 112](112_paired-domains.md#what-can-be-measured-on-the-point)
are different readings.

**Result.** On $E:y^2=x^3+b$ in characteristic greater than three,
with $b\ne0$ and odd full group order, the two readings

$$t=t(P),\qquad t_2=t(2P)$$

determine $P$ by field arithmetic whenever both are defined and
nonzero. A nonidentity point in a prime-order group of order greater
than three automatically satisfies these conditions. An affine point
with $x=0$ has order three and one with $y=0$ has order two.
Keep the identity as a separate flag.

This is a depth-one observation. An observer with the affine point
can record the second slope while doubling, or a stream of profiles
can supply it at the following tick. A decoder given only $H(P)$
cannot generate the second slope in general. The two rows in the
next table prove that. No scalar, discrete-log index, companion,
pairing or cubic root search enters the decoder.

### Notes 83 and 229 on the original collision

On $y^2=x^3+3$ over $\mathbb F_{79}$ the two rows of
[note 83](83_following-the-chord.md#parallel-chords-with-identical-joint-gram-data)
have identical joint Gram data. Their pivot ratio $x_Q/x_P$ is 55.

| $P$ | $Q$ | $t(P)$ | $t(2P)$ | $t(Q)$ | $t(2Q)$ | $P+Q$ |
|---|---|---:|---:|---:|---:|---|
| (22,12) | (25,67) | 58 | 46 | 9 | 48 | (17,27) |
| (47,40) | (57,39) | 58 | 75 | 9 | 13 | (39,54) |

Supply just $t(2P)$ in addition to the aligned record. Recover
$P$ below, then set $x_Q=55x_P$ and $y_Q=t(Q)x_Q$. Now the
ordinary chord operation has both signed endpoints. The same argument
applies to any aligned list of nonzero abscissae with ratios
$r_j=x_j/x_P$. One resolved endpoint fixes all entries via
$(r_jx_P,t_jr_jx_P)$. Independent profiles without cross ratios
require separate anchors for unrelated ambiguities.

The $Q$ column is precisely the collision of
[note 229](229_four-readings.md#a-collision-from-the-worked-rectangle).
At the orientation $\beta=55$, both profiles are $(30,14,55,39)$.
The two observed doubled slopes, 48 and 13, distinguish the same
pair as the published traces 35 and 20. This gives an alternative
when the observer has a doubling history. A bare pairing value
still supplies neither profile.

### Direct elimination

Write $2P=(X,Y)$ and introduce $c=t/3$, $m=t_2/c$ and $r=X/x$.
The tangent slope is $3x^2/(2y)=x/(2c)$. From
$X=(x/(2c))^2-2x$ and $Y=(x/(2c))(x-X)-y$ we get

$$ x=4c^2(r+2),\qquad 2r^2+(2+m)r-1=0. $$

Substitution in $b=x^2(t^2-x)$ and reduction by that quadratic give

$$\frac{b}{8c^6}=2(r+2)^2(1-4r)
   =(2m-3)\big(1-(m-2)r\big).$$

Thus compute

$$\boxed{r=\frac{1-b/(8c^6(2m-3))}{m-2},\qquad
  x=4c^2(r+2),\qquad y=tx.}$$

Here $2m-3=0$ would force $b=0$. The other exceptional case
$m=2$ forces $b=8c^6$, so $(-2c^2,0)$ is rational two-torsion.
This explains why the **full** group order matters. The formula
also works in even-order models when its denominators are nonzero.
For a failing example, on $y^2=x^3+8$ over $\mathbb F_{139}$,
$(25,75)$ and $(122,88)$ both give $(t,t_2)=(3,2)$. This is a
collision of the two slopes only. Their full first profiles differ.

### Note 230 and the cost of an anchor

For a primitive collision, [note 230](230_profile-scale.md) proves
that the common multiplier $a$ has order six in the relevant prime
subgroup setting. Thus $(ax)^3=-x^3$. The one bit

$$ \mathbf 1\{[x^3]_p>p/2\} $$

separates the two members, where brackets denote the least nonnegative
residue. On the known exceptional locus $x^6=-3b^2$, a choice between
the two square roots for $s=x^3$ fixes the point by
$x=t^2s/(s+b)$ and $y=tx$. This bit is a tie-breaker under the
locus promise. It does not identify whether an arbitrary profile is
exceptional. The two-slope inverse needs no primitivity test.

There is also a separation result for the primitive pairs of note 230
when only the **subgroup** has odd prime order greater than three.
Suppose a pair has the same doubled slope. Since its first slope
already agrees, the only remaining possibility is $m=2$. The
quadratic for $r$ then gives

$$ x^2-8c^2x-8c^4=0. $$

Two distinct abscissae $x,x'$ must be its two roots, whence
$(x+x')^2/(xx')=-8$. But $x'=ax$ with $a$ of order six gives
$(1+a)^2/a=3$. Equality forces characteristic 11, which has no
primitive cube root in its prime field. Thus on our split prime
fields the extra slope separates every such pair. This is a
separation proof. At $m=2$ the displayed rational inverse remains
singular, even when a supplied pair can be distinguished.

### What the checks cover

[Routine checks](240_code/test_affine_phase.py) use the supplied
points and recorded collision witnesses. The separate, opt-in
[profile census](240_code/affine_census.py) generates all
nonzero curve constants over split eight-bit primes and retains every
prime-order model of order greater than three. It computes the four
readings from minimum-norm lifts and measures the next profile by
ordinary affine doubling. Only the validation harness enumerates
points. The function $\,\mathrm{recover}(p,b,t,t_2)$ uses field
operations alone.

| Test | Result |
|---|---:|
| Models / affine points | 325 / 64,704 |
| Successful two-slope inversions | 64,704 |
| Shared profiles / points in them | 666 / 1,332 |
| Shared profiles on the unit locus / unresolved by the bit | 606 / 0 |
| Shared profiles off that locus / unresolved by the bit | 60 / 30 |
| Note 83 aligned records giving two distinct sums, before / after the extra reading | 30 / 0 |

The chord test checks all $96^2$ ordered pairs for both choices of
cube root on the note 83 fixture. The eight-bit sweep includes
isomorphic models because the choice of coordinates affects the
profile. No large pairing computations were repeated.

This is the part of the manuscript's argument that carries over.
Relative data propagate one supplied anchor to the whole aligned
record. The manuscript computes an anchor recursively on a smaller
numerical problem. Here the anchor comes from another observation
on the same curve. The inverse recovers an affine point and carries
no claim about its scalar address, transfer correction or the
manuscript's time constant.

## Scope of the remaining checks

### Historical results

On the original fixture the old calculation returned 97 at $S=0$
and 42 at $S=1$ for energy five. The former used an order-length
loop. The latter used a dense spectrum or point matching. These
experiments established that the constant term alone was
insufficient. Their implementations have been removed. Neither
value is an input or expected answer for the current calculation.

### Cost of expanding the entire product

The desired quantity is $G(1)/D(1)^{e_0}$. Reaching it requires the
higher coefficients, including the signed quotient expansion and the
interpolation and lifting stages. The scale of a literal expansion is
worth recording. With two input columns, $J\le8$ gives $|i|\le14$
by Cauchy–Schwarz. For the ungrouped single link take $H_C=15$,
$H_W=163\cdot15+2$ and $h_0=h_1=1$. The [sufficient bound][cutoff]
then gives

$$e_0=H_W^2+(H_C+2)^2 M^2=13\,666\,250,\qquad
128\cdot2^2(e_0+1)=6\,997\,120\,512.$$

This is a sufficient precision budget for this expression alone.
See the [degree certificate](#a-certificate-from-infinity) for
the actual highest power.

### Bounded polynomial checks

[deformation.py](240_code/deformation.py) uses the [coordinate
change][nodal] with the formal parameter $t$. It solves for
$S(t)=-t+O(t^2)$, the coordinate change and the two Tate parameters.
For each of the four choices of ordinate branches it evaluates the
theta formula for nine net values

$$W_{(i,0)},\quad 1\le i\le4,\qquad
  W_{(j,-1)},\quad -2\le j\le2.$$

Each value is projected separately to the original ordinates. All
calculations up to this point take place over the finite field. The
projection in Section 5 is **linear** before specialization. Only
at $S=1$ can we multiply the recovered values as ordinary field
elements. Multiplying projected series at $S=0$ would give a different
calculation.

For these nine values a common clearing polynomial is

$$D_* = E_1^6(x_2-x_1)^2,\qquad
E_1=((1-S)x_1)^2+4(x_1^3+S+(b-1)S^2).$$

In the [confluent determinant][confluent] the largest first cluster
has multiplicity four. Clearing row $h$ by $E_1^h$ suffices because
the formal ordinate coefficient has denominator dividing
$(2Y_1+(1-S)x_1)^{2h-1}$ for $h\ge1$. Thus the total exponent is
at most $0+1+2+3=6$. The second cluster has multiplicity at most one.
The cross denominator has exponent at most two.

Use Weierstrass weights $2,3,j$ on $x,y,a_j$. In the determinant
the pole orders sum to $m(m+1)/2-1$ for $m$ rows. Extracting a
coefficient of order $h$ lowers weight by $2h$ and the confluence
factor restores $3h$. Subtracting the cross denominator's weight
gives $D_v-1$ in the notation of Section 3, at most 15 for the
nine seeds. The clearing factor adds $6\cdot6+2\cdot2=40$.
Reducing the ordinates by the family equation preserves the bound.
The degree in $S$ of each substituted input is at most its weight,
so the cleared degree is at most 55.

Triangular substitution converts the first 61 coefficients in $t$
back to coefficients in $S$. Degrees 56 through 60 are checked for
zero. Evaluating each polynomial at one and dividing by
$D_*(1)$ gives nine seed values. [The tests](240_code/test_degrees.py)
check them against the division polynomials and the two-point
tangent formulas for the first family on each of the ten models.
The four branch combinations, nine seeds and 61 coefficients
per series are fixed independently of the group order. These
checks do not evaluate the product for a variable digit index.

### Gaussian identities

[gaussian.py](240_code/gaussian.py) implements the centered
one-dimensional recursion independently of any curve or point.
The [Gram column][pivot] is computed by [Poisson summation][blocks]
and [normalized doubling][distances] with exact rational distances.
Only the even child recurses. In this centered specialization with
real coefficient $a\ge1/3$, the even magnitude is at least
$1-2\sum_{j\ge1}e^{-4\pi a j^2}>0.96$ and the odd magnitude is at
most $2\sum_{j\ge0}e^{-\pi a(2j+1)^2}<0.71$. This establishes the
pivot for this test. The rank-two closest points use the two
bracketing integers in each direction, with ties retained.

[The tests](240_code/test_gaussian.py) use half-period shifts,
Poisson reciprocity and cancellation of tied minima. They check
floating-point identities on a few inputs. They supply no precision
guarantee for an aggregate or a general translated lattice.

## Independent checks

Run all routine tests from the repository root.

~~~sh
python3 -BS -m unittest discover -s notes/240_code
~~~

The profile census described [above](#what-the-checks-cover)
remains a separate historical experiment. Neither the audit nor
the tests import it. No test invokes code from the preprint.

[nets]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L108-L142
[confluent]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L28-L59
[ward]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L61-L83
[spheres]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L39-L72
[search]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L81-L109
[tate]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L28-L42
[cutoff]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L21-L34
[nodal]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L81-L104
[node]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L37-L61
[arithmetic]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L5-L32
[primes16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L14-L20
[crt16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L73-L80
[phase16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L22-L32
[damping16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L34-L64
[precision16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L72-L83
[frequencies16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L85-L95
[reuse16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L64-L71
[fourier]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L50-L91
[windows]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L1-L16
[shortbox16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L18-L55
[paths16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L57-L72
[scales16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L74-L95
[epsilon16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L95-L112
[halfgrid16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L114-L133
[recip16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L135-L156
[boxend16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L157-L167
[finish16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L169-L173
[gaussian]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L1-L28
[blocks]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L116-L139
[distances]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L40-L44
[pivot]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L99-L114
[lll]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L48-L67
[scales]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/introduction.tex#L9-L34
[parameters]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L27-L40
[space]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L141-L154
[localcost]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L69-L100
[regular16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L103-L119
[cone]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L121-L137
[weights16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L5-L66
[slopes16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L72-L104
[finite16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L106-L135
[lifts16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L5-L26
[positive16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L38-L43
[pair16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L63-L64
[basis]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L27-L36
[nodes]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L45-L59

[oldguide]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/build/introduction.tex#L74-L82
[oldnotes]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/notes/residue-space.md#L191-L204
[oldtranspose]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/build/storage.tex#L89-L108
[oldresidue]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/build/storage.tex#L26-L37
[oldnodes]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/build/arithmetic.tex#L18
[oldcost]: ../stuff/kzoacn-math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/build/cost.tex#L4-L26
[versions]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/introduction.tex#L73-L74
[schedule]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L9-L18
[late]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L51-L64
[arrays]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L22-L33
[smallorder]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L61-L68
[guide16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/proof-guide.md#L26-L33
[short16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L73-L83
[normal16]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L100-L109
