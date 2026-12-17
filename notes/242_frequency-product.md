# How far can the frequency product in Section 8.2 be reduced?

[Note 241, the cost of each power of $Y$](241_cm-interpolation.md#11-which-powers-of-y-are-hidden) · [Manuscript][filter] · [Planner](242_code/frequencies.py) · [Counts](242_code/frequencies.csv)

**One period of length $m_i+1$ suffices for each table.** The
[December 16 manuscript][filter] uses $8h(m_i+1)$. Removing that
padding changes the best level count from one to three on all ten
mixed CM models in note 241. Dropping trailing zero weights helps
further. For the original digits the bound remains $D_*Y^4$ per
node, with $D_*=2^{O(\sqrt n)}$. [Section 6](#6-can-we-actually-reach-y3)
reduces the product to $D_*Y^2$ by splitting long angles. Extra
intervals leave the conditional worst-case constant at $\sqrt6$.

## 1. Count the number of wraps

Keep the [Section 8.1 reductions][crt] in their original order. At
an auxiliary evaluation the cleared shell weights are reduced first
modulo $M_0$ and then modulo the auxiliary prime $\ell$. Expand
the separate power table $f$ of period $\ell-1$ first. For one of
those frequencies the target has the form

$$
\sum_z I(z)e^{-\pi G_0(z)}e(Q(z))
\prod_{i=1}^h a_i(J_i(z)),\qquad e(x)=\exp(2\pi\mathrm i x).
$$

Here $|I|\le1$ includes the affine tests. Each $J_i$ is
nonnegative on real space and integer-valued on the lattice.
The tables are zero beyond their indicated ends. There is one
scalar sphere, one common top ball and one shell per active level.
The number $h$ counts **tables**. Write $w_j$ for the number of
active coordinates sharing level $j$.

Choose $L_i$ one greater than the last index we need to keep.
Initially take $L_i=m_i+1$. An identically zero table kills the
sum. For $h=0$ skip the entire filter. As in the manuscript assume

$$
 V=\sum_i J_i/L_i,\qquad
 |a_i(j)|\le A_*,\qquad
 \sum_z e^{-\pi(G_0(z)+V(z)/2)}\le B_*,\qquad A_*,B_*\ge1,
$$

with positive definite quadratic part in $G_0+V/2$. Set
$b=\lceil\log_2 B_*\rceil$, $a=\lceil\log_2 A_*\rceil$ and

$$
 P_f=\max\{h+1,\ P_0+b+ha+12\}.
$$

For $A_*=\ell$ and $P_0=8+2\lceil\log_2\ell\rceil$ this is
exactly the manuscript's damping parameter. The maximum covers
the more general signed-weight estimate when $A_*=1$.

The replacement on axis $i$ is

$$
 e^{-\pi P_f J_i/L_i}
 \sum_{j=0}^{L_i-1}a_i(j)e^{\pi P_f j/L_i}
                  [J_i\equiv j\bmod L_i].
$$

At a fixed lattice point write $J_i=j_i+k_iL_i$ by Euclidean
division. The value is exactly $a_i(j_i)e^{-\pi P_f k_i}$.
A coordinate in range has $k_i=0$, even if it is at the last
entry. Let $k=\sum_i k_i$. Whenever there is an unwanted copy,

$$
 k\ge1,\qquad V=k+\sum_i j_i/L_i<k+h.
$$

This is the useful correlation. The proof in the manuscript
allows every compensating exponential to reach its maximum and
then uses the long period to force $V\ge8h$. Keeping the
remainders until after cancellation gives, on all unwanted terms,

$$
 \begin{aligned}
 e^{-\pi G_0} e^{-\pi P_f k}
 &=e^{-\pi(G_0+V/2)} e^{-\pi(P_fk-V/2)} ,\\
 P_fk-V/2 &\ge (P_f-1/2)k-h/2
             \ge P_f-(h+1)/2 .
 \end{aligned}
$$

Therefore the **whole infinite alias error** is bounded by

$$
 B_* A_*^h e^{-\pi(P_f-(h+1)/2)}
 \le 2^{b+ha-4P_f+2(h+1)}
 < 2^{-P_0-5}.
$$

Here $e^\pi>16$ and $P_f\ge h+1$. This uses the same mass
estimate once. It needs no count of the lattice points, no
independence of the $J_i$ and no cancellation between phases.

## 2. Precision and actual periods

The coefficient and the resulting quadratic phase are

$$
 c_i(u)=\frac{1}{L_i}\sum_{j=0}^{L_i-1}
 a_i(j)e^{\pi P_f j/L_i} e(-uj/L_i),\qquad
 Q_{\boldsymbol u}=Q+\sum_i u_iJ_i/L_i.
$$

With $0\le u_i<L_i$, the inner Gaussian exponent is
$G_0+P_fV$. Finite Fourier inversion gives the replacement in
section 1. Its only analytic error before numerical evaluation
is the alias bound. For example, a table ending at index five
uses period six. Energy eleven copies entry five with factor
$e^{-\pi P_f}$. If the other axes are in range, none contributes
any exponential amplification to that term.

Each axis has $\sum_u|c_i(u)|\le L_i A_*2^{5P_f}$. Thus the
[remaining rounding argument][round] can use

$$
 N_f=\prod_i L_i,\qquad W_f=N_f A_*^h2^{5hP_f},\qquad
 \eta=\frac{2^{-P_0-8}}{N_f(1+B_*)(1+W_f)},\qquad
 \theta=\frac{\eta}{4hW_f}.
$$

Indeed the product error from the table coefficients is at most
$W_f((1+\theta)^h-1)\le\eta/2$. Each inner sum has mass at most
$B_*$. The resulting error is at most
$N_f\eta(B_*+W_f+1)\le2^{-P_0-8}$ per outer frequency, in
addition to the alias error. The $\ell^2$ bound for recombining
the separate $f$ transform is unchanged. Forming one coefficient
still costs a scan of its table. The signed phases, intervals,
auxiliary primes and subsequent Gaussian algorithm are unchanged.

For the mixed groups, $G_0=0$ and the blocks have respective
dimensions $s_i$ equal to the scalar width, the number of top
coordinates and $2w_j$ for each level. Before the parity
substitution each block is a sum of squares. The substitution
parametrizes a subset of those independent integer tuples
injectively. Dropping the parity condition only increases the
mass, giving the convenient bound

$$
 B_*=\prod_i(1+\lceil\sqrt{2L_i}\rceil)^{s_i}.
$$

This follows by bounding each one-dimensional Gaussian by its
peak plus its integral. Shortening a table increases $V$, so an
old valid mass bound is safe as well. All these precision requests
have polynomial bit length in the original regime, including
the number of bits requested for rounding.

[The filter code](242_code/damping.py) computes integer precision
budgets and yields rational arguments for one requested Fourier
coefficient. The [tests](242_code/test_frequencies.py) sum roots
of unity exactly by grouping equal exponential arguments. They
exercise the first and later wraps, signed weights, holes and
cleared shell tables. They do not evaluate the large Gaussian sums.

## 3. Separate two savings on the same groups

Use exactly the mixed plan and sphere of [note 241][frontier].
For group $j$ with top bound $V_{*,j}$ and sphere energy $J$,
set $H_w=\lfloor w(4B)^2/12\rfloor$. Let $t_w$ be the last
nonzero index of the default rational pivot solution in
[the Section 6 solver][tables]. Compare

| Rule | Period product per separated sum |
|---|---|
| Manuscript | $(8h)^h (J+1)(V_{*,j}+1)\prod_i(H_{w_i}+1)$ |
| Remove padding | $(J+1)(V_{*,j}+1)\prod_i(H_{w_i}+1)$ |
| Also trim the shell tails | $(J+1)(V_{*,j}+1)\prod_i(t_{w_i}+1)$ |

The trailing zeros vanish over the integers before either modular
reduction. Keep the same denominator, the same shifts, the same
top ball and **the same interpolation nodes**. This isolates
frequency work. The optional denominator changes from note 241
can activate later entries and require recomputing $t_w$.
A further zero after modular reduction is safe to exploit at
that auxiliary point. We do not count such savings here.

For the first model, $p=139,b_E=2$, take $g=3$ and the reflected
group of the first link. The six level widths are
$(5,5,5,1,1,1)$. The manuscript shell lengths are $1927$ and
$386$. The [last nonzero indices][minimum] are $64$ and $5$, so
the shortened lengths are $65$ and $6$. With $J=5$ and
$V_*=5384$, this gives

$$
\begin{aligned}
 F_{\rm paper}&=64^8 F_{\rm unpadded},\\
 F_{\rm unpadded}&=6\cdot5385(1927\cdot386)^3
 =13\,296\,704\,460\,261\,148\,892\,880,\\
 F_{\rm trimmed}&=6\cdot5385(65\cdot6)^3
 =1\,916\,596\,890\,000 .
\end{aligned}
$$

### The optimum moves

Sum $2^{s_{\rm col}}N_j\,2^{u_j}F_j$ over groups and models,
where $u_j$ counts the quotient differences with two sides.
These are **planned frequency tuples** before the auxiliary
primes, auxiliary evaluation points, outer $f$ transform and
Section 9 work. The three columns use identical group multiplicities.

| Levels $g$ | Manuscript | Remove padding | Also trim |
|---:|---:|---:|---:|
| 1 | $3.5991\cdot10^{55}$ | $3.4336\cdot10^{49}$ | $1.8418\cdot10^{46}$ |
| 2 | $5.6611\cdot10^{55}$ | $4.6303\cdot10^{45}$ | $1.3094\cdot10^{39}$ |
| 3 | $3.8252\cdot10^{56}$ | $1.3601\cdot10^{42}$ | $2.0896\cdot10^{32}$ |
| 4 | $3.9593\cdot10^{67}$ | $3.6931\cdot10^{48}$ | $3.1459\cdot10^{35}$ |
| 5 | $7.0338\cdot10^{80}$ | $1.1494\cdot10^{57}$ | $5.0220\cdot10^{40}$ |
| 6 | $1.6905\cdot10^{94}$ | $3.4625\cdot10^{65}$ | $7.7963\cdot10^{45}$ |

Each of the ten models separately minimizes the first column
at one level and the other two at three. At fixed $g=3$ the two
savings are factors of $2.8125\cdot10^{14}$ and
$6.5089\cdot10^9$ respectively. Comparing each rule at its
own optimum gives a factor of $1.7224\cdot10^{23}$ from the
first to the last. The resulting count still exceeds $10^{32}$.
These ratios describe a loop count. They do not measure a speedup.

The mechanism behind the reversal is visible in the example.
Increasing $g$ reduces the top bound until $K\ge4Y^2$ dominates.
The padding charges even the scalar and top periods more whenever
another level is added. Removing it lets the falling top bound
and node count dominate through $g=3$. The minimum required
extension degree there remains seven or eight across the models.

### Why stop after six levels?

The old stopping test used the padded periods. For the new test,
once $Y>\max(|a|,|b|)$ both CM coefficients and every individual
endpoint fit at place zero. The steps, columns and rank stabilize.
Take one link with a quotient and choose its reflected group.
It has $w$ coordinates active for $g$ layers and just one of them
active for another $g$. Its trimmed shell product is
$[(t_w+1)(t_1+1)]^g$.

The required ranges $5\lceil\sqrt K\rceil$ and $4K$ divided by
$Y$ and $Y^2$ imply $V_*\ge T=10^2+16^2$. The quotient index
has a nonzero column, so the reflected angle supplies at least one
shifted pair. Since $C^2\ge\max(T,H_w)$, this one group already
costs at least

$$
 2^{s_{\rm col}}\big[1+12Y^2(1+\max(T,H_w))\big]
 (J+1)(T+1)[(t_w+1)(t_1+1)]^g.
$$

This increases with $g$. The CSV column `next_floor` applies
this bound to the next level count, with zero for a path that
has yet to stabilize. At $g=7$ it exceeds both reduced minima
on each model. For the original rule multiply the bound by
$(8h)^h$ with $h=2g+2$ for that group. This also excludes any
later improvement. The planner visits groups and finite-difference
probes only. It never loops over nodes, frequency tuples or
candidate scalars.

## 4. Can a few joint phases replace the product?

There is a sharp obstruction for a **pointwise filter on independent
energy arguments**. It applies even if the frequencies on different
axes are chosen together, with arbitrary complex coefficients.
For this argument trim the actual tables to their last nonzero
entries. Write $m_i=L_i-1$ and $D=\prod_i L_i$. Ask for

$$
 F(x)=\prod_i a_i(x_i)\ \simeq\
 \sum_{r=1}^R c_r\prod_i \lambda_{ri}^{x_i}
 \quad (0\le x_i\le 2m_i),
$$

with the target zero outside its support. This includes linear
combinations of damped Fourier phases in the energies. Index
a matrix by $u,v\in\prod_i[0,m_i]_{\mathbb Z}$ in lexicographic
order. Form $H_{u,v}=F(u+v)$. Reverse the columns, so its entries
become $F(u+m-v)$. For $u>v$ the first differing coordinate
exceeds its cutoff. The diagonal is the constant
$c=\prod_i a_i(m_i)\ne0$. Thus $|\det H|=|c|^D$.
Each exponential contributes a rank-one matrix by separation
of $u$ and $v$.

* Exact agreement on this finite box needs at least $D$ terms.
  The damped filter achieves arbitrary accuracy with $D$ terms.
  Its aliases prevent exact agreement beyond the support.
* For fixed tables, arbitrarily accurate approximation with
  fewer terms is impossible by continuity of the determinant.
  This includes a sphere table whose only nonzero entry is its last.
* For **fixed precision**, suppose the entrywise error is at most
  $\epsilon>0$ and $M=\max |F|$. The approximating matrix has
  a kernel of dimension at least $D-R$ if $R<D$. In an orthonormal
  basis starting with that kernel, the corresponding columns of
  $H$ have norm at most $D\epsilon$, and the remaining columns
  have norm at most $DM$. Bounding the determinant by the product
  of column norms gives
  $|c|^D\le(D\epsilon)^{D-R}(DM)^R$.
  For $0<\epsilon<M$ this implies

$$
 \frac RD\ \ge\ 1-
 \frac{\log_2(DM/|c|)}{\log_2(M/\epsilon)}.
$$

The numerical bound can be vacuous. In particular it is not a
lower bound for the entire summation algorithm. The actual
$J_i(z)$ may miss some of the box, a phase quadratic in $z$
need not be linear in the energies, and controlling a final sum
can be easier than uniform approximation. The determinant test
pinpoints why simply counting the nonzero entries of a fixed
table is insufficient.

### Does the energy box occur on the actual lattice?

For some groups we can prove it does, even with the signed
difference still active. Use the [middle slice][slope] at slope
index zero for each of $r\ge2$ quotients. Each has $\nu$ with
zero low levels and $k$ with $2g$. Fix any feasible scalar word,
set all ordinary and quotient $\ell$ angles to zero and take
$\nu=-1$ for every quotient. Set each $k$ top digit to $-s$ with

$$
 s=1+\left\lceil\frac{4K}{B^2Y^2}\right\rceil,\qquad
 U=sY^2+(1+\sqrt{B-1})\lceil\sqrt{2\max_j H_{w_j}}\rceil
                   \frac{Y^2-1}{B-1}.
$$

Assume $r(1+s^2)\le V_*$ and $rU\le K$. For each level $j$,
any energy from $0$ through $2H_{w_j}$ is a sum of four squares.
Put their nonpositive square roots in the two digit pairs of
the first two $k$ coordinates, independently at every level.
All other low digits are zero. There is no reflected parity
substitution. Each angle satisfies $sY^2\le |k|\le U$ and $k<0$.
Consequently

$$
 8K\nu-(2k+1)<0,\qquad 8K\nu-B^2(2k+1)\ge0 .
$$

The signed difference is $-1$ on every quotient. The total
exponent is $\sum |k|\le K$ since $T_{\nu+1}=T_0=0$. Thus the
whole low-energy test box is attained **before** applying the
shell tables. The portion beyond their cutoffs must receive zero
weight. Scalar and top energies stay fixed throughout. For such
a group the rank argument applies to the low-level product alone,
using the last nonzero entries of the actual tables. This rules
out missing energies as a general reason to compress that product
pointwise. It leaves open methods exploiting cancellation in the sum.

For completeness the four-square fact here follows by descent.
Norms of integer quaternions multiply, as follows from conjugation,
so it suffices to represent primes. Two is immediate. For odd
$p$, the two sets $x^2$ and $-1-y^2$ modulo $p$ each have size
$(p+1)/2$ and intersect. Centered lifts give
$1+x^2+y^2=mp$ with $0<m<p$. Minimize such a multiplier over
all four-square representations $N(q)=mp$. If $m$ is even, pair
coordinates of equal parity. Replacing each pair by its half-sum
and half-difference halves the norm. If $m>1$ is odd, center all
coordinates modulo $m$ to get $u$ with $N(u)=mt<m^2$.
Here $t>0$ since $m$ cannot divide every coordinate of $q$.
Then $q\bar u\equiv q\bar q\equiv0\bmod m$ and
$N(q\bar u/m)=pt$, again contradicting minimality. Hence $m=1$.

[The support check](242_code/support.py) verifies both inequalities
on the ten integer plans of note 240 and seven mixed plans using
[note 241's shorter radix][stress]. Each has one such two-quotient
group. The tests also substitute a near-boundary tuple in the
original affine and exponent forms. This check is separate from
the timing proxy in section 3. Its standard mixed plans have at
most one quotient, so this particular four-square argument does
not cover their last levels.

## 5. What would change the leading constant?

With $g=O(\sqrt{\log n})$, the discarded $(8h)^h$ lies inside
$D_*$. The known uniform shell length bound remains
$B^2 n^{O(1)}$, so $2g$ levels still cost $D_*Y^4$.
A necessary condition for a rational shell identity of cutoff
$t_w$ is that each of the $B$ labels of just one coordinate is
attainable. There are at most $(2\lfloor\sqrt{t_w}\rfloor+1)^2$
digit pairs available to that coordinate. Hence

$$
 t_w\ge(\sqrt B-1)^2/4.
$$

For a group with all $2g$ levels this puts the product of the
rational prefix lengths between $Y^2/D_*$ and $Y^4D_*$.
This is a bound on that choice of tables, before reductions.
[Note 241's rank tests][minimum] leave the exponent in this
range unresolved. The ten curves here all use the same radix,
so the depth sweep alone cannot estimate it.

Suppose a new construction uniformly certifies $D_*Y^\gamma$
frequency work with $2\le\gamma\le4$, preserving all other
bounds. In [the CM schedule][clock] the clock would become

$$
 D_*\big(Y^{10}+Y^{2+\gamma}n^{d/2}\big),\qquad
 c_\gamma(\alpha)=
 \max\left(\frac5\alpha,\frac{2+\gamma}{2\alpha}+\frac\alpha2\right),
 \qquad d\sim\alpha\sqrt{n/\log_2 n}.
$$

The local term alone is least at $\alpha^2=2+\gamma$.
The two terms cross at $\alpha^2=8-\gamma$. For $\gamma<3$
the outer computation forces the optimum to that crossing.

| Hypothetical $\gamma$ | Optimal $\alpha$ | Leading constant |
|---:|---:|---:|
| 4, current certificate | $\sqrt6$ | $\sqrt6$ |
| 3 | $\sqrt5$ | $\sqrt5$ |
| 2 | $\sqrt6$ | $5/\sqrt6$ |

A concrete intermediate target is therefore a **product** bound
$D_*Y^3$. It would suffice to save one factor of $B$ on average
over the last $g$ levels of every long group. Those levels contain
only the remaining long quotient angles. There can be as many
as $d$ of them at once, so a width-one identity alone would
not settle the question. A second route is to use the actual
joint support of the quadratic forms to bypass section 4's
independent-energy requirement. Neither improvement is assumed
in the counts or in the $\sqrt6$ bound.

## 6. Can we actually reach $Y^3$?

**For the frequency product alone, yes.** Splitting each sufficiently
long angle at a block boundary and pooling the blocks gives even
$D_*Y^2$. The price is one extra affine interval per split.
For the complete local bound $D_*Y^3 n^{d/2}$ the number of splits
matters. The calculation below gives a criterion for each slope
group and the worst case for this construction.

### 6.1 The unchanged shell problem

Write $L(B,w)=t_w+1$ for the minimum rational prefix length.
For a level profile $w_0,\ldots,w_{m-1}$ the low product is
$\prod_{j<m}L(B,w_j)$. There are two different sufficient conditions
when $m=2g$.

* Keep the $B^2 n^{O(1)}$ allowance through level $g-1$ and prove
  $B n^{O(1)}$ for the remaining levels.
* Prove $B^{3/2} n^{O(1)}$ across all levels. This permits a larger
  tail at the cost of shortening the first levels too.

The worst profile is easy to realize in the planner. With $h_0$
ordinary factors and $r$ quotients all on the first middle slope
$j=0$, the widths are $h_0+2r$ repeated $g$ times and $r$
repeated $g$ times. The $\nu$ coordinates have no low digits.
The reflected choice has the same profile. Concentrating on the
case $r=1$ misses terms with many simultaneous quotients.

There is a useful strengthening of [the parity test][minimum].
Let $t_w=L(B,w)-1$. Then

$$
 t_{u+v}\ge t_u+t_v .
$$

Indeed, minimality gives a rational linear combination of width
$u$ rows with coefficient sum one that vanishes in all columns
below $t_u$. To see this, the column of ones is outside the span
of those earlier columns, so take a separating functional and
normalize it on the ones column. Use the same construction for
width $v$. Multiply the two series. Products of the rows are
width $u+v$ rows, their combination still has coefficient sum one,
and the product vanishes through degree $t_u+t_v-1$. For a zero
cutoff any one row suffices. This argument also propagates a
certified lower bound without knowing either exact cutoff.

Here are tests at $H=\lfloor B^{3/2}\rfloor$.
Full augmented column rank $H+2$ gives an odd minor and thus
$t_w\ge H+1$ over the rationals.

| $B$ | $H$ | Augmented ranks in increasing width | First certified width |
|---:|---:|---|---:|
| 17 | 70 | 5, 15, 30, 42, 54, 66, 72 | 7 |
| 65 | 524 | 17, 141, 406, 526 | 4 |
| 257 | 4,120 | 65, 2,126, 4,122 | 3 |

For example, at $257$ the stronger earlier bound $t_3\ge5141$
implies $t_w\ge5141\lfloor w/3\rfloor$. With three or more
simultaneous first-middle quotients, **both halves** of the
profile already exceed the bare $B^{3/2}$ length per level.
These finite checks exclude a literal cutoff. They do not rule
out a polynomial factor in $n$ or establish an asymptotic exponent.
Nor does the lower bound transfer to a different digit construction.

### 6.2 Split the represented integer before introducing the shells

Take a cap $c$ with $g\le c\le2g$ and put $M=B^c$.
For each [Section 6 coordinate][slope] of depth $m>c$ write

$$
 y=u+Mv,\qquad 0\le u<M,\qquad v=\lfloor y/M\rfloor .
$$

This applies to $w$ in the reflected slice and to $k$ in a middle
slice. A negative input is unambiguous. For example $y=-1$ gives
$(u,v)=(M-1,-1)$. Give $u$ exactly $c$ low levels and $v$ exactly
$m-c$ levels. Start both at level zero and include them in the
**same** shell at every level where both are active. Leave the
ordinary angles, the odd $L$ and all $\nu$ coordinates alone.

The order of these operations is important. The target integers
$(u,v)$ are fixed by Euclidean division before the redundant
digits are introduced. For those fixed targets the manuscript's
digit induction applies unchanged. At a level, sum over all
digit pairs matching the vector of target residues. For any such
choice, the sum over the remaining levels for the updated target
is one, so the current common shell identity gives one too.
The proof never factors a shared weight into separate weights for
$u$ and $v$. Clearing denominators uses the **new** pooled widths.

To see why the interval matters, the two pairs
$(M-1,-1)$ and $(-1,0)$ give exactly the same $y=-1$.
They agree on every old angle, exponent and slope test. Dropping
the interval admits both whenever the top support covers them.
More generally the substitution $(u,v)\mapsto(u+M,v-1)$
preserves the old data. The new interval picks one pair. Cutting
the old digit list in two and pooling its weights without this
check has no such proof.

### 6.3 Check every place where a cost might move

* **Depth and width.** If $r_c$ coordinates exceed the cap, the
  number of low digit pairs is unchanged. There are $r_c$ extra
  top variables. The new width at level $j<c$ is
  $w'_j=w_j+w_{c+j}$, with missing widths zero. It is at most
  $h_0+4h_1$ for $h_1$ quotients. The rank of the elliptic net
  and number of ordinate branches are unchanged.
* **Top ball.** For an old required bound $|y|\le R$ use
  $R_u=M-1$ and $R_v=\lceil R/M\rceil$. With
  $H'=\max H_{w'_j}$ the spill allowance is
  $\lceil(1+\sqrt{B-1})\lceil\sqrt{2H'}\rceil/(B-1)\rceil$.
  Add it to each bound after division by the coordinate's own
  radix power and rounding up. In particular
  $\lceil R_v/B^{m-c}\rceil=\lceil R/B^m\rceil$.
  The new top ball is still $D_*$. Recompute it even on toy cases.
* **Signed support.** Use the original slope inequalities with the
  recombined angle. In the reflected slice the involution negates
  $L$ and leaves $w$ fixed. It can keep both new blocks of $w$
  fixed, preserving all weights, the top ball and the new interval.
  The same unit-node separation and late division apply.
* **Interpolation.** On the enlarged support let $A(j)$ bound a
  represented $j$-level coordinate, using the new shell and top
  bounds. The bound for $y$ is $A(c)+MA(m-c)\le B^mD_*$,
  even before imposing the remainder interval. Thus
  $|\nu k|\le Y^2D_*$. All unit powers still have degree at most
  two in the lattice variables. The Section 7 shifts use the
  recomputed variable bound. There are polynomially many pairs,
  so $N\le Y^2D_*$. The much larger coefficients $M$ enter the
  bases via finite differences. They never become variable
  exponents at a node.
* **Frequencies.** The low product is at most
  $(B^2n^{O(1)})^c=D_*B^{2c}$. The top and sphere each occur
  once. Taking $c=\lfloor3g/2\rfloor$ gives at most $D_*Y^3$,
  while $c=g$ gives $D_*Y^2$. There is no loop over $M$ residues.
  If the old maximum depth is less than $c$, retain that depth.
* **Intervals.** There are $h_1+r_c$ tests in each separated
  term. The extra $u$ tests have length $M$, with
  $\log_2 M=O(X_n)$ like the old intervals. They are applied
  directly as finite intervals, without branching on each
  possible remainder. The [Section 9 scale estimate][windowcost]
  now costs $D_*n^{(h_1+r_c)/2}$.

### 6.4 Which groups meet the complete local target?

For $d\sim\alpha\sqrt{n/\log_2 n}$ the relation
$\log_2 Y=n/(2d)+O(\sqrt n)$ gives the following leading
coefficient in units of $\log_2Y$ for the local work **per node**,

$$
 2c/g+\alpha^2(h_1+r_c)/d .
$$

Compare this with $3+\alpha^2$ for the target. At
$\alpha=\sqrt5$, for a full-depth term $h_1=d$, the criterion is

$$
 2c/g+5r_c/d\le3 .
$$

In particular at $c=g$ we can split up to one fifth of the
quotients. If the original maximum depth is at most $3g/2$,
the unsplit term already qualifies. For a specific profile it
suffices to test $g$ and each original depth above $g$, since
between consecutive depths the count $r_c$ is constant. These
are comparisons of leading coefficients. For an exact integer
comparison of the displayed factors, square
$B^{2c} n^{(h_1+r_c)/2}\le Y^3 n^{d/2}$. The function
`leading_choice` in [blocks.py](242_code/blocks.py) uses this
integer comparison, separately from the finite proxy below.

**Worst case.** With all $d$ quotient angles of depth $2g$,
every cap below $2g$ introduces $d$ extra intervals. In that
family the best split cap is $g$. Including the $Y^2$ node
factor, the local choices are

| Choice | Local bound up to $D_*$ | Leading coefficient in units of $X_n$ |
|---|---|---|
| Unsplit | $Y^6 n^{d/2}$ | $3/\alpha+\alpha/2$ |
| Split at $g$ | $Y^4 n^d$ | $2/\alpha+\alpha$ |

The first expression has minimum $\sqrt6$, the second $\sqrt8$.
Even choosing adaptively between them leaves the worst-case
certificate at $\sqrt6$ after the unchanged outer term is included.
Such depth is relevant even with the mixed CM path. Writing the
prime order as $r_E=a^2-ab+b^2$, one has
$\max(|a|,|b|)\ge\sqrt{r_E/3}$. Since $r_E\asymp p$ and
$\log_2 Y=n/(2d)+O(\sqrt n)$, the highest occupied place is
$(1-o(1))d$ in the prescribed scaling. A link at that place
contains a quotient for every lower place, even for leading
digit one. The slope expansion includes a separate choice of
the first middle slice for every one of those quotients.
Replacing $d$ by $(1-o(1))d$ leaves the leading coefficients
unchanged.
This is a limit of these upper estimates. It gives no lower bound
on the Gaussian algorithm itself.

The remaining obligation is now specific. At cap $g$ and
$\alpha=\sqrt5$, a full-depth group has a spare factor of $Y$
after paying for its original windows. To recover the $\sqrt5$
clock this would have to cover **all** the remainder intervals
together. The standalone interval theorem charges up to
$n^{d/2}=Y^{5+o(1)}$. A proof for these coupled tests or a
different exact carry identity is needed.

### 6.5 Experiment with the same ten models

**Follow-up in [note 243](243_finite-cost.md).** The proxy below
favored 64 splits. After counting the unpruned Section 9 expansion,
all 68 splits require more planned unrestricted Gaussian calls.
Use the ratios below only for the particular stages they measure.

[blocks.py](242_code/blocks.py) compares all possible caps at
$g=3$ on the same sphere as section 3. There are 17 quotient
links and four long slope choices per link. For each of these
68 groups the [CSV](242_code/blocks.csv) records the recomputed
node count $N$, trimmed frequency count $F$, interval count $a$
and exact integer square of the proxy $NF n^{a/2}$. Repeated
branches and signs cancel in each within-group comparison.
The proxy strips out $D_*$ and does not predict finite runtime.

| Slice | Old maximum depth | Range of $F_{\rm old}/F_{c=g}$ | Groups with smaller proxy at $c=g$ |
|---|---:|---:|---:|
| Reflected | 6 | 89.77–107.75 | 17/17 |
| Middle 0 | 6 | 86.98–103.01 | 17/17 |
| Middle 1 | 5 | 19.12–22.44 | 17/17 |
| Middle 2 | 4 | 3.97–4.66 | 13/17 |

For the reflected example in section 3, the widths
$(5,5,5,1,1,1)$ become $(6,6,6)$. The top bound increases
from 5,384 to 6,557, and the number of variables from 43 to 44.
The new product is $6\cdot6558\cdot81^3=20\,911\,140\,468$.
The node budget rises from $1\,413\,161\,763\,811\,076$ to
$1\,749\,378\,794\,265\,389$, and the interval count doubles
from one to two. The example explains why simply dividing the
old count by three width-one periods would overstate the saving.

[The checks](242_code/test_blocks.py) use the original polynomial
forms to compare equal represented angles at negative and positive
block boundaries. They test the two neighboring invalid carries
and verify the split shell lift. The separate two-quotient tests
exercise 40 integer and 28 smaller-radix CM slope groups. These
are algebra and budget checks. The finite comparisons still do
not exercise the asymptotic case of $d$ simultaneous long angles.

## Reproduce

~~~sh
python3 -IBS notes/242_code/frequencies.py --sphere 0 2 5 --levels 6
python3 -IBS notes/242_code/blocks.py --sphere 0 2 5 --levels 3
python3 -IBS notes/241_code/lattices.py 17 7 70
python3 -IBS notes/241_code/lattices.py 65 4 524
python3 -IBS notes/241_code/lattices.py 257 3 4120
python3 -BS -m unittest discover -s notes/242_code
~~~

The first two commands print the [frequency counts](242_code/frequencies.csv)
and [cap comparisons](242_code/blocks.csv). The next three give the parity ranks.
The tests compare every old node and padded frequency count with
[note 241's CSV](241_code/toy_frontier.csv), check the minima and
stopping bounds, and recompute a group plan. The standard-library
code imports the existing 240 and 241 planners unchanged.

[windowcost]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L76-L110
[slope]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L78-L134
[stress]: 241_code/test_sqrt6.py
[filter]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L34-L64
[round]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L66-L94
[crt]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L3-L32
[frontier]: 241_cm-interpolation.md#10-where-does-the-extension-degree-reach-its-minimum
[tables]: 240_code/shells.py
[minimum]: 241_cm-interpolation.md#8-is-the-gaussian-shell-cutoff-linear-in-the-radix
[clock]: 241_cm-interpolation.md#94-follow-the-costs-through-the-manuscript
