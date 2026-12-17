# What did the asymptotic bound hide in the comparison with rho?

[Note 242](242_frequency-product.md) · [Section 9 counts](243_code/windows.py) · [Audit](243_code/audit.py) · [All 136 rows](243_code/audit.csv)

**The finite ranking reverses.** In note 242 the proxy
$NF n^{a/2}$ favored splitting in 64 of 68 groups. Counting the
short-box expansion of [Section 9][windows] gives **more** planned
unrestricted Gaussian sums for the split in every pair. The
smallest ratio of the split lower count to the unsplit upper count
exceeds $2^{62}$. These are counts for a specified unpruned schedule
at one auxiliary evaluation and outer frequency per node. They do
not measure wall time, establish a lower bound for other algorithms,
or locate a crossover with Pollard's rho.

## 1. What the leading constant says

Write $b$ for the bit length of the prime field, $n=b+3$,
$X_n=\sqrt{n\log_2 n}$ and $r$ for the order of the base point.
[The manuscript][clock] absorbs several different factors into
$D_*=2^{O(\sqrt n)}$. For a fixed constant $C$,

$$
 \frac{C\sqrt n}{X_n}=\frac C{\sqrt{\log_2 n}}\longrightarrow0 .
$$

That step is valid for the limiting coefficient. At finite $n$
the corresponding multiplier is $2^{C\sqrt n}$. Even its exponent
has no numerical upper bound from the big-O notation alone.

For comparison, an ideal random walk on classes of size $u$ has
a birthday scale of about $\sqrt{\pi r/(2u)}$ steps. The split
prime-order CM setting admits $u=6$ away from the identity.
[Experimentally the orbit speedup costs work per step][rho].
The paper measures single-tape transitions. Rho's expected group
steps and those worst-case transitions have different units.

A useful sensitivity calculation uses a common bit-cost unit.
Let $R$ be the cost in those units of a rho step, including orbit
handling. For the conditional CM estimate use
$S=Y^{10}+Y^6 n^{d/2}$ and write a candidate cost as $S 2^{C_n\sqrt n}$.
Equality with the idealized walk would require

$$
 C_n=\frac{\tfrac12\log_2(\pi r/(2u))+\log_2 R-\log_2 S}{\sqrt n}.
$$

This is a **budget for the unknown cost**, not an estimate of it.
There is no reason to set $R=1$ in tape transitions. There is also
no reason for $C_n$ to be constant across implementations or sizes.

To isolate just rounding, take the common reference line $b/2$
and [note 241's prescribed CM rule][cm]. The last column is
$(b/2-\log_2 S)/\sqrt n$. No timing calibration is assumed.

| Field bits $b$ | $d$ | $g$ | $\sqrt6 X_n$ | $\log_2 S$ | Remaining coefficient against $b/2$ |
|---:|---:|---:|---:|---:|---:|
| 128 | 10 | 1 | 74.35 | 120.00 | −4.89 |
| 256 | 14 | 1 | 111.62 | 160.01 | −1.99 |
| 384 | 17 | 1 | 141.28 | 200.01 | −0.41 |
| 512 | 18 | 1 | 166.84 | 240.00 | 0.71 |
| 1024 | 24 | 1 | 248.29 | 320.01 | 5.99 |

At 256 bits even the sign of the gap changes just by restoring
the integer parameter rules and the two outer terms. Here
$A=17$, $B=2^{16}+1$, $g=1$ and $Y=B$. The $Y^{10}$ term alone
has logarithm above 160. This is a feature of the displayed upper
estimate. It gives no lower bound on an actual implementation.
The manuscript also allows a bounded-size fallback for unavailable
nodes. The audit never invokes that fallback.

## 2. A check independent of the chosen precision

Use the same ten toy models, center zero, width two, energy five
and $g=3$ as [note 242's split experiment][blocks]. Each pair
has the same branch and slope-side multiplicities. The split
adds one interval $0\le u<Y$ with $Y=4913$. Keep $N$ for the
interpolation count and $F$ for the trimmed Section 8.2 frequency
product. In that comparison $n=11$ and the proxy cost for the
extra interval was $\sqrt{11}$.

First give both plans common valid precision and mass bounds and
use a common valid length for the old half-line test. This can
always be done by taking maxima. For $a$ intervals of lengths $L_i$,
precision $M$ and log mass bound $b_0$, the [scale count][scales] is

$$
 A_0=\min\{2^j:2^{2j}\ge4(M+b_0+a+32)\},\quad
 N_G=\prod_i (1+2\lceil\log_2(2A_0L_i)\rceil).
$$

For nonnegative $M,b_0$ and $a\ge1$, $A_0\ge16$.
The new interval contributes at least $1+2\lceil\log_2(32Y)\rceil=37$
scale choices. There are two endpoint choices for each factor
in [the reciprocal expansion][recip] and $2^{2a}$ initial signs
for the resulting short box in $2a$ variables. Both interpolation
lengths are nondecreasing with the common budgets. Already at the
initial sign expansion the ratio is at least

$$
 \frac{N_{\rm split} F_{\rm split}}{N_{\rm old}F_{\rm old}}
 \cdot 37\cdot2\cdot4 .
$$

Across the 68 pairs this lower estimate ranges from 2.90 to 96.06.
The CSV column `shared_minimum` stores $NF$ times the extra factors
only. This argument compares the same stage of two schedules.
It does not charge all later work at a flat rate.

## 3. Allow each plan to set its own precision

Splitting can shrink $F$ and thus the precision request, so also
compare the two plans **separately budgeted**. The choices below
make that comparison reproducible. They are sufficient bounds,
not optimized parameter choices.

1. Recompute $N,F$, top support, dimensions and level widths for
   each cap. Take the least extension degree $m$ with $p^m>N$.
   This assumes capacity in an extension. Constructing it and
   performing field operations are outside the count. Recompute
   $M_0$ from the product of the rational shell denominators.
2. Use [Section 8.1][crt] to bound the auxiliary primes without
   generating them. With $s$ variables and $h$ tables, allow the
   Section 7 shifted pairs plus all $\binom{s+2}{2}$ possible
   pairs for the separate exponent. Call that total $t$. Put
   $W=3(C^2+1)t$. The prime threshold is bounded by
   $(m-1)(W+2t)+2$, and the skipped-prime count by
   $2t\,\mathrm{bitlength}(M_0)$. Bound the bit length of $2U_Z$ by
   $2+s\lceil\log_2(2C+1)\rceil+h\lceil\log_2 M_0\rceil+
   W\lceil\log_2(mM_0)\rceil$.
   Add those three bounds and four to obtain $T$. Use $16T^2$
   as an amplitude ceiling, never as an assertion that it is prime.
3. Take $M$ from [note 242's unpadded filter][filter] using this
   ceiling in both the amplitude and outer accuracy request.
   Set $b_0=\lceil\log_2 B_*\rceil$ from its disjoint block mass
   estimate. For the old half-line $p(z)\ge0$ use the interval
   $[0,1+\overline{|p|})$. The code computes the bound from the
   enlarged digit support and uses the larger bound across the
   two sides of a middle slope. Keep the new remainder length exact.
4. Use $N_G$ above and both interpolation counts from the manuscript.
   In its notation the number of signed short-box terms per
   interval sum is exactly $N_G(l_0+1)(l_1+1)8^a$. Use the common
   short-box bound $B_0=64J+5l_1$ across all reciprocal nodes,
   their largest endpoint. No loop over the large interpolation
   grids is needed to compute these counts.

This gives $M=16\,600$ to $17\,983$ bits for the split plans and
$21\,331$ to $35\,833$ bits for the unsplit plans. The reduction
matters. At the initial sign expansion, **three** pairs still favor
the split with separate budgets.

### 3.1 Count the paths to unrestricted Gaussians

Use [the short-box recursion][short] with $m_x=2a$, $W_0=2B_0$.
Let $\ell$ be the least nonnegative integer with
$3^\ell\lceil\log_2 W_0\rceil\le5^\ell$. At each step let $A_j$
be the least even integer at least $W_j^{1/5}$ and put

$$
 T_j=A_j^2+1,\qquad H_j=\lfloor m_x(4T_j)^2/12\rfloor,\qquad
 W_{j+1}=\lceil40W_j^{3/5}\rceil .
$$

Count the literal expansion with no pruning or merging. Use the
unpadded filter with the full inner shell cutoffs. The starting
ball contributes $1+m_xB_0^2$ frequencies. At step $j$ the empty
subset gives one branch with no extra constraint. Each nonempty
subset $I$ gives $2^{|I|}$ branches and one correction ball of
length $T_jH_j+1$. Thus the path and period multiplier is

$$
 P_{\rm paths}=(1+m_xB_0^2)
 \prod_{j<\ell}(H_j+1)\big[1+(3^{m_x}-1)(T_jH_j+1)\big].
$$

The terminal equality has period one. The final number $U$ of
nonnegative vectors of squared norm at most $m_xW_\ell^2$ obeys

$$
 (W_\ell+1)^{m_x}\le U\le
 (1+\lfloor\sqrt{m_xW_\ell^2}\rfloor)^{m_x}.
$$

These are inscribed and enclosing cubes. **No terminal vectors
were enumerated.** Multiply the sign count by $P_{\rm paths} U$
and then by $NF$. The resulting bracket is the planned number
of unrestricted Gaussian calls per group for one branch, one
separated side, one auxiliary evaluation and one outer power
frequency per node.

| Stage | Split wins out of 68 |
|---|---:|
| $NF$ | 68 |
| Previous $NF n^{a/2}$ proxy | 64 |
| Initial short-box signs, shared budgets | 0 |
| Initial short-box signs, separate budgets | 3 |
| Unrestricted Gaussian calls, separate budgets | 0 |

For every pair the split lower count exceeds the unsplit upper
count. The smallest ratio is about $8.01\cdot10^{18}$.
The two extra box variables per interval are carried through
nine steps on every row. The Gaussian dimension is
$s+m_x(1+2\ell)$, increasing from 81–82 to 120–121.

### 3.2 The first reflected link, $p=139$

| Quantity | Original | Split |
|---|---:|---:|
| Extension degree | 8 | 8 |
| Section 9 precision | 33,450 | 16,989 |
| Scale groups | 83 | 3,995 |
| $\log_2(NF)$ | 91.13 | 84.92 |
| $\log_2$ initial sign terms including $NF$ | 157.58 | 158.03 |
| $\log_2$ unrestricted calls including $NF$ | 889.63–890.63 | 954.45–958.45 |
| Gaussian dimension | 81 | 120 |

Even these last counts omit the work **inside** the Gaussian
routine. At depth zero the [Appendix A stopping test][gauss]
has $\mu_0=2^{-h}\le1$, below $64(s'+P+1)^2$ in dimension $s'$.
The literal diagonal test visits $2^{s'}$ entries and averages
$2^{s'}$ parity terms for each. This adds $2s'$ bits to the
logarithmic count of rank-$2s'$ lattice terms before the first
zero decision. The CSV reports the floor of this lower count's
logarithm. The single recursive child saves later branching.
It does not remove this initial diagonal work.

## 4. What remains unknown for rho

The schedule above exposes specific counts that were absorbed by
$D_*$. Even the shared-budget reversal needs no guess for the
constant in $2^{O(\sqrt n)}$. A full comparison still needs the
following information.

* The number of executed sphere queries, branches, groups and
  nonzero nodes, together with the actual auxiliary prime lists,
  extension arithmetic, interpolation points and outer frequencies.
* A cost per rank-$2s'$ term, the closest-vector preprocessing,
  table sizes, precision-dependent arithmetic, sharing and the
  data-dependent recursion depth. The [outer schedule][outer]
  also charges series construction, interpolation and tape travel.
* A comparable implementation and cost unit for rho, including
  parallelism, orbit handling and memory. A comparison of total
  expected work and a comparison of elapsed time are different
  measurements.

The numbers here apply to the manuscript's displayed expansions
with the stated choices. Avoiding duplicate paths, reducing inner
shell cutoffs or replacing the window routine could materially
change them. A faster finite implementation needs evidence at
those stages. The conditional asymptotic $\sqrt6$ estimate alone
cannot justify any concrete crossover.

## 5. What happens at 16k bits?

For the [prescribed CM construction][cm] we can check a single
unpruned path without extrapolating any timings from the toys.
Assume a full prime order $r\ge2^{b-2}$ and a nonexceptional
target. Consider the unsplit calculation if it reaches the
Gaussian routine in a deep group. This question excludes the
small-order and unavailable-node fallbacks.

1. At $b=16\,384$ we have $g=1$ and $Y=2^{128}+1$.
   The two CM coefficients satisfy $r=u^2-uv+v^2\le
   3\max(|u|,|v|)^2$. Since $3Y^{126}\le 2^{b-2}$, at least
   one coefficient reaches place 63. In [the path][path] a link
   there has at least 63 lower-place quotients, even if its own
   digit is one. This uses the actual place requirement, rather
   than treating the planner's $d=81$ as a measured depth.
2. Choose middle slope zero on each quotient. Its three angles
   have $g,0,2g$ levels. Counting two variables per level and one
   top per angle gives $6g+3=9$ variables and one interval per
   quotient. Ignore all ordinary factors and scalar variables.
3. To **underestimate** the short-box dimension set all interval
   lengths to one and both precision and mass bits to zero.
   The formulas for $B_0$ and the step count are nondecreasing in
   these inputs and the interval count. Even here $\ell=8$.
   Hence the unrestricted Gaussian has dimension at least
   $s'=63[9+2(1+2\cdot8)]=2709$.
4. The first Gram calculation uses rank $R=2s'\ge5418$.
   For even one fixed translation $h$, the [literal tie search][ties]
   loops over $a\in\{0,1\}^R$ and, for each, asks for a closest point
   in every $h+Fa/2+Fb'+2\Lambda$, $b'\in\{0,1\}^R$.
   These offsets index distinct classes since $a+2b'$ runs
   bijectively modulo four. This is $4^R$ closest-point queries
   for one rank-$R$ sum before charging the work of a query.

| Field bits | Minimum quotients | Minimum Gaussian dimension | Minimum rank | Minimum $\log_2$ planned tie queries | Rho reference $b/2$ |
|---:|---:|---:|---:|---:|---:|
| 16,000 | 62 | 2,666 | 5,332 | 10,664 | 8,000 |
| 16,384 | 63 | 2,709 | 5,418 | 10,836 | 8,192 |

At 16,384 bits the counts differ by 2,644 exponent bits **before**
any repetition across frequencies or nodes. The units are a
closest-point query and a group step. This is a diagnostic for
the literal schedule, not a measured time ratio or a lower bound
for alternative implementations. A zero shortcut, pruning or
batched treatment of translates can change the count. In
particular the finite estimates elsewhere for modified algorithms
need their own accounting.

### 5.1 An exact saving that still leaves the large dimension

There is sharing even before changing the algorithm. Write $f(z)$
for the complex Gaussian summand and $A_e$ for its sum on
$z\equiv e\pmod2$. For each bit vector $\rho$ define

$$
 H_\rho=\sum_{u,v\in\mathbb Z^{s'}}
 (-1)^{\rho\cdot(u-v)} f(u+v)\overline{f(u-v)} .
$$

Then all Gram diagonals follow from one Walsh–Hadamard transform,

$$
 |A_e|^2=2^{-s'}\sum_\rho(-1)^{\rho\cdot e}H_\rho .
$$

Indeed pairs of the same parity are uniquely $u+v,u-v$ with
integer $u,v$. Orthogonality selects $u-v\equiv e$. Absolute
convergence permits the rearrangement. The difference of the
quadratic phases is bilinear plus linear, so each $H_\rho$ still
has the appendix's Poisson reduction. This needs $2^{s'}$
rank-$2s'$ sums across the whole diagonal instead of $2^{2s'}$
if computed separately. It also takes $O(s'2^{s'})$ additions.
An exact dyadic transform followed by normalization preserves a
uniform absolute input error bound by the triangle inequality.

[The test](243_code/test_audit.py) verifies the identity for
finite complex inputs in dimensions one through three. It gives
no corresponding saving for the selected off-diagonal column.
Even a free diagonal transform leaves the rank of an individual
sum unchanged. A direction that would change the assessment is
to exploit the structure of the extra $2a(1+2\ell)$ box variables
before the full-rank closest-point stage. At 16,384 bits they
contribute 2,142 of the 2,709 dimensions in this floor alone.

## Reproduce

~~~sh
python3 -IBS notes/243_code/audit.py --sphere 0 2 5 --levels 3
python3 -IBS notes/243_code/summary.py 128 256 384 512 1024 16000 16384
python3 -BS -m unittest discover -s notes/243_code
~~~

The tests recompute the CSV, match the old planner counts and
check the short-box multiplier by expanding only the two- and
four-coordinate choices of subset and sign at a single step.
The audit uses integer comparisons throughout. The summary reads
the saved CSV and rounds logarithms and ratios for display.

[ties]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L22-L40
[path]: 241_code/annihilator.py#L60-L76
[cm]: 241_cm-interpolation.md#91-keep-the-original-search-and-change-just-the-annihilator
[blocks]: 242_frequency-product.md#65-experiment-with-the-same-ten-models
[filter]: 242_code/damping.py
[rho]: https://www.microsoft.com/en-us/research/wp-content/uploads/2014/01/644.pdf
[clock]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L142-L176
[outer]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L1-L42
[windows]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L1-L12
[scales]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L76-L110
[recip]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L135-L173
[short]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L20-L73
[crt]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L3-L32
[gauss]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/gaussian.tex#L88-L134
