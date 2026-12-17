# Which structure survives the Fourier expansion?

[Note 244](244_dimension-reduction.md) · [Theta factors](245_code/folding.py) · [Spectral bounds](245_code/spectrum.py) · [136 comparisons](245_code/spectrum.csv)

**We can remove one angle from every duplicated ordinary theta
pair.** Its difference coordinate separates as a known series once
we retain one parity bit. This holds before any auxiliary prime
is chosen. On the mixed CM plans, 72 schedules lose seven variables
this way. The other 64 contain a normalized pair that can be
deleted outright, saving fourteen variables.

The remaining phases have a lot of Fourier support. For every
fixed auxiliary phase on each revised schedule, at least half the
planned radial frequency tuples give more than $2^{58}$ nonzero
Fourier coefficients of the periodic quadratic exponential. The
proof uses the actual shell lengths. It needs no distribution on
matrices. This support count alone gives no lower bound on the
time to sum a Gaussian.

## 1. Locate the action before taking an FFT

[Note 51](51_three-transforms-and-the-leftover-frequency.md) separates
the group acted on from the index used to label a frequency. That
distinction matters again here.

| Earlier result | What it gives here | What we must still check |
|---|---|---|
| [33, translation and modulation](33_weil-representation-fourier-crossing.md) and [66, joint phases](66_joint-fourier-phase-on-additive-triangles.md) | Difference a phase under translations. An exact sum relation can select a diagonal. | Which translations preserve the domain and the weight? |
| [228, row rotation](228_twin-rotation.md) and [239, paired labels](239_cm-shells.md) | Test the quadratic form under the proposed turn. | The Eisenstein turn sends $(0,1)$ to $(-1,-1)$. The digit energy $v^2+w^2$ changes from one to two. |
| [229](229_four-readings.md), [230](230_profile-scale.md) and [238](238_marker-histories.md) | Point readings and relative signs can resolve particular affine ambiguities. | The phase variables here index digit representations of a whole sum. A point identifier alone supplies no symmetry of those digits. |
| [240, squared endpoint nets](240_relation-and-gaussian-lattices.md) and [241, mixed columns](241_cm-interpolation.md#93-a-worked-link-on-the-first-model) | The Ward expansion repeats exactly the same affine index, including its orientation. | Exchange the two complete angle blocks and check every factor. |

In [Section 8][arithmetic] fix an auxiliary prime $\ell$, an
evaluation point and an outer frequency $b$. Set $T=\ell-1$,
$e(t)=\exp(2\pi i t)$. Before the interval treatment the phase is

$$
 Q_a(z)=bP(z)/T+\sum_i a_i J_i(z)/L_i.
$$

There are three separate Fourier questions.

* The outer table $f_j$ contains the least positive representatives
  of $\rho^j\bmod\ell$. Since $f_{j+T/2}=\ell-f_j$, every nonzero
  even frequency vanishes exactly. The mean is $\ell/2$. This
  cancellation survives every subsequent weight and interval.
* The $a_i$ implement radial filters. The Fourier support **in $z$**
  of the resulting phase is computed in section 3. The phase is
  rational, including binomial terms with even modulus.
* The [Walsh transform in note 243](243_finite-cost.md#51-an-exact-saving-that-still-leaves-the-large-dimension)
  collects parity classes of a weighted sum. A zero of the periodic
  transform need not be a zero of that Walsh transform.

There is a trap in trying to read the rank of $P$ off the original
angle map. [Section 7][lifting] powers and truncates each base for
each integer-valued monomial coefficient. The passage from ring
elements to polynomial representatives and then to an auxiliary
field need not preserve products. For instance representatives of
$3^2$ and $3$ modulo five give $4$ and $3$. Squaring the latter
modulo seven gives $2$. Equal coefficients on the same lifted base
do stay equal. This makes exact exchange symmetry a good place
to look.

## 2. Eliminate the difference coordinate early

### 2.1 The repeated factor

For each link the [mixed construction](241_code/sqrt6.py) includes
two copies of $W_v$ at every endpoint outside that link.
In the [Tate formula][theta] write $W_v=A_v\Theta(Z_v^*,t)$.
Retain $A_v^2$ in full, including the change of columns. Put

$$
 \Theta(Z,t)=\sum_{l\in\mathbb Z}(-1)^l t^{T_l} Z^l,\qquad
 T_l=l(l-1)/2.
$$

For two copies the exponent of $Z$ is $l_1+l_2$. Write uniquely

$$
 l_1=u+v'+\epsilon,\qquad l_2=u-v',\qquad
 \epsilon=(l_1+l_2)\bmod 2 .
$$

Both the sum and the difference have parity $\epsilon$. Their
halves after subtracting that bit are $u,v'$. The degree is

$$
 T_{l_1}+T_{l_2}
 =u(u+\epsilon-1)+v'(v'+\epsilon).
$$

The two parts are nonnegative for integer arguments. Consequently

$$
 \boxed{\Theta(Z,t)^2=
 \sum_{\epsilon=0}^1(-1)^\epsilon C_\epsilon(t)
 \sum_{u\in\mathbb Z}t^{u(u+\epsilon-1)}Z^{2u+\epsilon}},
 \qquad C_\epsilon(t)=\sum_{v'\in\mathbb Z}t^{v'(v'+\epsilon)} .
$$

The first constant series starts $1+2t+2t^4+\cdots$, the second
$2+2t^2+2t^6+\cdots$. At $t=0$ this gives $1+Z^2-2Z$.
The identity is integral even in characteristic two. In particular
we never divide by a theta value, which could vanish at a hit.

For a Fourier interpretation take $|t|<1$. Along the
unit circle $Z=e(x)$, the two indices couple to the same $x$.
Changing their difference leaves that character exactly unchanged.
The only dependence the difference sum retains on its companion
index is the parity. This is the structure a random pair of
unrelated phase columns would miss.

For a link with $r$ such pairs, keep $2^r$ parity choices, one
moving angle per pair and the product of the $r$ constant series.
The constant product depends only on the Hamming weight of the
bits. The moving terms can depend on their positions.

### 2.2 What survives weights, intervals and lifting?

Swapping two identical ordinary blocks preserves every old energy,
power, sign and interval. Varying $v'$ at fixed $u$ generally
changes the old energies. Thus simply dropping a digit block from
an already weighted node would be wrong. Apply the identity to the
formal series **before** introducing the redundant digits.

1. For the moving part only, evaluate the old power forms at
   $l_1=u+\epsilon,l_2=u$. This accounts for both prefactors,
   the sign and the correct degree. [The implementation](245_code/folding.py)
   copies the digit block once for that polynomial evaluation,
   adding the bit to its lowest digit. No copied digit is summed.
2. Use one ordinary $g$-level block for $u$. The old required bound
   $1+\lceil\sqrt{2K}\rceil$ suffices because $u(u+\epsilon-1)\le K$.
   Rebuild the shell weights, denominators, top bound and damping
   for the smaller widths. The [unit total weight per output][shells]
   applies directly. The affine slope tests and split remainders
   only involve the other angles. The reflected involution is unchanged.
3. If the enlarged digit domain gives $|u|\le U$, add at most
   $T_{U+1}$ per pair to the reduced group's exponent bound for
   the copied $T_{u+\epsilon}$. The code retains the original $K$
   and recomputes the shifted pairs. The copied digit can exceed
   the original digit limit. Only the actual free variables enter
   the monomial shift $J_0$.
4. Interpolate and recover the low coefficients with the new common
   denominator for each branch. Multiply by the unsigned constant
   series through degree $K$ in the recovered series ring before
   composing with $t(S)$. The old sign already includes the parity.
   There is no need to interpolate $C_\epsilon$ or assume equality
   between old and new values at a scalar node.

There is a simpler case. The first basis vector has
[$W_{e_1}=1$][normal]. The planner checks its index as an affine
polynomial and the fixed column multiplier. It removes such factors
before the comparison, retaining the same basis and clearing
budget. In particular the $W_e^2$ of note 241 section 9.3 costs
zero angles. This saving is separate from theta duplication.

## 3. How much spectrum must remain?

### 3.1 Exact support on a finite period

Take $M=\operatorname{lcm}(2T,L_1,\ldots,L_h)$ here, since the
$J_i$ are ordinary integral polynomials and $P$ may use
$\binom{z_j}{2}$. On $A=(\mathbb Z/M)^s$ define the polar map

$$
 H_a(u)(z)=Q_a(z+u)-Q_a(z)-Q_a(u)+Q_a(0)\pmod1,
 \qquad K_a=\ker H_a.
$$

For Fourier coefficients normalized by $1/|A|$, the support
consists exactly of the frequencies $\xi$ satisfying

$$
 \xi(u)=Q_a(u)-Q_a(0)\pmod1 \qquad(u\in K_a).
$$

Indeed square the coefficient's magnitude and difference the two
arguments by $u$. Averaging over $z$ gives zero unless $u\in K_a$.
On that kernel the remaining phase minus $\xi$ is additive, so the
squared magnitude is either zero or $|K_a|/|A|$. Parseval now
gives exactly $S_a=|\operatorname{im}H_a|$ coefficients of magnitude
$1/\sqrt{S_a}$. This includes the even part and the affine shift of
the support. It does not require a random matrix approximation.

### 3.2 A bound uniform in every possible node phase

Shift all $a_i$ by one modulo their periods. The entire unknown
part $bP/T$ disappears from the difference of polar maps. Before
parity substitution the difference is diagonal with entries
$2/L_i$ repeated $d_i$ times. The multiplicities are the scalar
width, the number of top digits, then twice each active shell width.
Its image size is

$$
 D_0=\prod_i (L_i/\gcd(2,L_i))^{d_i}.
$$

Each reflected odd angle uses one substitution of determinant two.
For $r_o$ such angles the linear part $R$ has index $2^{r_o}$.
The image of $R^t H R$ loses at most that factor on the right
by restricting the domain and again on the left by the kernel
of the dual map. Only powers of two can be lost. Thus use

$$
 D=D_0/\gcd(D_0,4^{r_o}).
$$

Since the image of a difference lies in the sum of the two images,

$$
 S_a S_{a+\mathbf1}\ge D.
$$

The shift permutes the tuples. It injects every tuple with
$S_a<\sqrt D$ into one with $S_{a+\mathbf1}>\sqrt D$.
**At least half the tuples have support at least $\sqrt D$.**
This is a count on the planned frequency product, prior to any
pruning or combining of coefficients. No node logs, matrix samples
or frequency sweep enter the bound.

### 3.3 A finite zero that the Gaussian fills in

Take the actual width-two, energy-five sphere. Its compact
period is six. At outer $b=0$ and sphere frequency one, translating
one digit by three multiplies $e(\|x\|^2/6)$ by $-1$.
The complete finite mean vanishes. The damped lattice sum on
that same block is instead within

$$
 \left(1+2\frac{q}{1-q}\right)^2-1
 =\frac{4q}{(1-q)^2}
 \quad\text{of }1,\qquad q=\exp(-\pi P_f/6).
$$

The origin contributes one. Bound every other term in absolute
value using $j^2\ge |j|$. Even the crude $P_f\ge20$ from
[note 242](242_frequency-product.md) puts this error below
$1/2000$. For arbitrary $b$ the same estimate holds around
$e(Q_a(0,y))$ at each fixed choice of the other digits $y$,
after removing their real weight. The affine intervals here do
not involve $x$. This conditional estimate says nothing about
cancellation between different $y$.

In fact the origin is **supposed** to disappear. The sphere filter
multiplies by $e(-5a/6)\exp(5\pi P_f/6)/6$ and sums the six
frequencies. The six origin contributions cancel exactly. A term
of energy five, tiny in each damped sum, recovers unit weight.
This is a concrete reason the absolute precision budget matters.
A nearly constant response at individual frequencies can carry
the whole answer in its small deviations.

## 4. Reprice the same schedules

[All rows](245_code/spectrum.csv) use the ten certified models,
the sphere from note 243 and both choices of cap. For each new
parity branch [the planner](245_code/spectrum.py) recomputes the
Section 7 node bound, compact table lengths, prime ceiling, mass,
precision and the [note 244](244_dimension-reduction.md) grid and
terminal schedule. The counts sum branches, including both
interpolations when present. The dimension column takes the maximum.

| Cause | Rows | Gaussian dimension before | After | Minimum $\tfrac12\log_2 D$ after, rounded down |
|---|---:|---:|---:|---:|
| Equal moving pair | 72 | 47–53 | 40–46 | 83 |
| Normalized pair | 64 | 47–53 | 33–39 | 58 |

Before either change the minimum was above 124 bits. The shift
columns store the integer $D$, **not** a measured spectrum.
For the first reflected link over the first model the figures are

| Cap | Old dimension | New dimension | Old $\log_2$ calls | New $\log_2$ calls |
|---|---:|---:|---:|---:|
| 3 | 52 | 45 | 373.16–374.16 | 371.35–372.35 |
| 6 | 47 | 40 | 350.25 | 348.35 |

In all 72 moving cases the **sum of the node budgets increases**.
The smaller table products and revised window costs compensate.
The revised upper count of planned Gaussian calls falls below the
old lower count in every row. As in notes 243–244 this counts
one ordinate branch, one side, one auxiliary evaluation and one
outer frequency per node. It excludes arithmetic per call, series
operations, full CRT and the actual number of usable nodes. These
are symbolic schedules. None of the large interpolations ran.

For $r=O(d)$ pairs the extra $2^r$ is within $2^{O(\sqrt n)}$.
Each constant series has $O(1+\sqrt K)$ terms through degree $K$.
Even dense multiplication one factor at a time uses $O(rK^2)$
ring operations per branch and $O(K)$ extra coefficients, within
the [existing series allowance][cost]. Removing $r(2g+1)$
variables can matter inside the exponential in dimension. The
number of quotient intervals and the worst-case powers of $Y$
are unchanged by this argument. The conditional $\sqrt6$ leading
constant and the open comparison with rho remain as in note 244.

## 5. Reproduction

~~~sh
python3 -IBS notes/245_code/spectrum.py --sphere 0 2 5 --levels 3
python3 -BS -m unittest discover -s notes/245_code
~~~

[Tests](245_code/test_spectrum.py) compare the signed Laurent
coefficients through degree 128, vary the removed difference
coordinate in the old forms, exchange entire blocks, check a
two-pair substitution, the sphere cancellation and the parity
index bound on small modules, and compare every baseline against
note 244. These checks use no scalar labels or point index.

[normal]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L10-L16
[theta]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L83-L100
[shells]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L106-L135
[lifting]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L29-L67
[arithmetic]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L20-L70
[cost]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L26-L33
