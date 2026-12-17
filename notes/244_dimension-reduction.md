# How many variables does a Gaussian window actually need?

[Note 243](243_finite-cost.md) · [Midpoint construction](244_code/midpoint.py) · [Short boxes](244_code/reduction.py) · [All 136 comparisons](244_code/audit.csv)

**A direct integral replaces two bounded variables per interval with one.**
Then the last half-line equality fixes one variable per interval
exactly. For $d$ intervals, $s$ original variables and $\ell$ short-box
steps, the final unrestricted dimension changes from
$s+2d(1+2\ell)$ to $s+2d\ell$ at equal depth. We can also stop the
box recursion sooner. On the 136 inputs from note 243 the depth falls
from nine to two at no increase in terminal radius.

| Original groups | Original dimension | Revised dimension |
|---|---:|---:|
| 68 unsplit | 81–82 | 47–48 |
| 68 split | 120–121 | 52–53 |

The price is substantial precision and a polynomial number of shared
quadrature grids. Section 5 counts them. This is a proposed replacement
for part of [Section 9][windows], with the same asymptotic class.
The tests check the reduction and symbolic counts. They do not
implement the large Gaussian routine or demonstrate a crossover with rho.

## 1. Which part of the manuscript changes?

Keep the [dyadic scales and first extrapolation][epsilon]. At one
scale group and one of its rational $\epsilon\ge2$ nodes, we need

$$
 H(\epsilon)=\sum_{z\in\mathbb Z^s}
 e^{-\pi G(z)} e(Q(z))
 \prod_{i=1}^d e^{-\pi\epsilon x_i(z)^2}
             [F(x_i(z))-F(y_i(z))].
$$

Here $e(t)=\exp(2\pi\mathrm i t)$, $F'=g$ with
$g(v)=\exp(-\pi v^2)$, and $y_i=x_i-1$ or $x_i/2$.
The $x_i$ are rational affine functions. Assume
$\sum_z e^{-\pi G(z)}\le2^b$, $\min G\ge-b$, and positive
definite quadratic part. Use $P=16l_0$ as in the paper. The
target at this node is absolute error $2^{-P}$. For $d=0$ use
the original unrestricted sum.

The [half-integer Fourier grid][fourier] introduces $j_i$ and a
reciprocal $1/(\pi\mathrm i(2j_i+1))$. The [next interpolation][recip]
introduces $k_i$ to remove that reciprocal. Both indices go through
the short-box recursion. Instead, keep the original integral.
The main issue is to obtain high accuracy with one common grid size
for all axes. Independent choices of grid size would cost a Cartesian
product.

## 2. One real Gaussian square per interval

### 2.1 A uniform finite integration length

Put

$$
 K=P+b+d+16,\qquad D=2(1+\lceil\sqrt{K/4}\rceil),\qquad
 I_D(X)=\int_0^D g(X+t)\,dt .
$$

Use $I_D(y)-I_D(x)$. Its difference from $F(x)-F(y)$ is
$F(y+D)-F(x+D)$. If $|x|\le D/2$, both shifted arguments are at
least $D/2-1\ge\sqrt{K/4}$. The tail from $u\ge1$ is bounded by
$e^{-\pi u^2}$ by integrating $v g(v)$ instead of $g(v)$.
If $|x|>D/2$, the difference of the two shifted $F$ values is
at most one and the **existing** damping kills the error. In both
cases the damped error is at most $2^{-K}$ since $e^\pi>16$.
Each exact or truncated damped factor has modulus at most one.
Telescoping the product costs at most $d2^{b-K}\le2^{-P-16}$.

The damping here is essential. Without it, translating a fixed
finite interval far to the left can put the discarded endpoint
back in the middle of the Gaussian.

### 2.2 One extrapolation for the whole cube

For a positive integer $j$, take the tensor midpoint average on
$[0,D]^d$ with $j$ points in each direction, scaled by $D^d$.
Denote this integration rule by $Q_j$. All axes use **the same $j$**.
It is a description of a short-box sum. Do not form a $j^d$ table.

For a monomial of degree $k$ in one variable, the midpoint average
is a polynomial in $j^{-2}$ of degree at most $\lfloor k/2\rfloor$,
with constant term equal to the integral average. To verify this
on $[0,1]$, compare coefficients of the formal variable $v$ in

$$
 \frac1j\sum_{i=0}^{j-1}\exp(v(i+1/2)/j)
 =\frac{\exp(v)-1}{v}\frac{v/(2j)}{\sinh(v/(2j))}.
$$

The second factor is even with constant one. Multiplication across
axes gives the **total** degree bound, also after rescaling the
interval. Thus on every polynomial of total degree below $2N$,

$$
 \int_{[0,D]^d} f(t)\,dt=\sum_{j=1}^N\omega_j Q_j f,\qquad
 \omega_j=\prod_{h\ne j}\frac{j^2}{j^2-h^2}
          =\frac{2(-1)^{N-j}j^{2N}}{(N-j)!(N+j)!}.
$$

These are the Lagrange weights at zero for the nodes $1/j^2$.
The binomial theorem and $(2N)!\ge(2N/e)^{2N}$ give

$$
 \sum_j|\omega_j|\le\frac{N^{2N}2^{2N}}{(2N)!}
 \le e^{2N}<8^N .
$$

### 2.3 Error after multiplying by the weights

For fixed $z$, the integrand is the product of the $d$ differences
$g(y_i+t_i)-g(x_i+t_i)$. For $t$ in the cube replace each $t_i$
by $D/2+\lambda(t_i-D/2)$. On $|\lambda|=4$ the imaginary parts
have magnitude at most $2D$, regardless of the real shifts. The
product has modulus at most $2^d e^{4\pi dD^2}\le2^{d+20dD^2}$.
Truncating in $\lambda$ through degree $2N-1$ and evaluating at
one produces a polynomial in $t$ of total degree below $2N$.
By the Cauchy coefficient estimate the uniform remainder is bounded by

$$
 \tfrac43\,2^{d+20dD^2}16^{-N}.
$$

The exact integral and every $Q_j$ have norm $D^d$. Multiplying
by their combined norm and the outer mass gives error at most

$$
 \tfrac43\,2^{b+20dD^2}(2D)^d(1+8^N)16^{-N}.
$$

Take
$N=20dD^2+d\lceil\log_2(2D)\rceil+b+P+16$.
The last bound is below $2^{-P-14}$. We never construct the
Taylor polynomial. It certifies the **single-parameter**
extrapolation and its error after cancellation.

### 2.4 The exact inputs to the box routine

For each coordinate take $X_i=y_i$ with sign $+1$ or $X_i=x_i$
with sign $-1$. For grid $j$, put
$k_i\in[-\lfloor j/2\rfloor,\lceil j/2\rceil)$ and
$t_j(k)=D(k+\lfloor j/2\rfloor+1/2)/j$. Each signed box uses

$$
 \begin{aligned}
 G'(z,k)&=G(z)+\epsilon\sum_i x_i(z)^2
                     +\sum_i (X_i(z)+t_j(k_i))^2,\\
 Q'(z,k)&=Q(z),\\
 c_{j,X}&=(-1)^{\#\{i:X_i\text{ chosen as }x_i\}}
             \omega_j(D/j)^d .
 \end{aligned}
$$

The sign counts the choices even when two endpoint values agree.
All quadratic coefficients are rational. The sum of absolute
coefficients over boxes is at most $(2D)^d8^N$. Request

$$
 P_{\rm box}=P+3N+d\lceil\log_2(2D)\rceil+16
$$

bits after summing each box. The propagated error is at most
$2^{-P-16}$. Use rational weights and exact dyadic accumulations
until a final rounding within $2^{-P-2}$. With the two preceding
errors this meets the original $2^{-P}$ request. For example
$(2N)!\,(N!)^d$ clears all grid denominators. It has polynomial
bit length, although the actual lengths are large. The first
extrapolation in $\epsilon$ and scale combination now apply unchanged.

**What happens to the cross terms?** The manuscript's short-box
lemma states a separated real form $G_0(z)+G_1(k)$. Here $G_1$
contains $z$ as well. We need a small extension of its proof.
The indicator expansion is pointwise in $z,k$. Each added square
is nonnegative on real space, so it can be dropped for an upper
bound on mass and for the lower bound on the minimum. After the
short-box filters, $G(z)$ controls the $z$ directions. The initial
ball controls $k$, and successive shell norms control each new
$v,w$ pair. Their direct sum is positive definite before adding
the new squares. The inverse matrix or determinant argument for
the mass applies to this simpler form. All phases remain quadratic.
This verifies the needed extension without assuming separability.

## 3. Remove the last vector and tighten the radius

### 3.1 Pin the actual variables

Follow the [short-box recursion][short] with $m=d$ instead of $2d$,
and $B_0=\lceil N/2\rceil$. At the start each half-line argument
is $k_i-e_i$ for an integer endpoint $e_i$. At every step each
argument either stays unchanged or becomes a fresh $w_{ji}$.
Thus the final equality $y^{(\ell)}=u$ fixes **exactly one distinct
integer variable per axis**, to $u_i+e_i$ if the original coordinate
survived, or to $u_i$ if it was replaced. Substitute these values
everywhere, including in the earlier shell norms and the Gaussian.
This is a bijection from the remaining lattice to that equality
slice. It does not assume an invertible coefficient matrix modulo
a prime. Restricting the positive definite quadratic part to the
remaining columns preserves positive definiteness.

The terminal vector loop is still charged. The equality filter is
gone, as are $d$ variables. A path now requires an unrestricted
Gaussian in $s+2d\ell$ variables. The same substitution applied
alone to the original boxes would remove $2d$ variables there too.

### 3.2 Stop when the actual radius bound suffices

Use the same least even $A\ge W^{1/5}$, $T=A^2+1$ and
$H=\lfloor m(4T)^2/12\rfloor$. Keep the manuscript's two bounds
separate until the last rounding. For the next joint radius take

$$
 W'=\left\lceil\sqrt{\frac{TH}{m}+\frac{2W^2}{T^2}
                                  +\frac{2H}{mT}}\right\rceil .
$$

Indeed the retained old coordinates contribute at most $TH$ by
the correction ball. For $w=(y-e)/T$ use
$\|w\|^2\le 2mW^2/T^2+2H/T$. This also covers separated terms
which cancel. The coarse $40W^{3/5}$ rule was a sufficient bound.

The comparison uses the old row's terminal radius as the target.
Stop once below it, or at the original depth certificate computed
with the **new** $B_0$, whichever happens first. The latter always
suffices for the uniform constant $2\cdot41^{5/2}$. Check the actual
radius in the data. All 136 revised radii are smaller than the
corresponding old radii. A different constant target is available
as `--target`. It trades Gaussian dimension against terminal vectors
and is not guaranteed to be reached before the depth certificate.

## 4. Cost that remains

Keep the number of scale groups $N_G$ and the first $l_0+1$
interpolation nodes from note 243. At each node the new rule
uses $N$ grid sizes, $2^d$ endpoint choices and $2^d$
initial signs. With the [unpadded filters][filters] and the full
inner shell lengths, the planned unrestricted calls are

$$
 N_G(l_0+1)N4^d
 (1+dB_0^2)
 \prod_{j<\ell}\left[(H_j+1)
       \left(1+(3^d-1)(T_jH_j+1)\right)\right] U ,
$$

where $(W_\ell+1)^d\le U\le
(1+\lfloor\sqrt d\,W_\ell\rfloor)^d$. This charges every layer,
all grid sizes and all terminal vectors. At each stage the empty
subset has no correction ball. All other branches have one.
Use the manuscript's short-box path error allocation with
$P_{\rm box}$, $m=d$ and the new $\ell,W_\ell$.

Since $N$ and $P_{\rm box}$ are polynomial in the input budgets,
the shell product estimate and the asymptotic form
$2^{O(s+d\log\log(n+4))}n^{O(1)}$ times the original scale count
survive under the same Gaussian assumptions. This argument gives
no change to the leading $\sqrt6$ estimate. It does expose a large
finite saving at one stage and a large absolute cost that remains.

## 5. Data and limits

### 5.1 The same 136 schedules

[The audit](244_code/audit.py) reads the actual [note 243 budgets][data].
The CSV multiplies the previous formula by the same outer node
and frequency product as before. As in note 243, count one branch,
one side, one auxiliary evaluation and one outer frequency per node.
The first reflected group at $p=139$ illustrates the change.

| Quantity | Unsplit | Split |
|---|---:|---:|
| Starting variables $s$ | 43 | 44 |
| Old auxiliary dimensions | 38 | 76 |
| Direct integral plus pins, if held at nine steps | 18 | 36 |
| Revised auxiliary dimensions at two steps | 4 | 8 |
| New total dimension | 47 | 52 |
| Old $\log_2$ call count | 889.63 | 954.44–958.44 |
| Revised $\log_2$ call count | 350.25 | 373.16–374.16 |

Across every comparison the revised upper count times $2^{535}$
is below the old lower count. All 68 unsplit groups still have
fewer calls than their split partners. This is a count for two
particular unpruned schedules. Arithmetic per call, common
denominators, attainable zeros and lattice preprocessing all matter
to actual time. The revised grid count ranges from 7,417,413,282 to
12,406,259,740 and the box precision requests from about 22.6 to
37.8 billion fractional bits. These large grids have **not** been
executed. There is no basis for interpreting the ratio as a
wall-clock speedup.

### 5.2 The 16k question

[deep.py](244_code/deep.py) tightens the lower-bound inputs for
**both** methods compared with [note 243's first test][old].
Assume a full prime order $r\ge2^{b_p-2}$ for field bit length
$b_p$ and use the initial full-width center search. Keep the
all-middle-zero term with at least $d$ quotients, where $d$ here
counts intervals on the path, not planned digit capacity. Count
the scalar width guaranteed by $8A B^{k_0}\le2^{b_p-2}$, and
still discard the ordinary theta variables. At $g=1$ the base
dimension floor is $k_0+9d$.

In each of the two active layers even one digit projection must
reach $B$ labels. Thus $(2\lfloor\sqrt H\rfloor+1)^2\ge B$,
giving a minimum shell length of $2^{126}+1$ at $B=2^{128}+1$.
Use lengths one for top and sphere as a relaxation. Use the block
mass policy of note 243 with dimensions $(k_0,3d,4d,2d)$ and reduce
the auxiliary amplitude allowance to three, the least odd prime.
These are floors on **this precision policy**, not intrinsic precision
requirements. Take unit interval lengths in the first scale count.
The new recursion obeys $W'\ge W^{3/5}$ because $H\ge mT^2$
and $T\ge W^{2/5}$. After two steps even this lower estimate exceeds
the largest permitted default terminal radius $2\cdot41^{5/2}$.

| Field bits | Minimum $d$ | Minimum $k_0$ | Old minimum steps | New minimum steps | Old dimension floor | New dimension floor |
|---:|---:|---:|---:|---:|---:|---:|
| 16,000 | 62 | 124 | 9 | 3 | 3,038 | 1,054 |
| 16,384 | 63 | 127 | 9 | 3 | 3,088 | 1,072 |

These are two lower bounds, **not** a claim that the actual
dimensions equal those numbers. At 16,384 bits the revised
auxiliary contribution to the floor is 378, down from 2,394.
The old argument that a single tie search alone clears the rho
reference no longer follows from the revised floor. The new
schedule still budgets at least 11,175,884,481,510 grids under
these assumptions, and the literal tie search at dimension 1,072
would schedule $2^{4288}$ queries for just one rank-2,144 sum.
Neither the finite comparison with rho nor the practicality of
that procedure follows from reducing the dimension.

## 6. Reproduction

~~~sh
python3 -IBS notes/244_code/probe.py
python3 -IBS notes/244_code/audit.py
python3 -IBS notes/244_code/deep.py 16000 16384
python3 -BS -m unittest discover -s notes/244_code
~~~

[Tests](244_code/test_reduction.py) verify exact joint moments through
degree $2N-1$ for $N=1,\ldots,8$, the terminal substitution on
short paths, integer bounds and every saved row. The numerical
[probe](244_code/probe.py) fixes one pair of coarse endpoints
$(1/3,-2/3)$ and one fine pair $(-1,-1/2)$, using $D=6$.
It compares the undamped product at this fixed input with the
direct error function, with absolute discrepancy about
$2.8\cdot10^{-17}$ at 64 grids. This floating-point check only
tests the formula at small sizes. The uniform estimate is the
argument in section 2.3.

[windows]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L1-L15
[epsilon]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L76-L110
[fourier]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L114-L133
[recip]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L135-L173
[short]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L18-L74
[filters]: 242_frequency-product.md
[data]: 243_code/audit.csv
[old]: 243_finite-cost.md#5-what-happens-at-16k-bits
