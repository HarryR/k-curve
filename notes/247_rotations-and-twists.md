# Which cancellations survive a rotation or twist?

[Note 246](246_laurent-support.md) · [Radix tests](247_code/contact.csv) · [Exceptional contacts](247_code/exceptions.csv) · [Sphere zeros](247_code/sphere.csv) · [Cyclotomic projections](247_code/characters.csv)

Three operations have different answers. A twist of **one scalar
digit** gives an exact zero mode on the energy-five sphere, even
with arbitrary weights. A twist of **one theta argument** can kill
a whole Laurent class. Rotating the **input points** sometimes
preserves the desired radix relation for the first few coefficients.
Every such relation in the tested family breaks by degree three.

## 1. A cancellation that survives the full weight

Take the same center zero, width two and energy five as in note 246.
Write $W(x_0,x_1)$ for any weight, possibly a series, and take
$\zeta$ of order three in the coordinate field. For either digit $j$ put

$$
 F_a=\sum_{x_0^2+x_1^2=5} W(x_0,x_1)\zeta^{a x_j}.
$$

Then **$F_0+F_1+F_2=0$**. Squares modulo three are zero or one.
The energy is two modulo three, so both digits must be nonzero
modulo three. The inner three-character sum vanishes separately
on every summand. This works for any such energy in two dimensions.
[The symbolic check](247_code/sphere.py) uses separate indeterminates
for each digit value. Different pairs give linearly independent
monomials, so no factorization of the actual weight is required.

The two independent digit projections together leave at most four
of nine modes. This identity can save redundant evaluations if
all nine are requested. It does not compute $F_0$ by itself.
In particular the full scalar $x_0+17x_1$ can be zero modulo
three. The CM action on a point and a character inserted on
one digit need separate justifications, as in
[note 241](241_cm-interpolation.md#3-which-character-does-the-relation-weight-carry).

### Does this save anything on the original weighted sum?

**The cubic projection saves zero quotient modes in the formal
calculation on this cohort.** In fact the weighted sphere sums
for distinct Laurent powers of the quotient are linearly independent
over the constant field within every quotient-bearing link, before
specializing the nodal parameters. Here is a direct check.

Keep the full [Tate net factors][nets] and external column weights
for one link. At degree zero remove only the quotient's geometric
polynomial, retaining its prefactor. Call what remains $A(x,U)$,
including all ordinary theta factors. For a Laurent power $w$ we need

$$
 M_w(U)=\sum_{\|x\|^2=5} A(x,U) Z(x,U)^w .
$$

Take independent formal units. On the active axis let $T$ be the
target unit and $U_0,U_1$ the two base units. Introduce a formal
variable $z$ independent of $t$ and set

$$
 U_0=(1-z^2)/T,\qquad U_1=(1-z)/T.
$$

Leave $T$ and the other units indeterminate. We inspect a Laurent
coefficient at $z=0$ in a rational function. We never evaluate a
singular curve input. Among the denominator factors only
$1-U_0T=z^2$ and $1-U_1T=z$ have positive order. For a net
factor $f$ put $\lambda_f=1$ for an ordinary net and
$\lambda_f=b_f^2-1$ for a quotient. The order supplied by the
prefactors is exactly

$$
 -\sum_f \lambda_f v_{f,T}(2v_{f,0}+v_{f,1})
      =a+c(2x_0+x_1).
$$

[The check](247_code/weighted.py) computes this affine polynomial
from the actual transformed rows. All 17 links have $c>0$.
By Cauchy–Schwarz, $2x_0+x_1\ge-5$ on this sphere, with equality
only at $x_*=(-2,-1)$. The ordinary theta numerators $1-Z_f$ can
only raise the order. At $x_*$ the code checks that none vanish
by checking their exponent vectors after substitution. It also
checks that the fixed external weight is nonzero. Finally
$Z(x_*,U)=T^2+O(z)$. Consequently

$$
 [z^{a-5c}]M_w=R(T,\ldots)\,T^{2w},\qquad R\ne0,
$$

with the same $R$ for every $w$. Distinct Laurent monomials in
an indeterminate are independent. For example on the first
$p=139$ link, $a=-88,c=483$. At order $-2503$ the eleven
degree-zero contributions are $R$ times $1,T^2,\ldots,T^{20}$.

For higher modes let $n_w$ be the first $t$ degree of $c_w(t)$
in note 246. The first term of the weighted mode is
$\pm t^{n_w}M_w$. In any constant linear relation through cutoff
$K$, take the smallest participating $n_w$ first. The displayed
coefficient rules out the relation. This certifies all 193
degree-zero modes and all 11,351,059 modes through the original
cutoffs, summed **as counts across links**. Only the 17 certificates
are computed. There is no loop over those modes or over the sphere.

This closes the proposed shortcut of dropping formal Laurent powers
by sphere cancellation on the note 246 models. It gives no
independence between links, at a particular numerical specialization,
or after the ordinate branches are combined. Nor is the count a
time bound on factored evaluation. Even the eleven leading terms
above sum to $R S_{11}(T^2)$, a single geometric factor.

At the final curve there is a separate check on the same proposal.
On a shortest isolating sphere with a hit, [the Ward
weight](241_cm-interpolation.md) is supported on a single digit
tuple $x^\dagger$ and has nonzero value $W^\dagger$ there.
Each twisted sum is then $W^\dagger\zeta^{a x^\dagger_j}\ne0$.
The identity $F_0+F_1+F_2=0$ cancels the three different queries
together. It does not eliminate any one of them.

## 2. The exact sphere polynomial before extra weights

Consider a single Laurent character $U^{x_0}V^{x_1}$. Write
$X=U+U^{-1}$ and $Y=V+V^{-1}$. Extract degree five in an auxiliary
energy variable from the product of the two one-digit series.
SymPy factors the result as

$$
 X(Y^2-2)+Y(X^2-2)=(X+Y)(XY-2).
$$

The first factor persists for **every odd energy** in two dimensions.
The trace polynomial is symmetric under exchange and changes sign
under simultaneous negation. At $Y=-X$ these operations agree.
The second factor here is specific to the sphere. In particular
$XY=2$ can cause cancellation without an opposite pair of traces.

Start with $U(0)=u$ and $V(0)=u^{17}$. Apply the admissibility
conditions in section 3. SymPy polynomial gcds find **20** reciprocal
pairs on the sum factor and **8** on the product factor across the
ten models, counting a pair once per model. Sixteen are split and
twelve are norm-one. The factors have no common admissible root
in these tests.

For example on $y^2=x^3+2$ over $\mathbb F_{139}$, $u=33$ has
order 46 dividing $138=2\cdot3\cdot23$. Its seventeenth power
is 62. The traces are 92 and 136. Their product is two modulo 139.
In fact the admissible product roots satisfy
$(u^2-33^2)(u^2-59^2)=0$ in this field. Moving the two abscissas
as in section 3, the unique nonzero scale cancelling the next
coefficient for $u=33$ is 54. At that scale the sphere polynomial
is $119t^2+O(t^3)$.

For each root the first derivative of the vanishing factor is
affine in the scale. In 27 cases one nonzero scale works to first
order. All 27 break at second order. One has no nonzero solution.
The [data](247_code/sphere.csv) use scale one for that last
coefficient check and leave the scale field blank. The code recovers
the moving trace directly from the Tate $X$ series using
$U^k+U^{-k}=X(U^{k-1}+U^{1-k})-(U^{k-2}+U^{2-k})$.
This tests a single character. Other Ward factors can change
these cancellations.

## 3. Can consecutive columns telescope?

### Inputs and allowed changes

On each certified $E_b:y^2=x^3+b$ take the public base $P$.
The mixed plan derives $B=17$ and $Y_{\rm radix}=B^3=4913$.
Test $m=B$ and $m=Y_{\rm radix}$ with the actual abscissas
$x=x(P)$ and $x_m=x([m]P)$ obtained by binary multiplication.
The first pair occurs in the width-two plan. The longer step
is a separate test of the quotient-chain relation. The toy
annihilators use only one radix place. No second large place is
assumed in their actual chain.

To telescope geometric factors as in note 246 one would like
$U_m(t)=U(t)^m$. Give this proposal the matching constant terms
$u_m=u^m$. Inverting both parameters gives the opposite ordinate
branches and the same identity test. Other independent signs
cannot satisfy the constant test unless $u^{2m}=1$, which is
excluded. This is a necessary two-column test for that particular
power identity. It allows more freedom than simultaneous choices
on every column of both CM axes.

Use $N=p-1$ for split nodal parameters and $N=p+1$ for norm-one
parameters in $\mathbb F_{p^2}$. In the latter case the abscissas
are rational and branch parameters can require the quadratic
extension. Remove from $u^N=1$ every root of $u^k=1$ for
$k=2,2m,m-1,m+1$. This excludes self-inverse parameters and
coincident abscissas exactly. For example at $p=181$,
$4913\equiv-1\bmod182$ excludes the entire norm-one choice.
The degree of the remaining polynomial divided by two counts
reciprocal pairs. The [calculation](247_code/torus.py) operates
in its polynomial quotient algebra. It uses work dependent on
the field size and is intended for toy fields.

At the smooth endpoint replace $(x,x_m,b)$ by $(dx,dx_m,d^3b)$.
The three $d$ with $d^3=1$ are the CM rotations. Square $d$
give isomorphic models over $\mathbb F_p$. Nonsquare $d$ give
quadratic twists, with the transported points generally defined
over an extension. Negation leaves both abscissas unchanged.
The CSV also records the orbit $b\mu_3$ as one fixed nonsquare
choice since each fixture has nonsquare $b$. A genuine change
of twist need not preserve the rational group order.

### First and second coefficients

Keep the manuscript's [linear abscissa path][family] and [Tate
chart][chart]. Put $\xi=u/(1-u)^2$, $D=u(1+u)/(1-u)^3$ and
$C=119\xi+10-1/\xi$. The symbols with subscript $m$ mean evaluation
at $u^m$. Write $b'=bd^3$. The first two coefficients of the
coordinate change, checked against [note 240](240_code/deformation.py),
are

$$
 S=-t+s_2t^2,\quad s_2=307-b',\quad
 \gamma=1-59t+(8400-s_2)t^2,\qquad r=-10t+1690t^2
 \pmod{t^3}.
$$

Write $U=u\exp(Lt+Mt^2)\bmod t^3$ using only the quadratic
Taylor polynomial. From $x(S)=\gamma^2X(U,t)+r$ one gets
$DL=C-dx$. Thus with $R=mD_m/D$ the exact first-order condition is

$$
 (C_m-RC)+d(Rx-x_m)=0 .
$$

Reduce the exponent $m$ on $u$ modulo $N$. The multiplier $m$
in the derivative is an element of $\mathbb F_p$ and must retain
its original value modulo $p$. Under inversion both derivatives
change sign. The equation is consequently rational over $\mathbb F_p$
even on the norm-one side. There was no instance of both coefficients
being zero. Every successful scale is forced into the base field,
so transporting the same points by a scale outside it cannot add
another first-order success here.

For reproduction write $F=C-dx$ and $v=1/\xi$. The second-order
formula used by [contact.py](247_code/contact.py) is

$$
 DM=(dx+\xi)s_2-(59^2+16800)\xi-1690+118(F+v)
 -\tfrac12\xi(1+6\xi)L^2+Fv^2-9v-2v^2.
$$

The last three terms come from differentiating the first Tate
correction and including both divisors of two. Solve $M_m=mM$
by gcd after substituting the forced scale. The [independent
check](247_code/check.py) instead computes the abscissa difference
$x([m]P(S))-x_m(S)$ via division polynomials directly in $S$.
The denominator is a unit by admissibility. The coordinate
derivative is nonzero, and $S=-t+O(t^2)$, so the first nonzero
degree agrees in these two tests.

### Results

| Multiplier | Admissible pairs | First coefficient cancelled by some nonzero scale | Second also cancelled | Third also cancelled |
|---|---:|---:|---:|---:|
| 17 | 1,872 | 1,845 | 8 | 0 |
| 4,913 | 1,698 | 1,680 | 10 | 0 |

Of 3,570 pairs, 29 have a nonzero constant and zero scale
coefficient in the first equation. Another 16 require $d=0$.
Of the 18 second-order successes, 11 have square scales and seven
have nonsquare scales. None belong to the two fixed rotation
orbits $\mu_3$ and $b\mu_3$. The first-order counts on those
orbits are respectively $(26,25,28)$ and $(21,13,25)$ in the
order $1,\beta,\beta^2$ times the representative. The
[exception table](247_code/exceptions.csv) records the first
nonzero coefficient of the **abscissa difference in $S$**.

For $p=229$, $b=6$, $r_{\rm group}=223$, the nonsquare scale
$d=96$ occurs twice on the norm-one side of order 230. The
twisted coefficient is 196. For $m=17$ the trace is 120 and the
error starts at $100S^3$. For $m=4913$ the trace is 21 and the
error starts at $76S^3$. Those traces require different initial
parameters. One scale alone does not align the two steps.

## 4. What the four factorizations actually kill

For each actual multiplier $a$ in the 17 quotient-bearing links
of note 246, the [character table](247_code/characters.csv)
factors $N=p-1,p+1,r_{\rm group}-1,r_{\rm group}+1$. Interpret
$\mu_N$ in a splitting field. The last two orders are candidate
character orders, with no assumed map of elliptic points between
fields. All $N$ and $a$ here are prime to $p$.

* **Constant argument.** Exactly $\gcd(a,N)-1$ elements
  $\eta\in\mu_N$ give $H_a(\eta,t)=0$ identically. These are the
  nonidentity $a$th roots by the triple product. At one the value
  is $a$. For a moving argument with such a nonidentity constant,
  $H_a(Z(t),t)$ has the same vanishing order as $Z(t)-\eta$,
  since the geometric factor has a simple zero and the two
  regular factors are units.
* **Projection by argument rotations.** Average
  $\eta^{-j}H_a(\eta Z,t)$ over $\eta\in\mu_N$. This selects
  Laurent powers $w=j\bmod N$. By [note 246](246_laurent-support.md)
  the whole projection vanishes identically in $Z,t$ exactly
  when $a+1$ divides $N$ and $j=-1\bmod(a+1)$. There are then
  $N/(a+1)$ missing modes. The argument uses the full formal
  series, before truncation.

The first test finds nontrivial zeros in 19 of 68 rows and the
second in 15. For the $229/223$ model the orders are
$228=2^2\cdot3\cdot19$, $230=2\cdot5\cdot23$,
$222=2\cdot3\cdot37$ and $224=2^5\cdot7$. Only 228 is divisible
by 12. For the multiplier 11 this kills the 19 projections
$j=11,23,\ldots,227$ while there are no constant zeros on any
of the four groups. The multiplier 17 has neither type of zero
on these orders.

## 5. Scope and reproduction

The exact projection identities apply when the twist has the
indicated action and the other weights stay fixed. Rotating an
actual input generally changes several factors at once. The
two-column failures rule out the proposed telescoping along these
linear paths. They leave other deformations, identities between
links and cancellation after branch recombination open. No
reduction in the full sphere evaluation cost follows yet.

Run with SymPy installed, from the repository root.

~~~sh
python3 -IB notes/247_code/audit.py --levels 3 --output notes/247_code
python3 -IB notes/247_code/sphere.py
python3 -IBS notes/247_code/weighted.py --levels 3
python3 -B -m unittest discover -s notes/247_code
~~~

The scripts use the ten existing certified fixtures. They do not
take a scalar label, enumerate scalar candidates or index the
curve. The polynomial tests are finite experiments, with no
large-field complexity claim.

[family]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L5-L22
[chart]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L46-L81
[nets]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L83-L100
