# Separating the abscissa sum and the crossing at infinity

Run [the checks](98_code/residuals.py) with `python3 -m notes.98_code.residuals`.
The walks in this experiment are validation data. We are looking for
coordinate formulas evaluable with polylogarithmic work and preparation.

Keep the [field projection and slope primitive](97_chord-telescoping.md).
The marked example has $p=79$, $Q=(25,67)$ and $N=97$. In general $Q=(a,b)$
generates the full odd-order group on a split $j=0$ curve, $p>3$, $p\nmid N$.
All potential values below are in $\mathbb F_p$. Define
$\partial f(P)=f(P+Q)-f(P)$, $I(P)=[P=O]$ and $x(O)=y(O)=0$.

## Two primitives and a change of observation

Set $U(O)=V(O)=0$ and

$$
\partial U(P)=x(P),\qquad \partial V(P)=NI(P)-1.
$$

Both increments sum to zero on the cycle. For the first, CM permutes the
points and multiplies $x$ by $\beta\ne1$. Define the directly evaluable part

$$
L(P)=a y(P)+3b x(P)-6a^2 Z(P),\qquad c=6ab+6a^2 Z(Q).
$$

Change only the field pair **observed** at $O$ to $(t,0)$. Keep the group
law and the functions $x,y,I,L$ above unchanged. The determinant reading
$k_t$ on $P\to P+Q$ gains $tb$ on each edge incident to $O$. Write
$h=(t-10a)b$. Expanding note 97 gives

$$
\begin{aligned}
k_t(P)&=\partial L(P)+c+6b x(P)+h(I(P)+I(P+Q)),\\
w_t&=\sum_P k_t(P)=Nc+2h,\\
g_t(P)&=N\big[L(P)+h(I(P)-1)\big]+6bN U(P)+2h V(P).
\end{aligned}
$$

The last line follows by taking its difference and checking
$\partial g_t=Nk_t-w_t$ and $g_t(O)=0$. For $b\ne0$ exactly one
choice $t=10a$ removes $V$. This value depends on the generator. It
does not provide a common convention for all anchors, and it changes
the requested area if the original measurement uses $t=0$. In particular

$$
g_0-g_{10a}=10ab\,[N(1-I)-2V].
$$

On the marked curve $10a=13$ in the field. The two periods are 17 and 21.
The corrected period $Nc$ and the original period $Nc-20ab$ both remain
computable with the binary evaluation of $Z$.

| $j$ | $jQ$ | $U$ | $V$ | Original $g_0$ | Adjusted $g_{13}$ |
|---:|---|---:|---:|---:|---:|
| 0 | $O$ | 0 | 0 | 0 | 0 |
| 1 | $(25,67)$ | 0 | 17 | 62 | 15 |
| 4 | $(39,25)$ | 11 | 14 | 49 | 69 |
| 48 | $(36,7)$ | 43 | 49 | 2 | 4 |
| 49 | $(36,72)$ | 0 | 48 | 77 | 75 |
| 93 | $(39,54)$ | 29 | 4 | 30 | 10 |

## The reflection and the carry

For $1\le j<N$ the forward prefix from $O$ visits $O$ as an edge
source exactly once. Thus $V(jQ)=N-j\pmod p$. This formula uses the
position $j$ as input. It does not compute that position from coordinates.
For $N>p$, distinct positions can give the same value. For instance
$V(Q)=V(80Q)=17$ on the marked curve. Even with position known, any
whole turns added to the path are invisible to a periodic potential.

Reversing the prefix and using $x(-P)=x(P)$ gives

$$
U(-P)=-U(P)-x(P),\qquad V(-P)=-V(P)+N(1-I(P)).
$$

Thus $U+x/2$ and $V-N(1-I)/2$ are odd. At $H=Q/2$ we have $-H+Q=H$,
so $U(H)=U(-H)+x(H)=-U(H)$. **The half-cycle sum $U(H)$ vanishes.**
This is a directly known second boundary value in addition to $U(O)=0$.
Also $V(H)=(N-1)/2$ reduced modulo $p$.

For any $f$ define the addition correction $C_f(A,B)=f(A+B)-f(A)-f(B)$.
For $1\le j<N$ and $0\le i<N$,

$$
C_V(iQ,jQ)=
\begin{cases}
-N&1\le i\le N-j,\\
0&\text{otherwise}.
\end{cases}
$$

The boundary $i+j=N$ belongs to the first case because the value at $O$
is separately normalized. This describes a cut in the ordered cycle.

## Can a second slope coordinate integrate the abscissa?

The slope $m$ works in note 97 because it is an additive cocycle.
Squaring destroys that property. On the example the associativity defect

$$
m(A,B)^2+m(A+B,C)^2-m(B,C)^2-m(A,B+C)^2
$$

is 73 at $(A,B,C)=(Q,Q,2Q)$. Adding a coboundary cannot repair the
defect since every coboundary has zero defect.

There is a more general obstacle for the same addition strategy.
If we had a cheaply evaluable $C_U$, the binary lift from note 97
would apply to $U$. But such a correction cannot be a uniformly
low-pole-degree rational expression in ordinary curve coordinates.

Fix $B=jQ$ and regard $P$ as variable. At all but the $j$ exceptional
points $P=-rQ$, $0\le r<j$, the correction agrees with

$$
R_j(P)=\sum_{r=0}^{j-1} x(P+rQ)-U(jQ).
$$

As a rational function $R_j$ has $j$ distinct double poles, since only
one summand has a pole at each of these points. Suppose a rational
function of total pole degree $D$ gives the same samples on the other
$N-j$ points. Either it equals $R_j$ identically and $D=2j$, or the
difference has at least $N-j$ zeros and at most $D+2j$ poles counted
with multiplicity. Therefore

$$
D\ge\min(2j,N-3j).
$$

Choosing $j=\lfloor N/5\rfloor$ gives a linear bound, 38 for $N=97$.
It also applies to $C_{\alpha U+\gamma V}$ for $\alpha\ne0$ because
$C_V$ is constant on these $N-j$ points. For $C_V$ alone, take
$j=(N-1)/2$. A rational function matching all $N$ values must be
nonconstant and have degree at least $(N-1)/2$ just from its zeros.
These bounds allow a short arithmetic circuit with high formal degree.

## Adding the known slope primitive as an input

Give $x,y,Z$ weights $2,3,1$ and eliminate $y^2$ by the curve equation.
The [code](98_code/residuals.py) works over $\mathbb F_{79}$ on the
96 affine samples. For a proposed ratio $A/B$, it solves $A-fB=0$,
rejects spaces whose denominators all vanish at any required point,
and verifies an explicit nowhere-zero denominator at the first feasible
weight. A fixed random seed is used only to select a witness.

| Reading | First polynomial weight | First weight for numerator and denominator |
|---|---:|---:|
| $U$ | 19 | 10 |
| $V$ | 19 | 10 |

At weight 19 the evaluation rank is 96, enough for arbitrary data.
The weight-10 ratio uses 56 monomials per polynomial on 96 nodes.
These fitted expressions have no demonstrated uniform construction.
The [degree bound](98_code/degree-bound.md) also rules out fixed or
polylogarithmic weighted degree for such ratios in growing families.
It does not rule out polylogarithmic evaluation by other means.

The checks cover every marked point and 21 further prime-order models
with 1,881 points. The marked addition corrections were checked on all
nonzero second arguments and every first argument. A general polylogarithmic
primitive for the abscissa remains open here.
