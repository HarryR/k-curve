# What the successive double covers measure

[Checks](151_code/layers.py) · [Common multipliers](150_rational-powers.md) · [Weighted sums](149_jacobi.md) · [Unit product](148_unit-product.md)

## 1. Fix the reference before taking square roots

Let $G$ have prime order $q$ on the curve over $\mathbb F_p$.
Take $H=6+3\phi$, $h=6+3\lambda$ with $\phi(x,y)=(\beta x,y)$ and
$\phi G=[\lambda]G$. On the three pairs below $h$ generates
$\mathbb F_q^\times$. Write $P=[k]G=H^nG$ for $P\ne O$.
An exponent here counts applications of $H$. It does not count additions of $G$.

Let $M=96$ on 97/79 and $M=192$ on the other pairs.
For each $m=6,12,\ldots,M$ obtained by doubling, define

$$
c_m(k)=k^{(q-1)/m}\pmod q,\qquad
c_m(h^n)=c_m(h)^n,\qquad c_{2m}(k)^2=c_m(k).
$$

Thus layer $m$ reads $n\bmod m$. An exact reading supplied at
$2m$ determines which of $n$ and $n+m$ modulo $2m$ occurred.
Given only the old reading, both lifts always exist. Specifically
$H^mP$ agrees at $m$ and has the opposite root at $2m$.
This is a switch of sheets after projection. In the full group
$H^m$ need not have order two.

The root can also be encoded over the coordinate field. Choose a
primitive $M$-th root $z$ with $z^{64}=\beta$ and put
$w_m=z^{M/m}$. The corresponding code is $w_m^n$. This choice
uses the verified fact that $\phi$ shifts the top phase by 64.
There are still several choices of $z$. Use the same one throughout.
The field degree below is the least $d$ with $p^d=1\bmod m$.
It concerns roots of unity of order $m$, not $q$-torsion.

## 2. Measure what moves at each layer

For a known multiplier $a$, find the unique shift $s_m$ by comparing
$a^{(q-1)/m}$ to the $m$ powers of $c_m(h)$. The tables list shifts
in units of one $H$ step, with $\tau=1-\phi$.

| 97/79 | Field degree | Negate | $\phi$ | Double | $\tau$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 0 | 4 | 2 | 3 |
| 12 | 2 | 0 | 4 | 2 | 3 |
| 24 | 2 | 0 | 16 | 2 | 3 |
| 48 | 2 | 0 | 16 | 2 | 27 |
| 96 | 2 | 48 | 64 | 2 | 75 |

| secp256k1 | Field degree | Negate | $\phi$ | Double | $\tau$ |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 0 | 4 | 2 | 1 |
| 12 | 2 | 0 | 4 | 8 | 7 |
| 24 | 2 | 0 | 16 | 8 | 19 |
| 48 | 2 | 0 | 16 | 32 | 43 |
| 96 | 2 | 0 | 64 | 32 | 43 |
| 192 | 4 | 96 | 64 | 128 | 43 |

Negation adds $(q-1)/2$. Since $R=(q-1)/M$ is odd, this is
$M/2\bmod M$ and zero at every earlier layer. **Only the final
lift separates $P$ from $-P$.** Earlier layers refine the orbit of
the abscissa. For example $G$ and $H^6G$ have the same six-phase
reading but differ at twelve. On 97/79, $G$ and $H^{48}G=-G$
agree through 48. On secp256k1 the switch at 192 can be realized
either by $H^{96}$ or by negation. These agree only modulo the
residual subgroup.

On secp256k1 $p\bmod192=175$, $p^2\bmod192=97$, so $z^{p^2}=-z$.
For a general phase $z^n$ the ratio under this Frobenius is
$(-1)^n$. It detects the parity already present at six. It cannot
choose between $z^n$ and $-z^n$. The field extension makes both
roots available.

## 3. An exact split on secp256k1

The order checks in [the script](151_code/layers.py) use the
factorization of $q-1$ from note 129.

| Outer multiplier | Shift mod 192 | Order on nonzero labels |
|---|---:|---:|
| $H$ | 1 | $192R$ |
| $\tau$ | 43 | $192R$ |
| $2$ | 128 | $3R$ |
| $\phi$ | 64 | 3 |
| $2\phi$ | 0 | $R$ |

The identity $H=\phi\tau^3$ gives $1=64+3\cdot43\bmod192$.
The shift 43 is invertible, with inverse 67. So $\tau$ can traverse
all 192 phases. Doubling alone visits just three. The order check
strengthens the zero shift of $2\phi$ to the exact equality

$$
\ker c_{192}=\langle 2\lambda\rangle.
$$

Two signed outer points have the same top phase exactly when one
can be reached from the other by iterating doubling followed by CM
rotation. Each such orbit contains $R$ points. Define
$e=R(R^{-1}\bmod192)$. Every nonzero scalar now has a unique expression

$$
k=(h^e)^i(2\lambda)^j,\qquad i\bmod192,\quad j\bmod R.
$$

Here $i=n\bmod192$. Algebraically $k^e$ isolates its phase. This is
a power of the **scalar label**. Applying $[e]$ to $P$ would instead
multiply its label by $e$. The residual motion is an outer scalar
subgroup. Its order differs from the residual period on the paired
grid of note 150.

## 4. Which affine readings can carry the phase?

Use the weighted sum over the whole orbit

$$
S_{m,v}(P)=\sum_{a=0}^{q-2} w_m^{-a}v(H^aP).
$$

It satisfies $S_{m,v}(HP)=w_m S_{m,v}(P)$. When the mark sum is
nonzero, dividing by it gives $w_m^n$. A candidate $v$ transforming
by a constant under each unit can contribute only when
$v(-P)=w_m^{M/2}v(P)$ and $v(\phi P)=w_m^{64}v(P)$.
Otherwise shifting the summation by the unit forces zero.
With matching weights the six translated blocks agree, so the first
$(q-1)/6$ terms suffice for a normalized ratio.

The CM condition asks for the factor $\beta^{M/m}$. It alternates
between $\beta$ and $\beta^2$ as the layer doubles. At the final
layer an odd reading is also needed. $y$ alone fails the CM test.
Both $xy$ and $d=-2y/x^2$ are odd with CM factor $\beta$.

| Layer | 97/79 nonzero sums | 594241/593071 nonzero sums |
|---:|---|---|
| 6 | $x$ | $x^2$ |
| 12 | $x^2$ | $x$ |
| 24 | $x$ | $x^2$ |
| 48 | $x^2$ | $x$ |
| 96 | $d,xy$ | $x^2$ |
| 192 | unavailable | $d,xy$ |

The five candidates were $x,x^2,y,d,xy$. The larger test pair was
chosen for the same extension degrees and the same sign and CM shifts
as secp256k1. It has 3095 points per top phase. Its doubling and
$\tau$ shifts are 116 and 171 at 192, so the subgroup result in
section 3 is specific to secp256k1. Nonvanishing on the two tested
pairs is empirical. The symmetry conditions alone do not prove it
on the named curve.

Run `python3 -Werror -m notes.151_code.layers`. The experiment constructs
compatible roots in the toolkit extension fields, checks the order
and shift tables, and evaluates the weighted sums at every nonzero
97/79 point and the mark and shifts 1, 97, 192 on the larger test pair.
It checks the field and multiplier arithmetic on secp256k1 without
evaluating the large orbit sums. A direct affine sum still has linear
cost in $q$. No low-cost branch selector follows from the existence
of the two roots.
