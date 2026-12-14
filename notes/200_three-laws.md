# One projective line, three group laws

[Checks](200_code/charts.py) · [Rational rotations](158_norm-one.md) ·
[Common phase](192_phase-line.md) · [Quadratic arithmetic](../draft/extension.py)

**The three scalar spaces are birational component by component.**
There is also a rational way to keep the minus and plus coordinates
together as one quadratic extension element. Neither construction
requires choosing a generator.

Take distinct odd primes $p,q$ and $R=\mathbb Z/(pq)$. By CRT an
$R$-point is a pair of points, one over each field. We use
“birational” over each field separately, meaning that rational formulas
are inverse on dense open sets. The integers below count rational
points. They are not three field sizes.

| Space | Local size at $r$ | Paired size | 79 and 97 |
|---|---:|---:|---:|
| Additive line | $r$ | $pq$ | 7663 |
| Split torus | $r-1$ | $(p-1)(q-1)$ | 7488 |
| Nonsplit norm-one torus | $r+1$ | $(p+1)(q+1)$ | 7840 |

## One multiplication formula

Work over $k=\mathbb F_r$ for $r=p$ or $q$. Introduce $j^2=D$ and
represent $a+bj$ up to nonzero base-field scale by $[a:b]$. Keep
exactly the directions with $a^2-Db^2\ne0$. Multiplication gives

$$[a:b]*_D[c:d]=[ac+Dbd:ad+bc].$$

The identity is $[1:0]$ and inversion sends $b$ to $-b$. Put
$t=b/a$ on the finite chart. Then

$$t *_D u=\frac{t+u}{1+Dtu}.$$

A zero denominator returns infinity for admissible inputs. The
homogeneous law handles that point without division.

- **$D=0$.** The excluded direction is infinity. The law is addition.
- **$D=s^2\ne0$.** Remove $t=\pm1/s$. Evaluating the two factors
  gives $v=(1+st)/(1-st)$ with inverse $t=(v-1)/(s(v+1))$.
  Infinity corresponds to $v=-1$. For the split CM primes take
  $j=1+2\omega$, so $D=-3$ and $s=1+2\beta$ for a chosen root.
  This recovers [Rotation](../draft/norm_one.py) with coefficients
  $(a+b,2b)$ in its Eisenstein basis.
- **$D$ nonsquare.** No rational direction is excluded. Now
  $j^r=-j$, so the ratio $(a+bj)/(a-bj)$ has norm one in
  $\mathbb F_{r^2}$. Its coordinates $x+yj$ satisfy

$$x=\frac{1+Dt^2}{1-Dt^2},\qquad
y=\frac{2t}{1-Dt^2},\qquad
x^2-Dy^2=1,\qquad t=\frac{y}{1+x}.$$

The missing inverse at $(-1,0)$ returns infinity. The nonsplit conic
therefore has $r+1$ rational points. For 79 and 97, $D=7$ works on
both sides. For a general pair one can choose local nonsquares and
combine them by CRT.

## The direct bridge

Given a tick $t$, use the same finite parameter in each formula.
Given a split multiplier $v$, substitute its inverse formula for $t$
into the conic. In the opposite direction substitute $y/(1+x)$ into
the split formula. Thus the shared parameter supplies rational inverses.
The choices of $s$ and nonsquare fix the charts.

For a concrete check, on both toy fields $t=1$ maps to the nonsplit
point $(-4/3,-1/3)$ for $D=7$. Composing that point with itself
returns parameter $1/4$, whereas adding the original tick to itself
returns 2. Identifying the parameter changes the group law.

The paired projective line includes $(\infty,u)$ and $(t,\infty)$
as well as $(\infty,\infty)$. These account for $q+p+1$ extra
positions over the additive chart. In code a denominator divisible by
just one prime requires a chart change on that component alone.
The split and nonsplit charts even share infinity. Their common
rational directions have size $(p-1)(q-1)$, while imposing the finite
additive chart too leaves $(p-2)(q-2)$.

## Keeping both signs of the count

There is a second birational map in dimension two. For a nonzero
$z=a+bj$ in the nonsplit extension keep its scale $a$ and its
direction $w=z/\bar z=x+yj$. On $a\ne0$ the inverse is

$$z=a\left(1+j\frac{y}{1+x}\right).$$

Thus the extension units have a split scale and a norm-one direction.
On the exceptional line $a=0$ retain $b$ instead and $w=-1$.
The count is $(r-1)(r+1)=r^2-1$. Multiplying two finite representatives
with scales $a,c$ and parameters $t,u$ gives new scale $ac(1+Dtu)$
when the product stays finite. That factor explains why the scale
does not multiply independently.

Using the norm instead of the scale would lose a sign. Both $z$ and
$-z$ give the same norm and direction. In fact their readings $N,w$
give $z^2=Nw$, so every attained pair has exactly two preimages per
field and four over the prime pair. This connects the sign loss in
[note 158](158_norm-one.md) to a choice of scale.

## Where the elliptic curves enter

These charts apply to scalar parameters. A signed elliptic point is
a different input. The projective line has genus zero and a smooth
elliptic curve has genus one, so there is no birational inverse between
them over the same field. The two companion curves also have different
base characteristics. A marked enumeration of their finite point sets
does not change either fact. The [conic frame](188_conic-frame.md)
retains two constrained readings of a point. Calling one reading a
direction does not make it a rational parameter for the whole curve.

Run `python3 -Werror -m notes.200_code.charts` to check every local
product, the inverse charts, and the scale and direction of every
nonzero quadratic extension element for both toy fields.
