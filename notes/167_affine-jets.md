# Arithmetic jets and a canonical affine section

[Toolkit](../draft/affine_jet.py) · [Checks](167_code/jets.py) ·
[Scalar Witt carry](166_witt-carry.md) · [Torsion direction](160_frobenius-calibration.md)

There is a direct cross-curve identity. On $E/\mathbb F_p$ of prime
order $q\ne p$, the first arithmetic derivative of the curve equation
contains the **companion's** scalar Witt carry, evaluated at $x^3,b$.
It constrains one linear combination of the two coordinate digits.
The remaining tangent digit admits a canonical choice on a fixed
lifted model. This construction works from an affine point alone.

## Differentiate in the coordinate prime

We use the [Fermat quotient operator of arithmetic differential geometry](https://www.math.unm.edu/~buium/resdes2.pdf)
on integers. Modulo $p^2$ write $T(x)=x^p$ and
$$
\delta_p(X)=(X-X^p)/p\pmod p,\qquad X=T(x)+p\xi.
$$
Here $x=X\bmod p$ and $\xi=\delta_p(X)$. A residue $x$ alone
does not specify $\xi$. Replacing $X$ by $X+pt$ adds $t$.
Direct expansion gives
$$
\delta_p(X+Y)=\xi+\eta+W_p(x,y),\quad
\delta_p(XY)=x\eta+y\xi,\qquad
W_p(a,b)=\frac{a^p+b^p-(a+b)^p}{p}\bmod p.
$$
The quotient uses integer representatives. This is exactly the first
addition digit of note 166. The scalar operator here uses the identity
lift of Frobenius on the coefficient ring. The CM endomorphism below
acts on points.

Lift $y^2=x^3+b$ to $Y^2=X^3+B$ with $B=T(b)+p\epsilon$. The
default $\epsilon=0$ makes the coefficient Teichmüller. Keeping an
ordinary integer coefficient instead requires $\epsilon=\delta_p(b)$.
For $\eta=\delta_p(Y)$,
$$
\boxed{2y\eta-3x^2\xi=\epsilon+W_p(x^3,b)
=\epsilon+u_p K_{2,\mathrm{comp}}(x^3,b).}
$$
The companion has order $p$, and $u_p$ is its scalar Frobenius unit
from note 166. Reversing the roles of the curves gives the same
equation with $q$ on the other side. The arguments are **coordinate
labels** in the companion scalar field. They do not supply the original
point's multiplier relative to a generator.

The left side is the differential of the curve equation applied to the
digit pair. It fixes the normal constraint. All solutions differ by
$t(2y,3x^2)$, the ordinary tangent direction. On these odd prime-order
groups $y\ne0$ for finite points. Choosing $\xi=0$ gives a reproducible
section $R(P)$ in this chart.

## A section preserving addition

The [kernel of reduction and formal group](https://math.berkeley.edu/~ltomczak/notes/Lent2023/EC_Notes.pdf#page=27)
give a simple explanation for the extra digit. Modulo $p^2$ the
kernel is the tangent line $\mathbb F_p$ under addition. Products of
two first-order increments vanish. Since $q$ is invertible on this
kernel, each $P$ has exactly one lift $S(P)$ killed by $q$. Indeed,
for any lift $Q$, $[q]Q$ lies in the kernel. Subtract its unique
$q$-division there. Uniqueness implies $S(P+R)=S(P)+S(R)$.

For our $j=0$ curves the toolbox computes this lift directly. Write
$\pi=a+c\omega$ for the CM Frobenius in the toolkit orientation.
Lift $\phi(X,Y)=(T(\beta)X,Y)$, and set
$$
\widehat\pi(Q)=[a]Q+[c]\phi(Q).
$$
It reduces to the identity on rational base points. On the tangent
kernel $\phi$ acts by $\beta$ since it scales $dX/(2Y)$ by that
factor. Therefore $\widehat\pi$ acts there by $a+c\beta=0\bmod p$.
It kills the difference of any two lifts, and $[q]\widehat\pi Q=O$.
Thus **one application** gives $S(P)$, independent of the starting
digit. This is a first-order projection. At greater depth the same
one-step claim need not hold.

The scalar lift in note 161 instead uses a cyclic group of order $q^2$
with kernel of order $q$. There every lift of a generator has order
$q^2$. Here the rational reduction kernel has order $p$, coprime to
$q$. This difference explains exactly why one section preserves
addition and the other necessarily carries.

## What the affine point determines

Compare the two sections in invariant tangent units:
$$
t(P)=\frac{\delta_p(X_{S(P)})}{2y},\qquad t(O)=0.
$$
The displacement from $R$ to $S$ has this coefficient in $dX/(2Y)$.
Consequently $R(P)+R(Q)-R(P+Q)$ in the reduction kernel has coefficient
$t(P+Q)-t(P)-t(Q)$. The discrepancy is completely removable by changing
section. The tangent reading obeys $t(-P)=-t(P)$ and
$t(\phi P)=\beta t(P)$. It depends on the model.

For a quantity insensitive to the choice of coefficient lift use
$$
I(P)=3\delta_p(X_{S(P)})/x-\epsilon/b\pmod p.
$$
This is the first relative digit of $X_{S(P)}^3/B$. It is defined for
$x\ne0$, automatic here since $x=0$ would give a point of order three.
Changing $\epsilon$ by $e$ gives the isomorphism
$(X,Y)\mapsto(s^2X,s^3Y)$ with $s=1+pe/(6b)$, which transports the
unique torsion section. The ratio is unchanged. It is also unchanged
under sign and cubic rotation. It therefore factors through the
sixfold projection, just like $x^3/b$ on the base. It cannot recover
the orientation discarded by that projection.

### Example

On $E_3/\mathbb F_{79}$ of order 97 take $P=(50,5)$. The companion
unit is 14 and $K_{2,\mathrm{comp}}(50^3,3)=34$, giving
$14\cdot34=2\bmod79$. With $\epsilon=0$ the jet line is
$10\eta-3\cdot50^2\xi=2\bmod79$. The two sections are

| Section | Lift modulo $79^2$ | $(\xi,\eta)$ |
|---|---|---|
| $R$ | (3526, 2059) | (0, 16) |
| $S$ | (2262, 2691) | (63, 24) |

Thus $t(P)=30$ and $I(P)=18$. Every one of the 79 starting jets
projects to that same $S(P)$.

## Tests, limits and cost

Run `python3 -Werror -m notes.167_code.jets`. Both directions of 13/7
and 79/97 were tested on every finite point and every initial digit.
All ordered sums include infinity. The torsion section preserved every
sum and the tangent correction accounted for every failure of $R$.

| Field prime | Group order | Failures of $R$ | Distinct $I$ / sixfold classes |
|---:|---:|---:|---:|
| 13 | 7 | 18 / 49 | 1 / 1 |
| 7 | 13 | 90 / 169 | 2 / 2 |
| 79 | 97 | 8748 / 9409 | 15 / 16 |
| 97 | 79 | 5742 / 6241 | 13 / 13 |

At 79, $(57,39)$ and $(51,48)$ both give 16, with distinct $y^2$
values 20 and 13. Thus even the sixfold classes can collide.
The four named k1 checks use the outer generator, its double and
selected sums, with companion scalar calibration from public CM data.

The projection takes two short integer multiples and one addition
modulo $p^2$, plus modular powers for the Teichmüller lifts. This costs
$O(\log p)$ ring operations counting unit inversion as one operation.
The implementation uses an affine chart for these multiples. General
sums reducing to infinity with a nonzero formal component require a
separate chart and are rejected. The observable $t$ measures the
difference of two chosen sections. Neither section records a previous
walk or resolves the same-side mixed scalar carry.
