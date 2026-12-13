# Degree bound when the slope primitive is available

We use the hypotheses and notation of [note 98](../98_residual-primitives.md).
Suppose a rational expression $A(x,y,Z)/B(x,y,Z)$ of weighted degree
at most $D$ in each polynomial, with weights $2,3,1$, represents $U$
or $V$ on all affine samples, with no zero denominator there. The same
argument works for a nontrivial linear combination $\alpha U+\gamma V$.

For $2D<p$ and $4D+2<N-1$ we obtain
$N\le16D^2+10D+2$. The point of this estimate is to test an ansatz.
It bounds degree, not the time to evaluate an arithmetic circuit.

## Lift the translation

Use a formal indeterminate $z$ over the curve function field and set

$$
\tau(P,z)=(P+Q,z+Z(Q)+m(P,Q)).
$$

The slope cocycle of [note 97](../97_chord-telescoping.md) with the
first argument variable gives
$\tau^i(P,z)=(P+iQ,z+Z(iQ)+m(P,iQ))$. In particular $\tau^N=1$.
For $iQ\ne O$, the slope as a rational function of $P$ has simple poles
at $O,-iQ$ and is regular at $iQ$ by tangent cancellation.

Write $A_i,B_i$ for the two polynomials after this substitution and let
$x_i=x(P+iQ)$. The defect after clearing denominators is

$$
H_i=A_{i+1}B_i-A_i B_{i+1}-(\alpha x_i-\gamma) B_i B_{i+1}.
$$

The formal identity $H_0=0$ is impossible. Summing the putative difference
over $N$ translates telescopes on the left. The right has a double pole
at $O$ if $\alpha\ne0$, and is the nonzero constant $-N\gamma$ otherwise.
Here the generic increment of $V$ is $-1$, since the sample at $O$ is
excluded.

The $H_i$ have common $z$-degree $d\le2D$ and are successive translates.
For each $i$ their coefficients have a common pole divisor of degree at
most $4D+2$. Indeed the coefficients of $A_i,B_i$ have poles bounded by
$D[O]+D[-iQ]$ by the chosen weights. If $d=0$ then the $N-2$ good
zeros of $H_0$ give $N\le4D+4$ (constant candidates of weight 0 are
excluded directly for $N\ge7$).

## Why the translated defects have no common root

Over the function field take successive monic gcds of $H_0,\ldots,H_i$.
Unless the gcd becomes constant, its degree must drop at every step.
Indeed if a step does not decrease degree, the previous gcd divides
its translate, which has the same degree and is monic. Thus this gcd
would be invariant.

Suppose the invariant monic factor has degree $e>0$. Its mean root $r$
is rational, given by minus its next-to-leading coefficient divided by
$e$ (invertible since $e\le d<p$). Translation invariance implies

$$
r(P+Q)-r(P)=Z(Q)+m(P,Q).
$$

The pole degree of $r$ is at most $4D+2$. To see this, normalize $H_0$
to be monic. If its coefficients originally have poles bounded by a
divisor $L$, the monic coefficients have poles bounded by
$L+\operatorname{div}(\operatorname{lc} H_0)$ of the same degree.
At each place the minimum coefficient valuation of a polynomial is
additive under multiplication (scale to valuation zero and reduce).
For monic factors these minima are nonpositive. Neither monic factor
can have worse poles than the monic product.

Yet the displayed difference forces pole degree at least $N-1$.
Any pole off the orbit of $O$ propagates around its entire $N$-cycle.
On the orbit of $O$, a pole at any of $Q,\ldots,(N-1)Q$ propagates
among all those $N-1$ points because the right side is regular at
$Q,\ldots,(N-2)Q$. The only remaining possibility is a single simple
pole at $O$. A function regular on the affine curve is a polynomial
in $x,y$ reduced to $f(x)+y g(x)$, whose nonconstant pole orders start
at two. This excludes the invariant factor.

## Count common samples

Thus $H_0,\ldots,H_d$ have gcd one. Form rows of coefficients of
$z^j H_i$, $0\le j<d$, in powers below $2d$. They span dimension $2d$
over the function field. In fact a linear combination of the $H_i$ can
be chosen coprime to $H_0$ by avoiding the finitely many proper subspaces
corresponding to its irreducible factors, over an infinite function field.
The first $d$ shifts of these two coprime polynomials already span,
since a relation with multipliers of degree below $d$ would force the
second multiplier to be divisible by $H_0$.

Take a nonzero $2d$-row determinant. Its pole degree is at most
$2d(4D+2)$. At every sample except $O,-Q,\ldots,-(d+1)Q$ the rows all
vanish when evaluated at $z=Z(P)$ by the slope addition law. The
determinant therefore has at least $N-d-2$ zeros. We conclude

$$
N\le d+2+2d(4D+2)\le 16D^2+10D+2.
$$
