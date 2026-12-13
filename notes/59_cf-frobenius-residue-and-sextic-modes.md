# Frobenius modulo four from CF words and its sextic Fourier modes

The rank defect of the third summation polynomial gives a finite arithmetic
observable for the CF encoding of Frobenius. It singles out order-four
torsion and has a simple Fourier spectrum across the six sextic twists.
This connects [Note 47](47_sextic-twist-harmonics.md) and
[Note 48](48_mu6-dft-bridges-per-point-to-sextic.md) to the coefficient
matrix in Anvexis's *Semaev S3 Rank Theory*.

## The rank defect labels order-four abscissae

Fix the third argument $z$ of $S_3(x,y,z)$ on $E:y^2=x^3+b$ over
$\mathbb F_p$, with $p>3$ and $b\ne0$. The matrix on the left and right
monomial basis $(1,x,x^2)$ has size three because the polynomial is
quadratic in each variable. Its determinant is

$$
\det M(z)=2(z^6+20bz^3-8b^2)
         =2\big((z^3+10b)^2-108b^2\big).
$$

The lower-right two-by-two minor is $-6z^2$. At $z=0$ the upper-left
two-by-two minor is $-16b^2$. Thus the rank is always at least two.
The determinant is half of the fourth division polynomial with the
factor $y$ removed. At a root of $z^3+b$ it equals $-54b^2$, so the
rank-two values are precisely the abscissae of points of **exact order
four over the algebraic closure**. The dependence on $z^3$ puts this
observable on the unit-invariant line in Note 48.

## Frobenius and the CF residue

Assume $p\equiv1\pmod3$ and write $R=\mathbb Z[\omega]$. Since 2 is
inert in $R$, an exact order-four point generates $E[4]$ as an
$R/(4)$-module. Indeed, an element prime to 2 acts invertibly on
$E[4]$, while an element divisible by 2 and nonzero modulo 4 acts
on that point as twice a unit. Thus the map from $R/(4)$ sending 1
to the point is injective, and both sets have size 16.

The abscissa of an exact order-four point is in $\mathbb F_p$ if
Frobenius sends that point to itself or its negative. On the CM module
this is the condition $\pi\equiv\pm1\pmod4$. Hence there are either
six rank-defect abscissae over $\mathbb F_p$ or zero. When $\pi\equiv-1$,
the abscissae are rational and their corresponding points have
nonrational ordinates.

Write the Frobenius as $\pi=a+c\omega$. Its norm $p$ is prime, so
$(a,c)$ is a primitive integer pair. Frame the rational slope $[a:c]$,
then fold its canonical word using two-by-two CF matrices modulo 4.
The first column recovers $(a,c)$ modulo 4 up to simultaneous sign.
The digits are integers on this slice of the Eisenstein algorithm
because the nearest Eisenstein integers to a real number are real,
including the nearest choices at a tie. The sign has no effect on
the test $\pi\equiv\pm1$.

## Fourier spectrum across sextic phases

Index the phases by $u^j\pi$ with $u=-\omega$ of order six. The
norm-one subgroup of $(R/4)^\times$ consists of the six CM units.
The unit group has 12 elements, the norm onto $(\mathbb Z/4)^\times$
is surjective because $N(1+2\omega)=3$, and the six units are distinct
modulo 4. Therefore, for $p\equiv1\pmod{12}$ there is a unique
$j_0$ modulo 3 such that the active phases are $j_0,j_0+3$. When
$p\equiv7\pmod{12}$ there are no active phases.

With the unnormalized transform $\widehat I(m)=\sum_j I(j)u^{-mj}$,
the nonzero case gives

$$
\widehat I(m)=u^{-mj_0}(1+(-1)^m).
$$

Odd modes vanish. The even modes have magnitude two, and the phase of
$\widehat I(2)$ identifies $j_0$. This is a readout of a finite
Frobenius class. [Note 60](60_cf-angular-action-and-phase-statistics.md)
compares it with an archimedean angular mode.

## Counting through the draft API

`Curve.rational_torsion_x_count(m, n)` and `Twist.rational_torsion_x_count(m, n)`
count these abscissae over $\mathbb F_{p^n}$ for any positive $m$ prime
to $p$. Run the six-twist calculation in `UNITS_NEG_W` order before
taking the Fourier transform.

Frobenius $F=\pi^n$ either fixes or negates a point with rational
abscissa. The respective kernel intersections with $E[m]$ have orders
$N(\gcd(m,F-1))$ and $N(\gcd(m,F+1))$. In the union, the points common
to both kernels are precisely the points fixed by negation, so
Burnside's orbit count is half the sum of the two orders. Subtract
the identity and, for even $m$, the rational nonzero 2-torsion
abscissae to match the reduced division polynomial.

The calculation only needs $F$ modulo $m$ and therefore does not
construct the extension field or the division polynomial.
`ExtensionCurve.torsion(m)` still recovers coordinates using the
polynomial and requires rational ordinates. For `Curve.toy(13, 1)`
at $m=4$, the count is six and the list of rational points is empty.

## Folding order-four navigation to a Möbius map

At a rank-two abscissa $z=x(T)$, let $H=2T=(e,0)$ and set
$t=z-e$. Put $X=x(P)-e$ and $B=3e^2$. In the shifted coordinate
the curve is $y^2=X(X^2+3eX+B)$. The addition formula for $H$
sends $X$ to $B/X$. Since $T+H=-T$, this gives $t^2=B$.

The coordinate $U=X+B/X$ identifies the two abscissae related by
translation by $H$. Its poles identify $O$ and $H$ at infinity.
This is the Kummer coordinate of the quotient by $\langle H\rangle$,
up to a change of coordinate. The two possible unsigned steps
$P+T$ and $P-T$ differ by $H$, so they give a single output on this
quotient.

The rank-two polynomial exposes the step directly. Put
$Y=x(Q)-e$ and $V=Y+B/Y$. Substituting $b=-e^3$, $z=e+t$ and
$t^2=3e^2$ into $S_3$ gives

$$
S_3(x(P),x(Q),z)
  =XY\big[(U-2t)(V-2t)-12e(2e+t)\big].
$$

Here the expression is read after clearing the denominators. Away
from the poles, the navigation rule is

$$
V=2t+\frac{12e(2e+t)}{U-2t}.
$$

This is an involution on the projective line, exchanging infinity
and $2t$. It updates the quotient coordinate using field arithmetic.
Two steps close downstairs. Lifting both steps as additions of
$+T$ ends at $P+H$, which records the nontrivial element of the
order-two quotient kernel. That is a concrete loop with a specified
lift in the sense suggested by the SHTEM navigation question.
Its observed state is the order-two kernel element.

The CF residue tells when this can be built over the base field.
If $\pi\equiv\pm1\pmod4$, both $z$ and $e$ are rational, so the
Möbius map is rational. With the marked sign $\pi\equiv+1$ the
addition by $T$ is itself defined over the base field. With
$\pi\equiv-1$, Frobenius exchanges the two unsigned outputs on
rational input and their abscissae are distinct off $E[2]$.
They still give the same rational quotient coordinate. Recovering
which lift is rational uses the sign of the marked Frobenius,
whereas the rank-defect test uses its class up to sign.

The script checks both marked signs over $\mathbb F_{13}$, using
$b=5$ and $b=1$. It compares the formula to actual point addition
over $\mathbb F_{13^2}$ for all 12 exact order-four points and
every base-field input including infinity, for 336 checks.

## A cubic fold on the topograph

On $E:y^2=x^3+b$, let $H=(0,\sqrt b)$ over a field containing
$\sqrt b$. The three points $O,H,-H$ are the kernel of the
norm-three CM endomorphism $[1-\omega]$. The existing
`Curve.tau` implements this map. Up to scaling the target
coordinates, its abscissa is the degree-three Vélu map

$$
U=x+\frac{4b}{x^2}.
$$

Here $S_3(x,w,0)=x^2w^2-4b(x+w)$ has rank three. For fixed
$x=x(P)\ne0$ its two roots are $x(P+H)$ and $x(P-H)$.
The cubic

$$
W^3-UW^2+4b
=(W-x)\left(W^2-\frac{4b}{x^2}W-\frac{4b}{x}\right)
$$

contains all three abscissae in the fiber, with multiplicity.
Thus this cubic fold comes from orbit identification at an
order-three kernel. The order-four rank defect above folds a
two-valued step into an involution by a different mechanism.
[Vélu's formulas](https://aghitza.github.io/publications/translation-velu.pdf)

Frame each of $P$, $P+H$ and $P-H$ in the topograph. Applying
$[1-\omega]$ to the points and re-encoding joins their three exact
frames at the same output. Known translations descend because
$\tau(P+A)=\tau(P)+\tau(A)$. For a one-digit gap at a known scale,
the input $x$ is affine in the field value of that digit. Substituting
this affine expression into the cubic gives a degree-at-most-three
test for reaching a prescribed quotient abscissa. The ordinate
and exact frame checks resolve which roots give the requested
oriented output.

The word alone lacks enough information for this operation.
On $y^2=x^3+5$ over $\mathbb F_{19}$, $(1,5)$ and $(8,2)$ share
the complete word $[1+\omega,2\omega]$ with respective scales
$-1$ and $-1-\omega$. Their images under `tau` have words
$[0,2]$ and $[0]$. At a finite nonzero ordinate, the field slope
$x/y$ changes under `tau` by the factor
$(1-\beta)(x^3+4b)/(x^3-8b)$, which uses the abscissa and hence
can depend on the scale. A topograph rule for this fold has to
carry that dependence or establish a coarser observable where it
disappears.

On this 27-point curve, successive image sizes under `tau` are
$27,9,3,1$. The step $A=(1,5)$ has order nine. After quotienting
by $\langle H\rangle$, three oriented steps close. The lifted
steps end at $P+3A=P+(0,10)$, recording a nontrivial order-three
kernel element. This is the cubic counterpart of the order-two
loop above. On a subgroup of prime order other than three, the
endomorphism has trivial kernel and is a permutation. The script
checks this on the 97-point curve over $\mathbb F_{79}$. On a
subgroup with CM eigenvalue $\lambda$, its scalar-side action is
the known multiplier $1-\lambda$ wherever that description applies.

## Composing CF blocks with the S3 relation

For the relation polynomial there is a constant-width interface
between the two decompositions. Given the scale, carry the first
row of the evaluated two-column CF fold as $(u,v)$, initialized at
$(\operatorname{ev}(s),0)$. A digit of field value $q$ sends
$(u,v)$ to $(qu+v,u)$. The six entries

$$
(1,u,v,u^2,uv,v^2)
$$

then update linearly by the symmetric square of the three-coordinate
update on $(1,u,v)$. Each digit block acts by a six-by-six matrix.
Blocks compose even when their cut positions differ across the
three frames. The terminal projection is $(1,u,u^2)$ with
$u=x(P)$. Contract three such projections with the coefficient
tensor of $S_3$ to evaluate the relation. The block summaries have
constant width, and the complete evaluation takes work linear in
word length. This accounts for evaluating given words.

There is also a compatible cubic grading. If $\beta^3=1$ is the
chosen CM root, every monomial of $S_3$ at $j=0$ has total degree
congruent to one modulo three. The three terminal weights on each
leg are $0,1,2$, and only triples whose weights sum to one contribute.
This gives a direct connection between the CF transfer, the
Semaev tensor, and the existing CM grading on the terminal
observables. The digit updates themselves can mix those terminal
weights.

The interface also carries polynomial moments of independently
weighted word families, provided each family supplies its three
terminal moments. The same contraction gives the weighted sum of
$S_3$ over the three families. Counting which completions satisfy
$S_3=0$ requires an indicator of the zero set, with a different
rank bound.

For an odd cyclic subgroup of order $2m+1$ and a fixed generator
$T$, label the Kummer nodes by $0,1,\ldots,m$, representing
$\{\pm[k]T\}$. The exact unsigned relation has entries 1 at
the two outputs $x(P\pm T)$, counting a repeated output once.
The matrix has ones next to the main diagonal and a single 1
on the last diagonal entry. The leading principal minors
alternate between $\pm1$ and zero until the last row. The final
determinant is $\pm1$, by the tridiagonal recurrence, so the
relation has rank $m+1$ over any field. The rank at most three
of the polynomial values therefore gives no uniform small
ordinary linear factorization of this exact transition relation.
The order-97 example has 96 affine points in 48 negation pairs,
giving 48 distinct abscissae. On those same 48 row and column
labels, the $48\times48$ matrix of $S_3$ values has rank 3 and
its zero-set indicator matrix has full rank 48. Including
infinity gives 49 Kummer nodes and a $49\times49$ transition
matrix of full rank 49. This leaves room for a different
representation of transitions or for structure in restricted
families of CF blocks.

## Reproduction

Run `python3 notes/59_code/cf_twist_residue.py` from the repository root.
The checks cover 516 curves over split primes below 100, 33,420 field
abscissae, and 33,420 rational points. On 92 curves the six predicted
abscissae occur. For one sextic family per prime, the script also checks
the prediction against the concrete twisted equations.
[Verification script](59_code/cf_twist_residue.py)
