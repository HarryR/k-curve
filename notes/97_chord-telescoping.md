# Polylogarithmic evaluation of chord sums

Run the [coordinate evaluator](97_code/telescope.py) without any reference walk.

```sh
python3 -m notes.97_code.telescope --example
```

Omit `--example` to compare with explicit walks. Everything below concerns
the **single field projection** $k_Q(P)=xY-yX$ from [note 96](96_coordinate-potential.md),
where $P=(x,y)$ and $P+Q=(X,Y)$. We use split $j=0$ curves over
$\mathbb F_p$ with $p>3$, a known group order $N$ prime to $p$, and a
generator $Q=(a,b)$ of the full group. The three-stride test assumes
prime $N\ge7$. Set $x(O)=y(O)=0$ for observations.

## Degree and cost are different questions

For odd $N$, the $(N-1)/2$ nonidentity pairs $\{P,-P\}$ give that many
distinct abscissae. An odd function on the group has an affine representation
$y f(x)$ of degree at most $(N-3)/2$ in $f$, by interpolation of its
quotient by $y$. This bound needs no sampling. Finding a particular
function's minimal degree is a separate problem.

For the projected potential of note 96, the pole argument there also
gives a lower bound. If $d=\deg f$, then $y f(x)$ has only a pole of
order $2d+3$ at $O$. Its translate has its pole at $-Q$. The projected
edge has pole order at most three at each of these same points. The
recurrence defect is a nonzero rational function by the double-pole
argument of note 96 ($Nb\ne0$), with at least $N-2$ zeros and total pole
degree at most $4d+6$. Hence $d\ge\lceil(N-8)/4\rceil$. For $N=97$
the bounds are 23 and 47. The earlier interpolation attained 47.

Even just writing a dense coefficient list costs linear time here.
A high degree still allows a short evaluation circuit. We seek formulas
using $O(\log N)$ group and field operations with no fitted coefficients.

## A point function for chord slopes

Use the tangent for equal points. Define $m(A,B)=0$ for vertical lines
and when either point is $O$. This extension satisfies

$$
m(A,B)+m(A+B,C)=m(B,C)+m(A,B+C).
$$

To see this, divide the line through $A,B$ by the vertical through
$A+B$, normalizing the leading Laurent coefficient at $O$ to one.
The resulting function has divisor $[A]+[B]-[A+B]-[O]$. With local
parameter $t=-x/y$, the factor after the leading power of $t$ starts
$1+m(A,B)t+O(t^2)$. A vertical line alone has zero linear coefficient
and the identity case uses the constant one. The two ways to multiply
line functions for three points have equal divisors and equal leading
coefficients, so they coincide. Compare their first coefficients.

Thus $(A,u)+(B,v)=(A+B,u+v+m(A,B))$ is an abelian group law.
Compute $[N](P,0)=(O,c_P)$ by binary doubling and addition. Put

$$
Z(P)=-c_P/N.
$$

The lift $(P,Z(P))$ is the unique lift killed by $N$, since $N$ is
invertible in the field. Adding two such lifts proves

$$
\boxed{m(A,B)=Z(A+B)-Z(A)-Z(B).}
$$

For $P_j=P+jQ$ we get
$\sum_{j=0}^{L-1}m(P_j,Q)=Z(P_L)-Z(P)-LZ(Q)$.
The entire slope sum needs only endpoint evaluations and the supplied
length. One $Z$ evaluation costs one binary chain for the **known** $N$.

## The original projected area

Write $I(P)=1$ at $O$ and zero elsewhere. For $R=P+Q$ put $h=I(P)+I(R)$.
The chord law, including the two exceptional edges, gives

$$
m^2=x+X+a-2ah,\qquad m^3=y-Y+3am-2b+3bh.
$$

Thus the cubic reduces to a coordinate difference, the slope, a
constant and an identity correction. The quadratic retains the abscissae.
Substituting into the field area formula, with the observed edge set to
zero at the identity, gives the following exact decomposition.

$$
\begin{aligned}
F_Q(P)&=a y+3b x-6a^2 Z(P)-10ab I(P),\\
c_Q&=6ab+6a^2 Z(Q),\\
r_Q(P)&=6b x-20ab I(P),\\
k_Q(P)&=F_Q(R)-F_Q(P)+c_Q+r_Q(P).
\end{aligned}
$$

The coefficients at $O$ matter. Without them the uncorrected expression
would give $10ab$ on each exceptional edge.

CM permutes the full group and multiplies $x$ by a nontrivial cube root
$\beta$. Therefore $\sum_P x(P)=0$. The complete period follows directly.

$$
\boxed{w_Q=Nc_Q-20ab.}
$$

For $E:y^2=x^3+3$ over $\mathbb F_{79}$, $N=97$, $Q=(25,67)$, we
obtain $Z(Q)=59$ and $w_Q=17$. No cycle sum enters this calculation.

For the normalized potential $g_Q(O)=0$, $g_Q(P+Q)-g_Q(P)=Nk_Q(P)-w_Q$,
subtract the computable term $N(F_Q(P)-F_Q(O))$. The remaining increment is

$$
\boxed{6bN x(P)-20ab\big(N I(P)-1\big).}
$$

On the marked curve at $P=4Q$, the computable term is 62 and the
full value is 49 modulo 79. The difference 66 is the residual potential.
Simultaneous CM rotation of the step and point scales this residual
increment by $\beta$, just as it scales $k$. Such rotations supply no
independent equation for it.

## An exact combination of three chords

At the **same** current $P$, observe chords to $P+Q,P+2Q,P+3Q$.
The walk still advances by $Q$ at every tick. Set $T_d=dQ=(a_d,b_d)$
and define

$$
B_d(P)=\sum_{i=0}^{d-1}F_{T_d}(P+iQ).
$$

Sliding the sum one position yields
$B_d(P+Q)-B_d(P)=F_{T_d}(P+dQ)-F_{T_d}(P)$.
The residual terms for all three strides share the same two functions
$x(P)$ and $NI(P)-1$. Kill their coefficients by choosing weights

$$
\sum_d \lambda_d b_d=0,\qquad
\sum_d \lambda_d a_d b_d=0.
$$

Take $(\lambda_1 b_1,\lambda_2 b_2,\lambda_3 b_3)$ proportional to
$(a_2-a_3,a_3-a_1,a_1-a_2)$. Two distinct strides with nonzero
ordinates and distinct abscissae cannot achieve this cancellation.
Normalize $\lambda_1=1$. Then

$$
\begin{aligned}
H(P)&=N\sum_{d=1}^3\lambda_d(B_d(P)-B_d(O)),\\
H(P+Q)-H(P)&=\sum_{d=1}^3\lambda_d\big(N k_{T_d}(P)-w_{T_d}\big).
\end{aligned}
$$

Consequently the centered sum of this combined observation over any
forward arc is simply $H(R)-H(P)$. In the formula for $H$ each shifted
slope primitive occurs through $Z(P+iQ)-Z(iQ)=Z(P)+m(P,iQ)$.
The implementation calls $Z$ **once** per point and uses a fixed number
of local additions and slopes. Given the group order, this costs
$O(\log N)$ group and field operations and constant auxiliary field storage.

On the marked curve $\lambda=(1,58,7)$ and $H(4Q)=50$. This observable
takes 59 distinct values on 97 points. Its purpose is to integrate a
specific combination. All cancellation rows annihilate the same two
coefficient columns. Combining those rows cannot isolate stride one,
whose coefficient on $x(P)$ is nonzero. The original single-stride
residual and the six integer components remain open.

## Checks

The full test checks the slope identity for every ordered pair on the
marked curve and on 21 additional twist representatives below 200
(237,525 control pairs). The five excluded models from note 96 had
$N=p$, where division by $N$ fails. It also verifies the edge decomposition,
the period and the combined potential on complete cycles, including the
larger orders 571, 967, 1,951 and 4,111. On the order-4,111 example the
coordinate-only call at $(1391,1842)$ with $Q=(2,1083)$ gives $H=3444$
and $w_Q=1380$ over $\mathbb F_{4003}$. The reference walks are tests
and are skipped by `--example`.
