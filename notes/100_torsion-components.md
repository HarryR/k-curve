# The five translated abscissae before and after tracing

Run [the exact checks](100_code/split.py) with
`python3 -Werror -m notes.100_code.split`. We split the two corrections
in [note 99](99_doubling-and-cm.md). The key distinction is between
Frobenius conjugacy of the readings at one point and cancellation of
their **periods** after a complete circuit.

Use $E:y^2=x^3+b$ over $\mathbb F_p$, $p>3$, $p\equiv1\pmod3$, with
the full rational group of prime order $N\ge7$, $N\ne p$.
Fix a generator $Q$. We observe $x(O)=0$ on the base walk.
Put $\phi(x,y)=(\beta x,y)$, $\tau=1-\phi$ and $\pi=\mathrm{Frob}_p$.

## 1. Two splitting fields, five labels

Choose $r^3=-b$ and $s^2=b$. Both polynomials are irreducible over
the base field because a root would give rational two- or three-torsion.
Use the toolkit's `Fq` and `ExtensionCurve` with these polynomials as
moduli. Write $\kappa=(-b)^{(p-1)/3}$. Then $r^p=\kappa r$ and $s^p=-s$.

| Kernel | Nonidentity points | Frobenius | CM |
|---|---|---|---|
| $[2]$ | $T_j=(\kappa^j r,0)$, $j=0,1,2$ | Cycle $j\mapsto j+1$ | Multiply first coordinate by $\beta$ |
| $\tau$ | $S_+=(0,s), S_-=(0,-s)$ | Exchange signs | Fix each point |

For a label $T$, put $f_T(P)=x(P+T)$. For a rational input,
$f_T(P)^p=f_{\pi T}(P)$ and $f_{\phi T}(\phi P)=\beta f_T(P)$.
Also $f_T(-P)=f_{-T}(P)$. The three cubic readings stay fixed under
point negation. The two quadratic readings exchange.

### Read the individual components without an extension-field inversion

The point addition law gives $x(P+T_0)=r+3r^2/(x-r)$. Rationalizing
the denominator gives

$$
f_{T_0}(P)=c_0+c_1r+c_2r^2,
\qquad (c_0,c_1,c_2)=
\left(-\frac{3bx}{y^2},\ 1-\frac{3b}{y^2},\ \frac{3x^2}{y^2}\right).
$$

For the second kernel $x(P+S_+)=(y-s)^2/x^2-x$, so

$$
f_{S_+}(P)=d_0+d_1s,
\qquad(d_0,d_1)=\left(\frac{2b}{x^2},-\frac{2y}{x^2}\right).
$$

At $O$ use $(0,1,0)$ and $(0,0)$. Substitute $\kappa^j r$ or $-s$
to obtain the remaining labels. These five base-field coefficients
contain all five readings. The script checks them against independent
point addition over both extension fields.

| Component | Multiplier on replacing $P$ by $\phi P$ | Under $P\mapsto-P$ | Retained by trace |
|---|---:|---:|---|
| $c_0$ | $\beta$ | $+$ | $3c_0$ |
| $c_1$ | $1$ | $+$ | No |
| $c_2$ | $\beta^2$ | $+$ | No |
| $d_0$ | $\beta$ | $+$ | $2d_0$ |
| $d_1$ | $\beta$ | $-$ | No |

The sign in $d_1$ is enough to orient the observation. At affine
points $y=-bd_1/d_0$ and $x=(y^2-b)d_0/(2b)$. The pair $(0,0)$ tags
the identity. The cubic coefficients alone recover $x=c_0/(c_1-1)$
on affine inputs. Tracing both groups removes the sign. In fact the
two nonzero traces determine $x$ since $x^2=4b/(2d_0)$ and
$3c_0=-9bx/(x^3+b)$, with $x^3$ constrained by $x^2$.
Equivalently the two possible signs of $x$ from $x^2$ cannot give the
same cubic trace, since that would force $2b=0$.

## 2. Recombining by trace

Adding the Frobenius conjugates cancels all nonconstant basis terms.

$$
\begin{aligned}
\sum_j f_{T_j}(P)&=3c_0=4x(2P)-x(P),\\
f_{S_+}(P)+f_{S_-}(P)&=2d_0=(1-\beta)^2 x(\tau P)-x(P).
\end{aligned}
$$

The formulas hold at $O$ with the convention above. Summing each
reading on the forward walk from $O$ to $P=mQ$ means including the
sources $O,Q,\ldots,(m-1)Q$. By linearity the recombined totals are
$4U_{2Q}(2P)-U_Q(P)$ and $(1-\beta)^2U_{\tau Q}(\tau P)-U_Q(P)$.
The script compares these against direct sums on the transported walks.

### Worked example

For $p=79$, $b=3$, $Q=(25,67)$ we have $\beta=55$, $\kappa=23=\beta^2$.
Frobenius moves forward one cubic label and CM moves backward one.
At $P=4Q=(39,25)$ the tuples below are coefficients in the respective
power bases. The second column measures the outgoing edge at $P$.
The third sums the four preceding edges.

| Label | At $4Q$ | Accumulated to $4Q$ |
|---|---|---|
| $T_0$ | $(5,70,14)$ | $(33,68,30)$ |
| $T_1$ | $(5,30,59)$ | $(33,63,70)$ |
| $T_2$ | $(5,58,6)$ | $(33,27,58)$ |
| **Cubic trace** | **15** | **20** |
| $S_+$ | $(24,37)$ | $(54,75)$ |
| $S_-$ | $(24,42)$ | $(54,4)$ |
| **Quadratic trace** | **48** | **29** |

This gives the previous doubling correction $4\cdot67-11=20$ modulo
79. At $-4Q=(39,54)$, the last two **local** rows exchange places.
The traces are still 15 and 48.

## 3. The full-turn vector is visible before tracing

For either kernel and $T$ nonrational define
$W_T=\sum_{P\in E(\mathbb F_p)}x(P+T)$. There is a direct formula

$$
\boxed{W_T=x((\pi-1)T).}
$$

Indeed, as functions of a variable $R$, compare
$\sum_P x(R+P)$ and $x(\pi R-R)$. The kernel of $\pi-1$ is the
rational group. Both functions are invariant under rational translation,
so it suffices to check the poles at $O$. In the local parameter
$t=-x/y$, Frobenius has parameter $t^p$ and negation has parameter $-t$.
The formal group law gives $t(\pi R-R)=-t+O(t^p)$.
As $x$ has pole order two and is even, $x(\pi R-R)-x(R)$ tends to
zero for $p>3$. The remaining translated terms at $O$ sum to zero
because CM permutes the nonzero rational points and scales their
abscissae by $\beta$. The difference has no poles and vanishes at $O$.

For $T_j$, subtracting a two-torsion point is the same as adding it.
The sum of two distinct nonzero two-torsion points is the third.
For $S_+$, $\pi S_+-S_+=-2S_+=S_+$, of abscissa zero. Hence

$$
(W_{T_0},W_{T_1},W_{T_2})=(\kappa^2r,r,\kappa r),
\qquad (W_{S_+},W_{S_-})=(0,0).
$$

On the marked example the first triple is $(55r,r,23r)$. Each of
these three readings changes after one turn. Their sum is zero.
In the five coefficient coordinates **only $c_1$ has nonzero period**.

The forward prefix to $4Q$ has cubic coefficients $(33,68,30)$.
After another turn these become $(33,44,30)$, and the recombined value
is still 20. For a closed nearest-neighbor walk assign $c_1(P)$ to
$P\to P+Q$ and its negative to the reverse of that edge. The signed
sum times $\kappa$ counts the observed turns modulo $p$, since
$\kappa\kappa^2=1$. Reversing the walk must use the original forward
source for each edge. The code checks both orientations and a backtrack.
The endpoints alone cannot determine this sum.

## 4. Hurwitz actions on the labels

We encode permutations of the labels, separately for each field-basis
coefficient. Use integer representatives for that coefficient across
the cubic labels and write $q=a i+b j+c k$. For
$\omega=(-1+i+j+k)/2$, conjugating by $\omega$ gives
$\omega q\bar\omega=b i+c j+a k$. This implements the Frobenius
shift of the label list. The trace is the sum along the $(1,1,1)$
axis, reduced modulo $p$. For two labels encode the coefficient pair
as $(a+b)i+(a-b)j$. Conjugating by $i$ fixes the sum and negates the
difference. Both actions were checked using actual Hurwitz products
for every local observation and accumulated prefix on the marked curve.
This encodes the label actions. Extension-field multiplication stays
in the toolkit's finite fields.

## 5. How much does tracing discard?

For each model, first hold the generator fixed and count distinct
readings for prefixes of length $0,\ldots,N-1$ starting at $O$.

| Reading | Marked cycle | Sum of distinct counts over 21 models |
|---|---:|---:|
| Possible prefixes | 97 | 1,881 |
| Both traces | 93 | 1,833 |
| Cubic labels only | 97 | 1,879 |
| Quadratic labels only | 96 | 1,833 |
| All five coefficients | 97 | 1,881 |
| All except $c_1$ | 96 | 1,859 |
| Centered five coefficients | 97 | 1,881 |

Centering subtracts $jW/N$ from a length-$j$ prefix, so the centered
function is periodic. For the local readings alone on the marked
cycle the two traces distinguish 49 positions and the split readings
distinguish 97.

We repeated the split-prefix test for all 1,860 nonzero generator
choices across the 21 prime-order models from note 99. In each case
all prefix lengths below one circuit were distinct for every fixed
start, both raw and centered. To test every start, compare the prefix
values at each pair of positions in cyclic order. Their difference can
change only by one period when the start crosses between them. For
centered values the period is zero. These comparisons keep the start
and generator fixed within each test. They establish no universal
injectivity theorem or identification across different walks.

## 6. Evaluation cost

Both the local coefficient formulas and the period formula avoid a
cycle scan. A general prefix remains an accumulated observation.
For example, even a single centered label has no low-degree rational
primitive in the ordinary point coordinates. Suppose $F$ with total
pole degree $D$ fits its centered prefixes on all $N$ rational inputs.
Then $F(P+Q)-F(P)-f_T(P)+W_T/N$ has at least $N$ zeros. It cannot
vanish identically, since summing over the $N$ translates would leave
a double pole at $-T$ from the translated abscissae. Its pole degree
is at most $2D+2$, giving $D\ge\lceil(N-2)/2\rceil$. This is a degree
bound, leaving the complexity of high-degree short circuits open.
