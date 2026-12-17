# Which frequencies carry the additive difference of a transposition?

[Two-register actions](../AUTOS.md#columns-and-the-six-products) ·
[Triangle phases](66_joint-fourier-phase-on-additive-triangles.md) ·
[Point differences](238_matched-pairs.md#what-accumulates-along-an-affine-walk) ·
[Checks](249_code/check.py)

Keep both inputs to the transfer difference free. **Only three of the
$q+1$ projective frequency directions can contribute.** Fixing one
input or doubling folds those directions onto one line. On six of the
eight directed matched toys, every nonzero frequency on that line
survives. Both statements concern the additive point difference before
applying a nonlinear reading.

## A local measurement

Let $E,F$ have distinct prime orders $q,p$ respectively, in either
direction of a matched pair. Use the point part $T:E\to F$ of
[the encoder](../draft/cm_transfer.py) without a tag. Put

$$D(P,R)=T(P+R)-T(P)-T(R).$$

For a supplied step $U$ take four readings, with $Z=P+R$,

$$
\begin{aligned}
&D(P+U,R+U)-D(P+U,R)-D(P,R+U)+D(P,R)\\
&\qquad=T(Z+2U)-2T(Z+U)+T(Z).
\end{aligned}
$$

The two individual inputs cancel. The remaining signal depends only
on their sum. Consequently a shift $(P,R)\mapsto(P+V,R-V)$ leaves
this measurement unchanged. Taking one more difference in that
direction annihilates it. For $V=U$, six readings suffice after
cancellation. With $D_{ij}=D(P+iU,R+jU)$ the identity is

$$D_{01}+D_{12}+D_{20}=D_{02}+D_{10}+D_{21}.$$

These calculations use signed points. A common CM turn simply turns
the equality. Forgetting orientations separately before adding would
discard information required by the calculation.

## Summing along a direction without walking it

For a nonzero pair $(a,b)$ modulo $q$ let $X$ range over $E$.
The entire unweighted sum has the closed form

$$
\sum_X D(P+[a]X,R+[b]X)=
\begin{cases}
 -[q]T(P) & a=0,\\
 -[q]T(R) & b=0,\\
 [q]T(P+R) & a+b=0,\\
 O & ab(a+b)\ne0.
\end{cases}
$$

Each of the three arguments advances with one of the speeds
$a,b,a+b$. A nonzero speed permutes the source, and opposite
points cancel since $T$ is odd. A zero speed repeats a fixed
point $q$ times. The factor $q$ acts invertibly on $F$ because
its order is $p\ne q$. Thus $q-2$ directions give zero universally.
For each exceptional direction the result needs at most one
transfer and one scalar multiplication. This elimination uses a
complete, equally weighted line. A restricted sphere need not
contain any such line.

## The three directions

The point group $F$ is a one-dimensional vector space over
$\mathbb F_p$. Extend scalars to $K=\mathbb F_{p^d}$ for
$d=\operatorname{ord}_q(p)$ and choose $\zeta$ of order $q$ there.
This is a formal Fourier transform of point values in
$F\otimes_{\mathbb F_p} K$. It requires no choice of a scalar label
for any target point. It does not give a cheap algorithm for evaluating
an extension-valued coefficient.

For source mark $A$ write $T_x=T([x]A)$, with $x$ modulo $q$.
Use normalized transforms with kernel $\zeta^{-ax}$ in one variable
and $\zeta^{-ax-by}$ in two. Since $q$ is invertible in $K$,

$$
\widehat D(a,b)=
{\bf1}_{a=b}\widehat T(a)
-{\bf1}_{b=0}\widehat T(a)
-{\bf1}_{a=0}\widehat T(b).
$$

For the first term change variables to $x+y,y$. The sum over $y$
vanishes unless $a=b$. The other two terms each omit one variable.
Oddness of $T$ kills the origin. Thus if $s$ nonzero frequencies
survive in $T$, exactly $3s$ survive in $D$ out of $q^2$ slots.
All three lines use the **same** coefficients, with known signs.
A change of input basis $M$ moves the lines of $D\circ M$ by $M^t$.
The full projective nonsplit torus of [note 204](204_signed-products.md)
visits all $q+1$ directions. Only three can meet the support away
from zero. This sparsity follows from the addition formula for any
odd transfer.

The four-reading measurement above multiplies the spectrum by
$(\zeta^{au}-1)(\zeta^{bu}-1)$ for $U=[u]A$. For $U\ne O$ this
kills both axes and keeps every occupied nonzero diagonal frequency.
Equivalently, for an additive aggregate with scalar weights $w(x,y)$
only its row sums, column sums and sums over $x+y=z$ can contribute.
If all three sets of sums vanish, the entire aggregate is zero.
This test saves work when those sums are known structurally.

## What a single walk sees

For increment and doubling use $I_x=D([x]A,A)$ and
$H_x=D([x]A,[x]A)$. At $a\ne0$,

$$
\widehat I(a)=(\zeta^a-1)\widehat T(a),\qquad
\widehat H(a)=\widehat T(a/2)-2\widehat T(a).
$$

Here $a/2$ uses the inverse modulo $q$ and the coefficient 2 acts
on the target. At zero, $\widehat I(0)=-T(A)$ and $\widehat H(0)=O$.
Increment keeps exactly the nonzero support of $T$. Doubling compares
two frequencies, so its support requires a separate check.

For any of $L=T,H$, Frobenius acting on the coefficient field gives
$\widehat L(pa)=\operatorname{Frob}_p(\widehat L(a))$.
For a signed CM unit acting by $u$ on the source and the corresponding
inverse turn $v$ on the target, $L_{ux}=vL_x$. Hence
$\widehat L(ua)=v^{-1}\widehat L(a)$. Both operations preserve
nonvanishing. The nonzero frequency orbits therefore have size

$$m=|\langle p,\mu_6\rangle\bmod q|=\operatorname{lcm}(d,6).$$

After accounting for the six CM orientations, Frobenius alone joins
$m/6$ frequency classes. The number of possible orbits is $(q-1)/m$.
The point tests $T(A)\ne O$ and $H(A)\ne O$ certify that each
spectrum occupies at least one orbit since both functions vanish at
the identity. No Fourier coefficients have to be computed for this
certificate.

| Matched toy | Direction | Source order $q$ | $d$ | Orbit size $m$ | Possible orbits |
|---|---|---:|---:|---:|---:|
| 160 | Forward | 366811 | 61135 | 366810 | 1 |
| 160 | Reverse | 365611 | 365610 | 365610 | 1 |
| 192 | Forward | 81517 | 20379 | 40758 | 2 |
| 192 | Reverse | 81799 | 40899 | 81798 | 1 |
| 224 | Forward | 530599 | 530598 | 530598 | 1 |
| 224 | Reverse | 529237 | 529236 | 529236 | 1 |
| 256 | Forward | 207312577 | 69104192 | 207312576 | 1 |
| 256 | Reverse | 207327247 | 9872726 | 29618178 | 7 |

In the six one-orbit rows, $T,I,H$ each have all $q-1$ nonzero
frequencies. The two other rows give lower bounds of $m$ each.
A single orbit can require a coefficient in a large extension.
Orbit counts alone do not bound computation time.

## Where the distinction matters

For a nontrivial complex additive character $\chi$ of $F$, writing
$g(x)=\chi(T_x)$ gives $\chi(D)=g(x+y)\overline{g(x)g(y)}$.
The three spectra now convolve. The three-line support theorem
applies before this character is taken.

In fact each one-dimensional complex character reading of $I$ or
$H$ on these toys has all $q$ frequencies. The values lie in
$\mathbb Q(\zeta_p)$. A primitive $q$th root still has degree $q-1$
over that field, since the compositum has degree
$(p-1)(q-1)$ over $\mathbb Q$. A vanishing nonzero frequency would
force the polynomial of the $q$ readings to be a multiple of
$1+X+\cdots+X^{q-1}$, hence all readings equal. The identity and
mark already disagree. A zero constant frequency would require equal
multiplicities of all $p$th roots by the same cyclotomic argument
over $\mathbb Q$, impossible since $p$ does not divide $q$.

A shift of a walk by an unknown $[k]A$ multiplies its coefficient at
$a$ by $\zeta^{ak}$ in the corresponding field. The zero pattern
cannot distinguish shifts. The local point measurement isolates a
difference, without extracting this phase. Applying the sparsity to
[note 248](248_fixed-abscissas.md) would require an additive expression
for the weighted calculation or a proof about its actual weights.

Run `python3 -B -Werror -m notes.249_code.check` from the repository
root. The script uses the existing matched toys, SymPy multiplicative
orders and 32 sampled affine triples per direction. It checks the local
identities and CM law, with a separate mark test for nonvanishing.
It builds no point index, frequency table or extension field.

## How long do two walks stay close?

The global resonance calculation in [note 08](08_lefschetz-zeta-unification.md)
leaves a different, finite question open. Fix a reading and tolerance
before starting. Does the paired trajectory stay close longer than a
trajectory with an independent start?

Even perfectly linear doubling can give exponential decay. Take a
uniform initial separation $\delta$ in turns on the real circle.
For $0<\epsilon<1/3$,
$$
\Pr\big[\|2^j\delta\|_{\mathbb R/\mathbb Z}\le\epsilon
        \text{ for }0\le j\le N\big]=2\epsilon\,2^{-N}.
$$
A separation within the tolerance has its double at distance at
least $1-2\epsilon>\epsilon$ from either adjacent integer when
represented near zero. Surviving one more step therefore requires
half the previous tolerance. This calculation uses one random start
and deterministic motion. It gives the same conditional survival
$2^{-N}$ at $\epsilon=1/4$ as independent half-probability tests.
The decay rate by itself cannot distinguish the mechanisms.

### An affine test of the existing transfer

On each target curve $y^2=x^3+b$ over the field of size $r$, use
the least nonnegative residue of $x^3/b$ divided by $r$ as a phase
$c$ in turns. This respects the six CM orientations. The choice of
circular distance on these residues is experimental. Indeed the
finite-field reading $z=x^3/b$ obeys
$z(2P)=z(z-8)^3/(64(z+1)^3)$ by the tangent formula. The resulting
real phase need not double. No point at infinity occurs on these
nonzero odd-order walks.

For a random finite source point $P$, compare $T([2^j]P)$ with
$[2^j]T(P)$ at every step $1\le j\le N$. Keep the trial exactly
when the two readings stay within a quarter turn throughout.
The control replaces only the second start by $T(R)$ for an independent
random finite $R$, fixed for the whole trial. Step zero would
automatically favour the matched start and is excluded. There are no
corrections, orientation searches or fitted offsets.

[Reproduce both runs](249_code/alignment.py) with
`python3 -B -Werror -m notes.249_code.alignment`. Totals pool the eight
directions equally. The second run uses fresh seeds and the same test.

| Depth | First paired / 32768 | First control | Repeat paired / 131072 | Repeat control | Repeat $2^{-N}$ reference count |
|---:|---:|---:|---:|---:|---:|
| 1 | 16206 | 16341 | 65495 | 65408 | 65536 |
| 2 | 8012 | 8230 | 32639 | 32524 | 32768 |
| 3 | 3936 | 4056 | 16353 | 16195 | 16384 |
| 4 | 1948 | 2078 | 8068 | 8188 | 8192 |
| 5 | 935 | 1026 | 4060 | 4098 | 4096 |
| 6 | 427 | 516 | 1956 | 2029 | 2048 |
| 7 | 213 | 265 | 982 | 985 | 1024 |
| 8 | 105 | 134 | 505 | 521 | 512 |

There is no consistent pooled survival advantage for this reading.
The controls preserve within-walk dependence. The reference column
is a comparison, with no assumption that the actual steps are
independent. This tests one metric and threshold through eight steps.
A surviving pair can still consist of different CM classes.
