# Invariants of doubling followed by rotation

[Experiment](152_code/invariant.py) · [Double covers](151_double-covers.md) · [Weighted sums](149_jacobi.md)

## Choose controls with the same motions

Set $U=2\phi$, $\tau=1-\phi$, $H=6+3\phi$ and $R=(q-1)/192$.
Use the 192-phase coordinate of note 151, measured in $H$ steps.
The earlier 594241-point example had different shifts for doubling
and $\tau$. Here both test pairs satisfy the same order and shift
conditions as the toolkit orientation on secp256k1.

| $q$ | $p$ | Equation | Mark $G$ | $R$ |
|---:|---:|---|---|---:|
| 2096449 | 2099263 | $y^2=x^3+243$ | $(1,759834)$ | 10919 |
| 2527297 | 2528527 | $y^2=x^3+243$ | $(1,799651)$ | 13163 |

The script verifies that $H$ and $\tau$ have order $q-1$, $U$
has order $R$, and the shifts of $-1,\phi,2,\tau$ are
$96,64,128,43$. Thus $U$ preserves phase and generates the whole
kernel. Since $43$ is invertible modulo 192, the points
$\tau^iG$, $0\le i<192$, represent every orbit once.

## What a single orbit tells us

For $v=x,y,xy,d$ with $d=-2y/x^2$, form
$$
S_v(P)=\sum_{j=0}^{R-1}v(U^jP),\qquad
N_v(P)=\prod_{j=0}^{R-1}v(U^jP).
$$
The invariance under $U$ follows by cyclic reindexing. These are
ordinary field operations on coordinates. Summing the curve points
themselves gives $O$, since the multiplier sum is a geometric series
with ratio $2\lambda\ne1$ and $(2\lambda)^R=1$.

Both examples give the same counts, verified on all 192 orbits.

| Reading | Distinct sums | Distinct products |
|---|---:|---:|
| $x$ | 96 | 96 |
| $y$ | 64 | 64 |
| $xy$ | 192 | 192 |
| $d$ | 192 | 192 |

Negation fixes $x$ and CM rotation fixes $y$. These symmetries bound
the first two rows by 96 and 64. On the tested pairs both bounds are
attained. Combining the two sums distinguishes all phases, since the
sign and order-three subgroups intersect only at the identity. Either
$S_{xy}$ or $S_d$ alone also suffices. There is no proof here that
the same readings avoid accidental collisions on every pair.

For instance on the second curve $S_d$ takes values $262372,2397614,
2454929$ at $G,\tau G,\tau^2G$. The values label the phases, but
their successive ratios vary. Storing the 192 calibrated values permits
decoding after one whole orbit sum. It costs $R$ samples per query
and $192R$ to build that table directly.

## An exact rotation under the norm-three action

Let $S$ be $S_d$ or $S_{xy}$. The congruence
$32\cdot43=32=96+2\cdot64\bmod192$ implies
$\tau^{32}P$ and $-\phi^2P$ belong to the same $U$ orbit.
Consequently
$$
S(\tau^{32}P)=-\beta^2 S(P).
$$
This transformation law holds even if $S$ fails to separate all
orbits. In particular the sixth power removes those six orientations.
On each example $S^6$ has exactly 32 values.

Choose a primitive 192nd root $z$ with $z^{64}=\beta$ as in note 151.
Then $z^{32}=-\beta^2$. Put $w=z^{43}$, so $w^{32}=z^{32}$. Define
$$
F(P)=\sum_{i=0}^{31}w^{-i} S(\tau^iP).
$$
Shifting the sum by one and substituting the 32-step law cancels the
two boundary terms. This gives
$$
\boxed{F(UP)=F(P),\qquad F(\tau P)=wF(P).}
$$
The experiment verifies $F(G)\ne0$ and the rotation for all phases
for both choices of $S$ on both curves. Therefore $F(P)/F(G)=z^n$
for $P=H^nG$. The inner sum can be evaluated using only the affine
group law. The outer weights use a root of unity in an extension.
The experiment uses a quartic field for both cases, although the
first pair needs only degree two.

## Where the cost remains

**Across phases.** Only frequencies $z^a$ with $a=1\bmod6$ satisfy
the 32-step law. All 32 such modes are nonzero for both sums in
both examples. A fixed linear combination of shifts by $\tau$ acts
on a mode by evaluating its coefficient polynomial at that frequency.
To isolate one rotation it must vanish at the other 31 roots.
Reducing modulo $X^{32}+\beta^2$ leaves a unique polynomial up to
scale, proportional to $(X^{32}+\beta^2)/(X-w)$. All 32 coefficients
are nonzero. This proves minimality in this single-sum linear model.

**Within a phase.** On the second curve $R=13163$ is prime and
$\operatorname{ord}_R(p)=13162$. Thus any primitive $R$th root has
all the others as Frobenius conjugates. For any of the four readings
let $V(X)=\sum_{j=0}^{R-1}v(U^jG)X^j$ over $\mathbb F_p$.
If it vanished at one primitive root, it would be a multiple of
$1+X+\cdots+X^{R-1}$. That would make its coefficients constant,
contrary to the first two measured samples. Hence every nonconstant
Fourier mode is present. An invariant weighted sum of shifts must
kill every such mode, forcing its weights to be constant even if
they lie in an extension field. Any nonzero such filter uses all $R$
positions. This argument is specific to the verified order condition.

The rotation takes $32R=(q-1)/6$ direct samples, matching the
earlier sum. Neither proof excludes nonlinear formulas, mixing
observables, or a faster way to evaluate a dense sum.

Run `python3 -Werror -m notes.152_code.invariant`. It visits all
nonidentity points on both controls. On secp256k1 it verifies **only**
the multiplier orders, phase shifts and 32-step relation. It makes
no large-curve orbit traversal or nonvanishing assumption.
