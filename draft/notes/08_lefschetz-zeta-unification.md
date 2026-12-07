# One zeta for a lattice element: the Lefschetz zeta, and what it does and doesn't unify

> **Resolved (expert; checkable claims verified).** The unifying object is the Lefschetz
> zeta of multiplication by `α`; three proposed refinements were corrected. Rests on
> [06_torus-subfield-decomposition.md](06_torus-subfield-decomposition.md) and
> [07_ramified-prime-and-tower.md](07_ramified-prime-and-tower.md); the open core stays HYPEROPS Q4.

## The object, and the real unification

For an order $\mathcal O\subset K$ (degree $r$) and $\alpha\in\mathcal O$, let $M=\times\alpha$ on
the lattice. On the torus $(K\otimes\mathbb R)/\mathcal O$ the induced map on $k$-th homology is
$\bigwedge^k M$, so the Lefschetz number is
$$L(M^n)=\sum_{k=0}^r(-1)^k\operatorname{tr}\big(\textstyle\bigwedge^k M^n\big)=\det(I-M^n)=N_{K/\mathbb Q}(1-\alpha^n),$$
and
$$Z_\alpha(t)=\exp\!\Big(\sum_{n\ge1}N(1-\alpha^n)\tfrac{t^n}{n}\Big)=\prod_{k=0}^r\det\big(I-t\,\textstyle\bigwedge^k M\big)^{(-1)^{k+1}}.$$
So `Z_α` is the **Lefschetz zeta of `×α`** (Baake–Lau–Paskūnas). *That* — the Lefschetz trace
with the exterior-power formula — is the unification: rationality, and the subset-products
$\prod_{i\in S}\alpha^{(i)}$ as reciprocal zeros/poles (subject to cancellation). It depends only
on the eigenvalue multiset; changing the order inside $K$ leaves it unchanged.

## Correction 1 — there is no circle dichotomy, only realization conditions

The "Weil $\Rightarrow$ roots on $|\cdot|=\sqrt q$, unit $\Rightarrow$ off the circle" framing was
wrong for the *full* zeta: the degree-$k$ products have radius $q^{k/2}$, so an elliptic zeta
already shows radii $1,\sqrt q,q$ (its $(1-t)(1-qt)$). The two cases are distinguished by
**realization**, not root location:

- **Toral / Artin–Mazur.** The periodic-point count is $\lvert\det(I-M^n)\rvert$ — an *absolute
  value*. For the quartic $U$, complex-conjugate factors make every $\det$ positive, so
  Artin–Mazur $=$ Lefschetz; but for $\alpha=\tfrac{1+\sqrt5}2$, $N(1-\alpha)=-1$ while there is
  one fixed point (verified). Hyperbolicity needs **every** eigenvalue off the unit circle
  (Salem numbers have conjugates on it). Entropy $=\sum_i\log\max(1,|\alpha^{(i)}|)=\log$ Mahler
  measure of the *characteristic* polynomial.
- **Weil $q$-number.** The exact condition is that the eigenvalue multiset occurs as Frobenius on
  $H^1$ of an abelian variety $A/\mathbb F_q$; then $\det(I-M^n)=\#A(\mathbb F_{q^n})$ and `Z_α` is
  the *full* $Z(A,t)$. Honda–Tate's characteristic polynomial can be a **power** of the minimal
  polynomial, so the norm in $\mathbb Q(\alpha)$ can supply **too few copies** — a multiplicity
  caveat the norm alone misses.

## Correction 2 — the tetration bridge is at the level of the ideal, not the denominator

The germ is $g_\lambda(v)=\lambda(e^v-1)$ (not the literal $e^z$, whose fixed-point multiplier is
forced, $e^a=a$). Its normalized Schröder series $S(v)=v+\dots$, $d_k=k!\,[v^k]S$, obeys
$$(1-\lambda^{k-1})\,d_k=\sum_{m<k}\textstyle{k\brace m}\lambda^{m-1}d_m.$$
The honest bridge is the **principal ideal** $(1-\alpha^j)$: for a prime $\mathfrak p$,
$\mathfrak p\mid(1-\alpha^j)\iff\alpha^j\equiv1\pmod{\mathfrak p}$, so the *same ideal* that is the
finite fixed-point cokernel detects a **resonance mod $\mathfrak p$** in the degree-$(j{+}1)$
equation. Its norm $N(1-\alpha^j)$ gives the quotient size and the **candidate** primes; but the
numerator decides survival — HYPEROPS reports $2$ in the denominator of $d_4$, gone from $d_5$.

Decisive: $N(1-U^3)=52=2^2\cdot13$, while the integer denominator of $4!\,c_4$ is $26=2\cdot13$
(HYPEROPS §10.8) — the norm **over**counts. And the **linear-germ test**: replace $g_\lambda$ by
$\lambda v$; the lattice zeta and every $N(1-\alpha^j)$ are unchanged, yet $S(v)=v$. *The zeta
alone cannot recover the Schröder coefficients* — the multiplier supplies the resonances, the
**nonlinear** germ supplies the coefficients. So tetration is **not** an archimedean local factor
of `Z_α`; the two meet only at the resonance ideal.

## Correction 3 — pairings come from lattice duality, not from the circle

The Weil pairing is Cartier/torsion duality $A[m]\times A^\vee[m]\to\mu_m$; a principal
polarization identifies $A^\vee\cong A$, and Frobenius acts on the target by $\xi\mapsto\xi^q$ —
*that* gives the spectral partner $q/\alpha$ and the embedding degree $\operatorname{ord}_m(q)$.
The implication runs from geometric duality + Frobenius-compatibility to the spectral symmetry;
absolute values alone build no pairing. And **hyperbolic units pair too**: $\times(2+\sqrt3)$ on
$\mathbb Z[\sqrt3]$ is $\left(\begin{smallmatrix}2&3\\1&2\end{smallmatrix}\right)$, $\det=1$
(verified), so it preserves the area form and $(x,y)\mapsto e^{2\pi i\det(x,y)/m}$ is a perfect
invariant pairing on $(\mathbb Z/m)^2$ — off-circle eigenvalues *and* a roots-of-unity pairing at
once. A pairing is supplied by the **lattice carrying an alternating form** (det 1), the germ/tower
an additional choice; the codifferent normalizes the trace-dual. Both $2$ and $3$ ramify in
$\mathbb Q(\zeta_{12})$; the tower singles out $3$ separately, and its interaction with Frobenius
is open (HYPEROPS Q4).

## The strongest common statement

The robust unification is at the level of the **principal ideal $(1-\alpha^j)$**: it simultaneously
*presents the lattice cokernel* (the Lefschetz/fixed-point quotient, whose norm is $N(1-\alpha^j)$)
*and detects exactly where the degree-$(j{+}1)$ Schröder equation becomes resonant after reduction*.
This holds beyond the quartic and survives denominator cancellation. Everything else — the Weil vs
toral realization, the tetration coefficients, the pairing — needs data the ideal/zeta does not
carry (the abelian variety, the nonlinear germ, the lattice form). The Lefschetz zeta is the shared
skeleton; it is not a single theorem swallowing all three.
