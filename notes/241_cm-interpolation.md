# Can the CM action reduce the interpolation in Section 7?

[Why the nodes run out](240_code/asymptotic-crux.md) · [Note 240](240_relation-and-gaussian-lattices.md) · [Reproduce the checks](241_code/check.py)

**[Extension degree and cost](#10-where-does-the-extension-degree-reach-its-minimum)** · [Plot](241_code/frontier.svg) · [Hidden powers of $Y$](#11-which-powers-of-y-are-hidden)

On the ten toy models, three radix levels minimize the peak node
count while one level minimizes the planned frequency combinations.
The asymptotic time calculation has its own minimum.

## Three proposals for the split prime-order family

**[The $\sqrt6$ calculation](#9-does-the-shorter-chain-give-the-square-root-of-six-bound)**
uses the shorter annihilator alone. It includes a worked column
transformation, a conditional asymptotic bound and the cost of
the extra ordinate branches on the ten toy models.

| Isolated question | Outcome |
|---|---|
| [Can we use $\pi-1$ directly?](#6-can-the-shorter-annihilator-support-the-same-relation-test) | The two-direction Ward sum passes the hit and miss tests. Only one direction contributes quotients in each summand. |
| [Do hexagonal digits isolate a minimum?](#7-does-the-eisenstein-norm-isolate-a-digit-expansion) | Boundary ties break the direct argument. Shifted centers restore a gap for a fixed lattice integer. |
| [Can we cap the shell cutoff at $hB$?](#8-is-the-gaussian-shell-cutoff-linear-in-the-radix) | Two rational rank certificates exclude this bound. The general growth rate remains open. |

[Review of notes 00–240](241_code/prior-notes.md) records which earlier work bears on these questions. Each experiment changes one part of the manuscript. None measures an end-to-end running time.

## Interpolation experiments

On the ten split $j=0$ models, an alternative
rational shell certificate removes both occurrences of extra $p$-adic
precision. Regrouping the truncated powers reduces the largest required
residue extension degree from 13 to 9. Neither change makes a single
group fit its base field. The CM action does give a controllable
three-way split of the **index** in the relation sum. The obstruction
to using it on the **interpolation variable** occurs already in the
equation of the moving curve.

These are separate experiments against the December 16 source. Keep
$q=p^m$ for field cardinality, $M$ for the odd annihilator and $r$ for
the base order. The numerical cohort has $m=1$ and $M=r$ prime.
It consists of the ten [certified models](240_code/toy.py) with
$128<p<256$, $p\equiv1\bmod6$ and $r\ne p$. This includes multiple
twists and both directions of companion pairs. The calculations below
use no identification of one curve's points with the other's.

~~~sh
python3 -IBS notes/241_code/check.py --sphere 0 2 5
python3 -BS -m unittest discover -s notes/241_code
~~~

The arguments are center, free digit count and squared length.
The query matches [note 240's grouped calculation][grouped]. The
manuscript would handle every model by its small-order rule. Here
we construct the specified groups directly. There is no walk over
multiples, sphere enumeration, fitted scalar table or node array.

## 1. Can we remove the extra digit of precision?

[Note 239][weights] gives two certificates for the same width-two
Gaussian identity. One needs division by three and the other has
integral coefficients. This suggests a question about the linear
system in [Section 6][shells]. Does the denominator come from the
functional on the product space, or from extending it to the ambient
coefficient space by setting every free weight to zero?

Let $A$ have as rows the retained shell products through the stated
cutoff $H$. We need $Ac=\mathbf1$. The original solve gives $c=w/d$.
Choose the first free column $f$. Set $v_f=1$, all other free
coordinates of $v$ to zero and solve on the same pivots with right
side $-A_f$. Then $Av=0$. Every $c+\tau v$ works over $\mathbb Q$.

Write this family as $(a+\tau b)/L$ using a common denominator.
For each input prime $p\mid L$, solve

$$a_j+\tau b_j\equiv0\pmod{p^{v_p(L)}}\qquad\text{for every }j.$$

One unit $b_j$ determines a candidate. Combine compatible prime-power
conditions by CRT and check every coordinate after cancellation.
The [check](241_code/check.py) tries this one direction only. It
retains the original certificate if the test fails. A failure would
leave the other free directions open.

| Width 11 at radix 17 | Original | With one free coordinate |
|---|---:|---:|
| Cutoff $H$ | 4,238 | 4,238 |
| Product rank | 162 | 162 |
| $c_{162}$ | 0 | 87 |
| Reduced common denominator | 154,710,168,820 | 189,828,428 |
| $M_0$ for $p=163$ | 26,569 | 163 |

The affected groups have slopes $(1,1)$ on $b=2,3$ over
$\mathbb F_{163}$. The [shell builder](240_code/shells.py) checks the
new integer identity on every retained product, with the same full
dependence checks used for the old weights. All 138 groups now admit
$M_0=p$ in this experiment. The default solver in note 240 is unchanged.

This reduces the coefficient precision. Both rings still have 162
available nonzero residues at $p=163$. The experiment leaves the
shell cutoff, geometric bounds and node count fixed. The smaller
vanishing bound in [note 239][valence] is a separate possible change
to the digit bounds.

## 2. How much of the degree comes from the positive shifts?

In the [original construction][positive] each nonzero coefficient
of each unit exponent gets a pair of degree-$K$ representatives.
Even powers of a constant can be charged $3KJ_0$ in this bound.
Here is a different ordinary polynomial with the same required
truncation. Keep the chain, shared lifts, $K$, signed support and
$E_*$ fixed. All series identities below take place in
$R[t]/(t^{K+1})$.

**Collect equal monomials first.** Write the exponent of unit $V_j$
as $\sum_P a_{jP}P(z)$ in the manuscript's integer-valued basis.
Leave the external constant bases at the node, where their signed
powers can use the same positive shifts as $\lambda^E$. For the
remaining units form

$$U_P=\left[\prod_j V_j^{a_{jP}}\right]_K.$$

The basis term $P=1$ contributes one common factor. For each other
active $P$, use bounds $L_P\le P(z)\le H_P$ valid on the full
quadratic constraints, including either side of every difference.
Set $s_P=1-L_P$. With $w(z)$ collecting the signed cleared weights
and the external constant powers, interpolate the ordinary polynomial

$$
T(t)=\sum_z w(z)t^{E(z)}
             \prod_{P\ne1} U_P(t)^{P(z)+s_P}.
$$

Keep differences together when defining $T$. At a unit node expand
them as in Section 7. Every exponent of a representative is at least
one, so even a zero node value causes no division. Off-support terms
still cancel. After interpolation restore the common factor

$$
F=\left[U_1\prod_{P\ne1} U_P^{-s_P}\right]_K,\qquad
[FT]_K=D_{\rm w}H_{\rm can}\pmod{t^{K+1}}.
$$

Here an absent $U_1$ is one. The equality follows term by term since
every $U_P$ has invertible constant coefficient. No inverse at a
scalar node is needed. Restore $F$ **before** dividing low
coefficients. The ordinary high coefficients of $T$ can differ from
those of $\widehat H$. The new bound is

$$
N'=1+E_*+K\sum_{P\ne1}(H_P-L_P+1).
$$

For scalar digits use $d_i=\lfloor\sqrt J\rfloor$, and for all
other variables use the original $d_i=C$. The spans are $2d_i+1$
for $z_i$, $1+d_i(d_i+1)/2$ for $\binom{z_i}{2}$ and $2d_i d_j+1$
for $z_i z_j$. This matters because [the exponent forms][forms]
multiply an angle by an affine scalar index. A scalar digit at
energy five has magnitude at most two even when the angle bounds
are large. The explicit $t^E$ retains its own bound throughout.

| Relative degree $d_{\min}$ | Original $N$ | Regrouped $N'$ |
|---:|---:|---:|
| 6 | 0 | 2 |
| 7 | 0 | 4 |
| 8 | 4 | 93 |
| 9 | 2 | 39 |
| 10 | 0 | 0 |
| 11 | 77 | 0 |
| 12 | 50 | 0 |
| 13 | 5 | 0 |

Each column counts 138 groups once across ordinate branches.
For each group take the least $d$ with $p^d-1\ge N$, using its
own $p$ and substituting $N'$ in the second column.
The smallest $N'$ is $46\,611\,032\,064\,666$. The largest is
$4\,989\,314\,953\,057\,019\,766$. These are sufficient bounds
computed from the forms. They do not measure actual polynomial
degrees, node work, or a new asymptotic constant.

The [bounded interpolation test](241_code/test_regrouping.py) uses
the two signed indices from [note 240's lift test](240_code/test_lifting.py).
It splits the unit across two bases, interpolates the regrouped
polynomial and restores the common inverse through degree two.
The recovered coefficients agree for denominators $1,p,2p^2$ on
every field in the cohort. This checks the order of operations
independently of the large symbolic budgets.

## 3. Which character does the relation weight carry?

[Notes 36](36_cm-orbit-quotient-is-the-y-line.md) and
[48](48_mu6-dft-bridges-per-point-to-sextic.md) suggest retaining
the characters before quotienting a point. Apply that idea to the
[actual chain summand][gate] on $y^2=x^3+b$. For $u\in\mu_6$ let
$\rho_u(x,y)=(u^2x,u^3y)$. Rotate **both** input points. With
$v=(i,-1)$, $e=(1,0)$, write

$$
D_v=v_1^2-v_1v_2+v_2^2=i^2+i+1,\qquad
D_{av+ce}=a^2D_v+ac(2i+1)+c^2.
$$

This is exactly the Eisenstein norm in [note 228][rotation].
The [confluent determinant][net] gives $W_v$ weight $D_v-1$.
Indeed with $m_j=|v_j|$, $l=\sum m_j$, the columns contribute
$l(l+1)/2-1$. Taking confluent coefficients and restoring the
ordinate factors contributes $\sum_j\binom{m_j}{2}$. Subtract
$2m_jm_k$ for each equal-sign pair in the denominator. The result
is $D_v-1$. At zero the scaling identity holds since $W_0=0$.
The regular quotient $C_{b_j,v}$ has weight $(b_j^2-1)D_v$ by
$W_{b_jv}=W_v C_{b_j,v}$ on the generic curve and regular
specialization, including the zeros.

Let $0=A_0<\cdots<A_t=M$ be the chain endpoints and put
$S_1=\sum_{h=1}^t A_h$, $S_2=\sum_{h=1}^t A_h^2$. Use the
product form $C_{M,v}W_{Mv+2e}\prod_{h=1}^{t-1}W_{A_hv+e}^2$.
Adding weights gives

$$
\Omega_{\rho_u P,\rho_u Q}(i)=u^{\chi(i)}\Omega_{P,Q}(i),\qquad
\chi(i)=(2S_2-1)(i^2+i+1)+2S_1(2i+1)+3\pmod6 .
$$

The same exponent holds for **each** link before summation.
For consecutive endpoints $a,b$ the quadratic terms use
$(b-a)^2+(a+b)^2=2a^2+2b^2$. The linear terms restore $2(a+b)$.
This lets us check the rule even where the full sum cancels.

The exponent is even and depends only on $i\bmod3$. Modulo three
the three readings in order are

$$
(2S_2-1+2S_1,\quad 0,\quad 2S_2-1-2S_1).
$$

They are distinct exactly when $S_2\equiv2$ and $S_1\ne0\bmod3$.
Here is the classification for the original chains. Entries are
exponents modulo **six**, before any test of the relation.

| $(\chi(0),\chi(1),\chi(2))$ | Models $(p,b)$ |
|---|---|
| $(4,0,2)$ | $(139,2),(181,18)$ |
| $(0,0,0)$ | $(163,2),(211,2),(211,29)$ |
| $(0,0,4)$ | $(163,3)$ |
| $(4,0,0)$ | $(199,3),(223,5),(229,6),(241,13)$ |

### A bounded chain choice that separates all three classes

The [odd-link identity][gate] allows a choice. Suppose $Y\ge7$,
$3\nmid Y$ and $M\ge Y$. Take one link $cY^h$ with $h\ge1$,
put $Y^h$ first, and for $c>1$ include another $Y^h$ and
$(c-2)Y^h$. Keep the remaining links. Compute $S_1,S_2$ on this
chain and set $\delta=2-S_2\bmod3$. Insert one of the following
lists of interior endpoints inside the first link, in units of
$Y^{h-1}$.

| $\delta$ | Option A | Option B |
|---:|---|---|
| 0 | empty | $1,4,5,6$ |
| 1 | $1,6$ | $5,6$ |
| 2 | $1,2$ | $1,4$ |

All gaps, including the last gap to $Y$, are positive and odd.
Each row adds the required sum of squares modulo three because
$(Y^{h-1})^2\equiv1$. The two ordinary sums in a row differ
modulo three. Choose one that leaves $S_1\ne0$. This adds at most
six links in total and preserves the annihilator. The weights of
the relation hits can change with the chain. The support criterion
survives by the same identity.

The check rotates the supplied affine pair by $u=b^{(p-1)/6}$,
verifies that $u$ is primitive, then checks every individual link
at $i=0,1,2$ on both chains for each model. At least one term is
nonzero in every check. All ten revised chains separate the three
classes. The budgets in sections 1 and 2 use the original chains.

### What this buys for a sphere

Let $T_j$ be the sum of the revised weights with $i\equiv j\bmod3$.
The three simultaneous rotations by $u^a$, $a=0,1,2$, give sums
$\sum_j u^{a\chi(j)}T_j$. The inverse three-point Fourier transform
recovers the three $T_j$ **if the sums can be evaluated**. They are
signed masses. A zero can arise from cancellation. Even a single
hit has $i\equiv k\bmod r$, and replacing $i$ by $i+r$ can change
$i\bmod3$. Reading the canonical scalar's trit requires control of
the representative as well as isolation.

There is a cheaper way to request the same split for any fixed chain.
With $\zeta=u^2$, multiply each summand by
$\zeta^{a i}=\zeta^{a C_{\rm center}}\prod_j(\zeta^{aB^j})^{x_j}$.
These are external constant powers of the existing scalar digits.
They introduce no $t$ degree. The chain calculation identifies
precisely when the geometric action realizes this split up to
permutation. Neither construction supplies the three sums for free.

## 4. Can the rotation remove powers of the Tate parameter?

The [Section 5 family][family] for our input has $a_1=1-S$,
$a_6=S+(b-1)S^2$ and $a_2=a_3=a_4=0$. Direct substitution gives

$$
c_4=(1-S)^4,\qquad
\Delta=-a_6\big((1-S)^6+432a_6\big),\qquad
1/j=\Delta/c_4^3=-S+O(S^2).
$$

Thus $1/j$ is an invertible formal coordinate at the nodal end.
Any formal change $S\mapsto f(S)$ fixing zero and preserving the
isomorphism class of the generic fibre satisfies
$(1/j)(f(S))=(1/j)(S)$, hence $f(S)=S$. Since $t(S)=-S+O(S^2)$,
a nonidentity rotation $t\mapsto\zeta t$ cannot come from such a
family symmetry. Even the generic fibre has lost the order-three
automorphism present at $S=1$.

One can see the loss on a seed. At the endpoint
$\psi_3=3x^4+12bx$ contains only powers $1\bmod3$. In the moving
family it is
$3x^4+(1-S)^2x^3+12a_6x+(1-S)^2a_6$. The extra terms survive
at the nodal end. An endpoint character alone cannot justify
discarding two out of three Tate coefficients.

Even a separately proved restriction to one degree class modulo
three would leave $t^j$ and $t^{j+q-1}$ in the same class for
$q\equiv1\bmod3$. They agree on all nonzero base-field nodes.
The [lifted ambiguity](240_code/asymptotic-crux.md#why-exactly-q-1)
also survives after multiplication by $t^j$ when both degrees fit.
A useful sparsity result needs control of the collisions **within**
a class.

## 5. Which earlier results change the next experiment?

| Earlier calculation | Consequence here |
|---|---|
| [33, finite Fourier action](33_weil-representation-fourier-crossing.md), [47, twist harmonics](47_sextic-twist-harmonics.md), [48, point harmonics](48_mu6-dft-bridges-per-point-to-sextic.md) | The relevant action is simultaneous rotation on a fixed curve. Changing the twist can change $M$. The finite transform separates the three masses above but supplies no support theorem at the cusp. |
| [36, the ordinate quotient](36_cm-orbit-quotient-is-the-y-line.md), [37, differential addition](37_cm-quotient-ladder-is-xtr.md), [83, relative alignment](83_following-the-chord.md) | Keeping only the two ordinates permits independent rotations. The relative turn changes $[i]P-Q$. Retain that turn in a quotient calculation or apply the character to both columns together. |
| [96, coordinate degree](96_coordinate-potential.md), [97, chord telescoping](97_chord-telescoping.md) | The strongest precedent for bypassing interpolation is the normalized line identity. Its first Laurent coefficient makes slope sums additive under concatenation. The manuscript already uses that coefficient in [the characteristic-primary block][primary]. Our prime-to-$p$ block needs an identity for a sum over a norm constraint. |
| [157, local harmonics](157_prime-harmonics.md), [166, Witt carry](166_witt-carry.md), [167, affine jets](167_affine-jets.md), [169, jet product](169_jet-product.md) | A higher point digit supplies lift data. Hermite interpolation would need coefficients of $\widehat H(\lambda+\epsilon)$ in $\epsilon$, including the signed sums. A lifted point or one scalar node value does not supply these coefficients. |
| [54, quadratic frames](54_surface-gaussian-frame-over-fp2.md), [200, nonsplit direction](200_three-laws.md), [222, field degree](222_field-degree.md), [223, conjugates](223_privileged-frame.md) | In degree two the full multiplicative group offers $q^2-1$ nodes and its norm-one subgroup only $q+1$. A primitive root of prescribed order has a different degree test. With coefficients fixed by Frobenius, evaluations propagate along conjugate orbits of length at most the extension degree. Even maximal orbits save only that factor. |
| [228, row rotation](228_twin-rotation.md), [239, paired labels](239_cm-shells.md#two-labels-at-the-original-radix) | The norm occurs directly in $D_v$. Moving the rotation to a single label modulo $B=4^h+1$ fails since $B\equiv2\bmod3$ has a prime factor $2\bmod3$ where $X^2+X+1$ has no root. Two labels allow a matrix action but change the shell system. |
| [229, traces](229_four-readings.md), [230, exceptional pairs](230_profile-scale.md), [238, marker histories](238_marker-histories.md) | These resolve ambiguities among point representatives. Here even fully specified affine inputs leave an interpolation problem. A trace that separates points would have to give a relation among the polynomial coefficients to reduce this budget. |
| [231, recursive support](231_recursive-support.md), [237, sparse turns](237_sparse-turns.md) | A small set of reachable states helps only if one can aggregate their signed weights with bounded work. Counting feasible digits alone loses cancellation. |

### The remaining test

[Note 97](97_chord-telescoping.md) suggests looking for an identity
for the requested functional directly. There is an exact test for
what it would have to accomplish. Fix one branch and group and let
$L$ take a recovered low series to its contribution at $S=1$, including
the branch multiplier and clearing factor. After division this is
linear over $k$. In the prime-field, unit-denominator case, let $V$
be a proved linear space containing the possible ordinary group
polynomials, and $A$ evaluation on the proposed nodes. A linear
readout exists precisely when

$$\ker(A|_V)\subseteq\ker(L|_V),$$

where $L$ first truncates to the low series. Indeed this is exactly
the condition for $L$ to descend to the image of $A$. For all nonzero
base-field nodes the left side is $V\cap(t^{q-1}-1)k[t]$.
Recovering the whole low series imposes this condition for every
low coefficient. A single final functional can be cheaper.

We can settle this test for the unrestricted space, even for the
final scalar output. Assume $N\ge K+q$ as in the original budgets.
Choose a branch with $W_\epsilon(0)\ne0$. At least one exists since
the branch weights sum to $D(S)^{e_0}$ and $D(0)\ne0$. In that
group add the polynomial

$$p^e t^K(1-t^{q-1}).$$

It has degree below $N$ and vanishes at every unit node in the
lifted ring. After low truncation and division the change is
$t^K/D'$. Since $t(S)=-S+O(S^2)$, the difference surviving the
branch projection and final specialization is exactly

$$\frac{(-1)^K W_\epsilon(0)}{D'\,D(1)^{e_0}}\ne0.$$

So even asking only for the output at one cannot rescue unrestricted
base-field sampling. This perturbation respects the degree and
divisibility conditions. We have no proof it is the difference of
two admissible group sums with all other branches fixed.

The open step is to bound that intersection **from the group forms**
and construct the readout without listing the possible polynomials.
The CM calculation above rules out one proposed justification for a
small space. It leaves room for identities after summing branches
or links. No scalar recovery or full Section 8–9 evaluation is
claimed here.

## 6. Can the shorter annihilator support the same relation test?

**Yes for the fixed-index identity on this family.** The key is to
telescope on the input curve before introducing the moving family.
The two axes use different nets. Their normalizations differ by a
known phase. A second, local calculation checks the value at a hit.

### Construct the endomorphism from the model

Use $E:y^2=x^3+b_E$ with prime $p\equiv1\bmod6$ and prime
$r=\#E(\mathbb F_p)>3$, $r\ne p$. Choose
$\rho(x,y)=(\beta x,y)$ with $\beta=b_E^{(p-1)/3}$. This root is
nontrivial because a cube $b_E$ would give rational two-torsion.
Write $\pi$ for Frobenius. The two norm equations from
[155](155_two-adic-towers.md) and the orientation in
[32](32_common-kernel-antilinear-boundary.md) give

$$
\delta=\pi-1=a+b\rho,\quad
a^2-ab+b^2=r,\quad
3b^2=4p-(p+1-r)^2,\quad 2(a+1)-b=p+1-r .
$$

The tangent multiplier of $\rho$ at infinity is $\beta$ in the
parameter $-x/y$. Choose the sign of $b$ by $a+b\beta=-1\bmod p$.
The check independently verifies $[a]P+[b]\rho P=O$. This suffices
for annihilation of the entire prime-order group. In particular
the sign test uses no scalar for $Q$. [Note 11](11_point-scalar-translation.md)
distinguishes $\beta$ from the scalar eigenvalue modulo $r$.

### A common denominator for both directions

Use the four input columns $(P,Q,\rho P,\rho Q)$. Reserve the
cases $Q=O$ or $Q\in\mu_6 P$ for direct comparisons. On the
remaining inputs the four abscissae are distinct and no ordinate
vanishes. Put

$$
v=(i,-1,0,0),\quad w=(0,0,i,-1),\quad Z=av+bw,\quad
T=[i]P-Q,\quad R_Z=\delta T.
$$

With $u=\beta^2$, section 3 above gives the **identity of functions**
$W_w=\eta_i W_v$ with $\eta_i=u^{i^2+i}$. Discarding zero columns
in the confluent determinant gives precisely the two rotated
rank-two nets. This holds when both are zero.

Take a path $z_0=0,\ldots,z_m=Z$ with increments
$\sigma cD$ where $\sigma=\pm1$, $c$ is positive odd and $D=v$ or
$w$. Write $e=e_1$, $p_j=W_{z_j+e}^2$,
$q_j=W_{z_j}W_{z_j+2e}$. For the link from $j$ to $j+1$ set

$$
L_j=\sigma\,\eta_i^{[D=w]} C_{c,D}.
$$

Then $W_{z_{j+1}-z_j}=W_v L_j$ by composition. There is no
pointwise division by $W_v$. Apply [Ward's identity][gate] to
$z_{j+1}+e,z_j+e,e$. Multiplying each difference
$q_{j+1}p_j-q_jp_{j+1}$ by the other $p_h$ and summing gives

$$
\begin{aligned}
\Omega_\delta(i)&=\sum_{j=0}^{m-1} L_j W_{z_j+z_{j+1}+2e}
                        \prod_{h\ne j,j+1}p_h,\\
W_v\Omega_\delta(i)&=W_ZW_{Z+2e}\prod_{h=1}^{m-1}p_h .
\end{aligned}
$$

For $T\ne O$ the right side vanishes because $\delta T=O$ on
rational points. For $T=O$ the second line reads $0=0$. It needs
a separate argument.

### What happens at a zero

Fix $P$ and vary $Q$ **on the same smooth curve**, rotating the
fourth column along with it. Thus $T$ is a local parameterized point
through $O$ and the Ward identity holds generically. Write
$X_s=x(P)W_s^2-W_{s+e}W_{s-e}$ as in [Section 3][regular].
Where the coordinates are finite, $X_s=W_s^2 x(R_s)$. Consequently

$$
\Omega_\delta^2 X_v =
 X_Z\,\frac{x(T)}{x(\delta T)}
 \left(W_{Z+2e}\prod_{h=1}^{m-1}p_h\right)^2 .
$$

[Note 100](100_torsion-components.md#3-the-full-turn-vector-is-visible-before-tracing)
gives $t(\pi T-T)=-t(T)+O(t(T)^p)$ at infinity. The abscissa
has a double pole, so the ratio tends to one. Both $X_v$ and
$X_Z$ are nonzero at a hit because their adjacent indices give
$\pm P$. Every intermediate $R_{z_h}$ is $O$ there. Thus
$p_h\ne0$ and $W_{Z+2e}\ne0$ because $P,2P\ne O$. This proves
$\Omega_\delta(i)\ne0$ at the hit even if some intermediate factors
vanish elsewhere. Squaring is only a device to prove nonvanishing.
The computation retains the signed sum.

This argument also explains why [note 18](18_transfers-same-boundary.md)
does not preclude the construction. We use the exact covariance of
two nets under a unit. No coordinate projection of $Q$ is interpreted
as its scalar.

### Fixed-index tests

~~~sh
python3 -IBS notes/241_code/annihilator.py
~~~

[annihilator.py](241_code/annihilator.py) uses the supplied target,
$2P$ and $4P$ on each model. Both constructed inputs are obtained by
affine doubling. The second hit has a nontrivial phase. The seven
probes are $-1,0,1,2,-2,4,Y$. Each expected answer is one direct
comparison $[i]P=Q$. The net calculation receives the points and the
test index. It checks the squared identity at every hit.

| Test | Observed |
|---|---:|
| Direct comparisons at the original $Y=17$ | 210 |
| Hits / misses | 20 / 190 |
| Disagreements | 0 |
| False hits on removing $\eta_i$ | 80 |
| Additional checks with the smaller radix 5 and both path orders | 420 |
| Disagreements on those checks | 0 |

The radix-5 run deliberately exercises quotient composition on the
same curves. Seven models reach depth two there. It is outside the
manuscript's parameter choice for these inputs. Each run keeps a
cache local to the four affine columns. The parity pivot in the
fixed net recursion is safe here. A nonempty subset of $P,\rho P$
sums to one of $P,\rho P,-\rho^2P$, and likewise for $Q$. A zero
from both subsets would put the inputs in the same six-point orbit.
The all-even pivot uses $2P$.

### Does the depth add?

Write each absolute coefficient in base $Y$ and split each nonzero
even digit into two positive odd digits as in [Section 4][chain].
Attach the sign of its axis coefficient. For a step $cY^jD$ the
only quotient string in its summand is

$$
C_{c,Y^jD}\prod_{\ell<j}C_{Y,Y^\ell D}.
$$

It has $j+[c>1]$ factors. **The two axes add links, while the
maximum quotient depth is taken over links.** On all ten models
at the original radix the integer chain has maximum depth two
and the CM path has depth one. This is a count of factors per
summand, independent of the number of probes.

If both coefficients have at most $d$ digits, there are at most
$4d$ links, $8d-1$ ordinary net factors per summand and at most
$d$ quotients. The original normal form states $4d-1$ ordinary
factors. The constant in that bound has changed. The phase is an
external constant to a quadratic exponent in the original scalar
digits. It needs no extra signed interval. Once the identity is
written as a sum of products, each product can be deformed with
four initial columns. The equality between the rotated nets is
needed only on the input curve.

[Section 9 below](#9-does-the-shorter-chain-give-the-square-root-of-six-bound)
checks the mixed indices, column shifts and remaining complexity
estimates. The budgets in section 2 retain the original integer chain.

## 7. Does the Eisenstein norm isolate a digit expansion?

Use $N(x,y)=x^2-xy+y^2$ and the integral pairing
$\langle x,y\rangle=N(x+y)-N(x)-N(y)$. This experiment changes
the **search digits** alone. The shell weights are untouched.
The closed Voronoi hexagon from [notes 00](00_complex-cf-canonicalization.md)
and [01](01_canonical-cf-proof.md) scaled by $B$ has inequalities

$$\max(|2x-y|,|2y-x|,|x+y|)\le B.$$

Odd $B$ still permits ties. On the edge $2x-y=B$ one has
$B/3<x<2B/3$ when $3\nmid B$. There are six edges and opposite
ones represent the same classes. Hence for the manuscript's
$B\equiv2\bmod3$ there are $B+1$ tied classes out of $B^2$.

### A two-digit failure

Let $h=(B-1)/2$ and transfer one carry from the high to the low
digit by $(d,e)\mapsto(d+B,e-1)$, adding integers on the real axis.
Take $d=(-h,1)$. Its alternative $(h+1,1)$ has the same norm.
For $e=(h,0)$ the new total energy is smaller by $B-2$.
If the edge convention chooses the other representative, reverse
the carry and use $e=(-h,0)$. For $e=(1,1)$ the first carry
preserves the total energy exactly. Choosing a canonical edge is
insufficient to guarantee a unique minimum. Even independent
balanced square digits fail, with gap $(5-B^2)/2$ at
$d=(-h,h), e=(h,-h)$.

### A repair using shifted centers

Choose closed-cell digits first. For a boundary digit subtract
its outward unit and put that unit into the center at the same
place. On the face $2x-y=B$, subtracting $(1,0)$ reduces the
active reading by two and both other absolute readings stay
strictly below $B$. This follows from $B/3<x<2B/3$. Rotate for the
other faces. Include zero as the shift for an interior digit.
Trying all seven shifts per place costs at most $7^{k_0}$ centers,
within $2^{O(\sqrt n)}$ for $k_0=O(\sqrt n)$. This family can be
specified in advance. No unknown boundary choices are supplied.

Here is the isolation proof for a fixed shifted center and strict
digits $x_j$. A competing expansion of the same Eisenstein integer
differs by $u_j=Bt_{j+1}-t_j$ with zero end carries. Let
$\Delta_j=t_{j+1}-t_j$ and $\ell(t)$ be the minimum number of
unit steps to $t$. We have $\ell(x,y)=\max(|x|,|y|,|x-y|)\le N(x,y)$.
Indeed adjacent units span each sector, and for nonnegative counts
$a,b$ in one sector the norm is $a^2+ab+b^2\ge a+b$.
Thus $|\langle x_j,t\rangle|\le(B-1)\ell(t)$.
As in the [integer isolation proof][isolation],

$$
\begin{aligned}
\sum_j N(u_j)&=(B-1)^2\sum_jN(t_{j+1})+B\sum_j N(\Delta_j),\\
\sum_j\ell(u_j)&\le(B-1)\sum_j\ell(t_{j+1})+\sum_j\ell(\Delta_j).
\end{aligned}
$$

Subtracting $(B-1)$ times the second bound from the first gives
an energy gap at least $\sum_j\ell(\Delta_j)\ge2$ for any nonzero
carry sequence. The gap two is attained by $d=(-h,0),e=(h,0)$.
This proves isolation of a fixed **integer in the lattice**.
The test counts by vertical slices and checks the shifted face,
without enumerating digit words.

### From one lattice integer to a class

The spacing argument in [118](118_one-relative-phase.md) supplies
a separate check. For a fixed center, every word of squared length
$J$ lies within distance

$$R=\sqrt{J(B^{2k_0}-1)/(B^2-1)}$$

of that center by Cauchy–Schwarz. Distinct representatives of the
same scalar class differ by a nonzero multiple of $\delta$ and
are at least $\sqrt r$ apart. Thus $4R^2<r$ excludes a second
representative in that query. This only tests a given width and
energy. A complete search would also need a covering family and a
cost analysis for the additional variables.

## 8. Is the Gaussian shell cutoff linear in the radix?

For the **original Gaussian** shell matrix let $H_{\min}(B,h)$
be the least prefix degree whose columns span the all-ones vector
over the rationals. The cutoff concerns the auxiliary digit
modulus $B$. It is independent of the elliptic curve.

~~~sh
python3 -IBS notes/241_code/lattices.py 5 11 55 --exact
python3 -IBS notes/241_code/lattices.py 17 11 187 --exact
python3 -IBS notes/241_code/lattices.py 65 5 650
python3 -IBS notes/241_code/lattices.py 257 3 5140
~~~

[lattices.py](241_code/lattices.py) reports the digit checks of
section 7 and a separate rank test. The rational solver takes
pivots in increasing degree and sets free weights to zero. Its
last nonzero weight gives the exact minimum. The corresponding
echelon row vanishes on all earlier columns and has nonzero
right side since every later weight is zero. For $B=5$ we get
$H_{\min}=h$ through width eleven. For $B=17$ we get

| $h$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $H_{\min}$ | 5 | 10 | 31 | 47 | 64 | 80 | 95 | 112 | 126 | 142 | 160 |

In particular the last pivot at 161 and the optional weight at
162 serve different purposes from the minimum at 160.

### A rational lower bound from parity

Append a column of ones to the product rows through trial degree
$H$. If the augmented matrix has full column rank $H+2$ modulo
two, a square minor has odd determinant. It is nonzero over
$\mathbb Q$, so the ones column cannot lie in the rational column
span. Merely finding inconsistency modulo two would be insufficient
because rational weights can have even denominators.

The calculation starts at $(1,1)$ and extends by a coordinate
series $V$ using $(f,c)\mapsto([fV]_H,c)$. This is linear over
$\mathbb F_2$. Keeping a basis after each multiplication preserves
the full augmented span by induction. At most $H+2$ rows survive
per stage. This avoids the $B^h$ label product. The small loop
forming the one-coordinate series visits lattice vectors of norm
at most $H$, independently of any curve order.

| $B$ | $h$ | Trial $H$ | Augmented ranks by width | Certified $H_{\min}$ |
|---:|---:|---:|---|---:|
| 65 | 5 | 650 | 17, 141, 406, 574, 652 | $\ge651$ |
| 257 | 3 | 5,140 | 65, 2,126, 5,142 | $\ge5141$ |

Consequently $H_{\min}\le hB$ fails. At $B=257,h=3$ even
$6hB$ is insufficient. These finite certificates leave
$O(hB)$ with an unspecified constant open. The earlier estimate
that [Section 8.2][frequency] could replace $Y^4$ by $Y^2$ requires
a uniform upper bound as $B$ grows, together with the carry and
coefficient bounds. The measurements provide no such saving.

## 9. Does the shorter chain give the square-root-of-six bound?

**Conditional result.** For the split prime-order family of section 6,
the mixed relation sum has a normal form with at most $d$ quotient
factors per summand and $O(d)$ ordinary nets. Its two index bounds
are the same functions of the **new** $Y$ as in the December 16
proof. Assuming the manuscript's evaluation and single-tape cost
estimates for those inputs, the leading upper-bound constant is
$\sqrt6$. The calculation below identifies the dependencies of that
claim. The implementation checks the reduction through symbolic
node budgets. It does not execute the large Gaussian computation.

### 9.1 Keep the original search and change just the annihilator

Take $q=p$ and assume the whole rational group has prime order
$r\ne p$, with $P\ne O$. The order can be computed as in
[Section 4][order6] or supplied with a certificate as in the
toy models. Every nonzero base generates the group. Handle $Q=O$
and $Q=\pm\rho^j P$ first by equality, using
$\lambda=-a/b\bmod r$ from $a+b\rho=\pi-1$ for the latter.
Here $b$ is invertible since $r$ is prime and
$0<|b|\le2\sqrt{r/3}<r$. This check deals with the exceptional
columns excluded in section 6.

Use the same integer search index $i=C+\sum_j B^jx_j$ and the
same constraint $\sum x_j^2=J$. The manuscript's [isolation
proof][isolation] still applies because the new weight has exactly
the same nonzero support. Its value at a hit need not agree with
the old weight. On a shortest isolating sphere there is only one
hit. No order search is needed once $r$ is known. In particular
the ordinary order chain of length about $\log_Y r$ is absent.

Write $A$ for the number of scalar digits, reserving $a,b$ for
the two annihilator coefficients. In [sqrt6.py](241_code/sqrt6.py)
the exact choices are

$$
\begin{aligned}
 n&=3+\lceil\log_2p\rceil,\qquad A=\lceil\sqrt n\rceil,\qquad
 B=2^{2\lceil n/(2A)\rceil}+1,\\
 d&=\left\lceil\sqrt{6n/\lceil\log_2 n\rceil}\right\rceil,\qquad
 g=\left\lceil A/(2d)\right\rceil,\qquad Y=B^g .
\end{aligned}
$$

The two capacity checks are different. $B^A>2^n$ covers the
original scalar. For the endpoints,
$Y^{2d}\ge B^A>2^n\ge8p>4r/3$, using $r\le4p$.
Completing the square in $a^2-ab+b^2=r$ shows that both $|a|$
and $|b|$ are strictly below $Y^d$. The same holds for the
partial coefficients because each axis moves monotonically with
its fixed sign. This is the only place the halved bit length enters.

### 9.2 Transform a mixed index

For an endpoint $(s,t)$ and offset $c$, the ordinary index is

$$
s v+t w+c e=(si+c,-s,ti,-t).
$$

A middle factor uses the sum of its two endpoints. Expand them
separately, keeping the convolution without carries. For each of
the pairs $(P,Q)$ and $(\rho P,\rho Q)$ use $B^k$ on the first
point and $Y^j$ on the second. For example the digit $s_j$ of
$s$ contributes $s_j x_\ell$ to column $B^{gj+\ell}P$ and
$-s_j$ to $Y^jQ$. Include the ordinary base-$B$ digits of the
known center in the same manner. The upper limit on the largest
$B$-place is $O(A+gd)$, including restricted searches.
Both pairs together still require $s_{\rm col}=O(\sqrt n)$ columns.

Keep the first column $P$. With $j$ columns already chosen, at most
$2j+1$ shifts of a candidate by multiples of $P$ are forbidden by
infinity and the occupied abscissae. The first $2j+2$ shifts are
distinct for sufficiently large $r$. Subtract each chosen shift
times its row from the first affine row. This is an exact integer
identity $T\widetilde v=v_{\rm old}$ for the column matrix $T$,
even when the candidate point originally coincided with another.
The shifts and row count cost polynomial factors in $n$.

Put $D_*=2^{O(\sqrt n)}$. The scalar digits and center digits have
magnitude at most $D_*$. The two bounds required by [the normal
form][chain] now follow separately.

* **Ordinary indices.** An endpoint digit has magnitude below
  $Y$. Adding the contributions of two endpoints, the two axes
  and all shift corrections gives $H_W\le YD_*$.
* **Quotient indices.** The input is $Y^jv$ or $Y^jw$. Its
  single nonzero endpoint digit is one. The multiplier of the
  quotient is charged separately. Consequently $H_C\le D_*$
  and each odd multiplier is at most $Y$.

For each factor the [column identity][change6] supplies powers
of $W_{T_j}$ and $W_{T_j+T_k}$. Their indices have fixed rank four,
and the bases are nonzero by construction. The Ward recursion halves
the indices up to a bounded displacement. In rank four the number
of possible displacements per level is bounded independently of $n$.
The parity argument in section 6 ensures nonzero pivots. Thus the
fixed bases cost polynomial time even though their indices are large.

All column exponents are quadratic in $x$. Multiply by the step
sign and, only on the second axis, by $u^{i^2+i}$. This is one
fixed unit with an integer quadratic exponent. The grouped code
keeps its sign and power through the finite differences.
The phase needs no new angle, digit, slope or interval.
The rank-four identity has already been applied at the input.
There is no assumption that rotation commutes with the Tate
deformation.

### 9.3 A worked link on the first model

For $p=139$, $b_E=2$, $r=163$, the coordinate root is $96$ and
$\delta=-11+3\rho$. Indeed $121+33+9=163$ and
$-11+3\cdot96=-1\bmod139$. The path is $0,-11v,-11v+3w$.
The second link contributes

$$
u^{i^2+i} C_{3,w}\, W_{-22v+3w+2e}W_e^2,
\qquad u=96^2\bmod139.
$$

At center zero, width two and energy five, $B=Y=17$. The six
columns are $P,[B]P,Q,\rho P,[B]\rho P,\rho Q$ and no shift is
needed. Before applying the column multipliers, the middle
net and the quotient have respective short indices

$$
(2-22x_0,-22x_1,22,3x_0,3x_1,-3),\qquad
(0,0,0,x_0,x_1,-1).
$$

The integer ceiling $\lceil\sqrt5\rceil=3$ gives
$H_W=27+3\cdot50=177$ and $H_C=7$.
Counting the two copies of $W_e$ as in the original planner,
$e_0=3\cdot177^2+9^2\cdot3^2=94\,716$. Hence
$K=128\cdot6^2(e_0+1)=436\,455\,936$.
There is exactly **one** quotient and therefore at most one
affine interval in any separated sum for this link.

### 9.4 Follow the costs through the manuscript

The only literal change to the factor counts in the normal form
is $h_0\le8d-1$ in place of $4d-1$. Here is where the distinction
between $h_0$ and $h_1$ matters. Write $X_n=\sqrt{n\log_2 n}$.

| Stage | Reason the estimate survives |
|---|---|
| [Section 5, clearing][clearing6] | $e_0=h_0H_W^2+(H_C+2)^2\sum b_\nu^2\le Y^2D_*$. The prescribed $K$ is at most $Y^2D_*$. The $2^{s_{\rm col}}$ branches cost $D_*$. |
| [Section 6, angles and digits][levels6] | An ordinary angle uses $g$ low places. A quotient uses at most $3g$ low places across its coordinates. Thus $k_0+O(g h_0+g h_1)=O(\sqrt n)$ integer variables suffice since $gd\le A/2+d$. |
| [Section 6, slopes][levels6] | Only the $h_1\le d$ quotients branch into differences. There are at most $(2g+4)^d=D_*$ signed choices and at most $d$ affine intervals per choice. Each level pools both axes in the same shell constraint. |
| [Section 7, interpolation][positive] | The enlarged support still gives $E_*\le Y^2D_*$. There are polynomially many basis pairs, $C,J_0\le D_*$, so the original $N\le Y^2D_*$ suffices. The optional regrouping in section 2 is unnecessary. |
| [Section 8, local reconstruction][frequency] | At most $2g$ low levels each cost a frequency period bounded by $B^2 n^{O(1)}$. Their product is at most $Y^4D_*$. Larger widths change the polynomial factor. No second independent list of levels is introduced. |
| [Section 9, interval work][local6] | At most $d$ intervals with logarithmic lengths $O(X_n)$ cost $D_*(1+X_n)^d\le D_* n^{d/2}$, since $d\log\log n=O(\sqrt n)$. |
| [Single-tape schedule][cost] | The arrays cost $D_*Y^8$ record operations at $D_*Y^2$ scan cost. There are $D_*Y^2$ local calls with cost bounded by $D_*Y^4 n^{d/2}$ each. |

The precision and work estimates here are inherited
from the manuscript. In particular this argument assumes its
Gaussian evaluation, error bounds and locality estimates. Since
$\log_2N=o(n)$, the eventual residue count still suffices.
The toy planner never invokes the manuscript's bounded-size
enumeration fallback.

Now take $d\sim\alpha\sqrt{n/\log_2 n}$. Rounding gives
$\log_2Y=n/(2d)+O(\sqrt n)$. Therefore

$$
\begin{aligned}
T&\le D_*\left(Y^{10}+Y^6 n^{d/2}\right),\\
\limsup\frac{\log_2 T}{X_n}
&\le \max\left(\frac5\alpha,\frac3\alpha+\frac\alpha2\right).
\end{aligned}
$$

The second term exceeds $\sqrt6$ by
$(\alpha-\sqrt6)^2/(2\alpha)$ and the first equals $5/\sqrt6$
at the minimum. This gives the conditional $L_p[1/2,\sqrt6]$
upper bound in the manuscript's convention. Charging two independent
sets of $d$ intervals would change $\alpha/2$ to $\alpha$ and lose
the gain. The single-link quotient identity is the reason that
charge does not arise. Neither the hexagonal digit proposal nor
a better shell cutoff is assumed.

### 9.5 What the toy comparison actually measures

~~~sh
python3 -IBS notes/241_code/sqrt6.py --sphere 0 2 5
python3 -IBS notes/241_code/check.py --mixed --sphere 0 2 5
python3 -BS -m unittest discover -s notes/241_code
~~~

The first command uses the same ten inputs and the same sphere.
Both plans have $n=11,A=4,g=1,B=Y=17$. The prescribed $d$
is six for the integer planner and five for the CM planner.
In this range rounding hides the asymptotic change in $Y$.

| Quantity | Integer | Mixed CM |
|---|---:|---:|
| Maximum simultaneous quotient factors | 2 | 1 |
| Transformed columns per model | 5 | 6 or 8 |
| Maximum integer variables | 35 | 20 |
| Maximum pooled shell width | 11 | 6 |
| Slope groups, counted once across branches | 138 | 54 |
| Separated sums, counted once across branches | 326 | 88 |
| Group and branch combinations | 4,416 | 5,760 |
| Sum of prescribed node counts, including branches | $1.466\cdot10^{29}$ | $5.335\cdot10^{28}$ |

The last row sums $2^{s_{\rm col}}\sum_{\rm groups}N$ over
models. It counts prospective evaluations before any zero shortcut.
It excludes the cost **inside** each evaluation. Eight models have
smaller totals. The ratios of CM to integer totals for $(p,b_E)=$
$(163,2)$ and $(229,6)$ are about $2.14$ and $16.54$ respectively.
For the second case $b=17$ forces another place on the rotated
axis and the number of branches rises from 32 to 256.
A smaller leading constant gives no per-model speed guarantee.

The second command applies the shell and degree experiments to
the mixed plan. The width-six certificate for $(241,13)$ has
denominator $358\,367$ divisible by 241. Setting $c_{81}=218$
reduces it to $1\,487$, and all 54 groups then use $M_0=p$.
Even the smallest original mixed budget is
$258\,169\,868\,214\,009\,130$ nodes. None fits the base field.

[The numerical tests](241_code/test_sqrt6.py) reconstruct the four
original indices from the transformed rows, then independently
evaluate each transformed product and compare it to its original
rank-four link. Cases include hits with a nontrivial phase, forced
column coincidences, negative centers, restriction to zero remaining
digits, and radix-5 stress tests of composed quotients. They also
check the phase in the separated exponent forms. The direct
large-rank Ward evaluation is a test only. It exposed a vanishing
parity pivot on two inputs. Flipping one selected sign leaves the
parity unchanged and replaces a zero sum by $-2P_j\ne O$.
The asymptotic construction uses the fixed-rank recurrence only
for constants. It never evaluates the transformed nets separately
at each point of a sphere.

**Status.** This checks the mixed reduction and derives the clock
conditional on the December 16 estimates. No measured runtime for
the full algorithm, independent proof of the Gaussian subroutine,
or end-to-end recovery follows from these tests.

## 10. Where does the extension degree reach its minimum?

There are two different curves of minima. The **capacity frontier**
gives the smallest extension that can hold the interpolation nodes.
The **time frontier** balances the cost of those nodes against the
interval calculation. A minimum of one need not minimize the other.
There is no distance metric on the parameter space in this calculation,
so the curves below are lower envelopes.

![Sufficient interpolation degrees and conditional time constants](241_code/frontier.svg)

The left panel uses the uniform upper bound in 10.3. The right
panel takes the asymptotic limit in 10.1. Neither panel fits a curve
to the ten toy inputs.

### 10.1 A continuous coordinate for the asymptotic question

Let $b=\lceil\log_2 q\rceil$, $n=b+3$, $X_n=\sqrt{n\log_2 n}$,
and let $\kappa=1$ for the integer chain or $2$ for mixed CM.
Use $f$ for the *relative interpolation extension degree*. The curve,
its rational points and the annihilator stay fixed. This is the
[extension of the coefficient ring](240_code/asymptotic-crux.md#two-ways-of-enlarging-a-field),
independent of the embedding degree of a pairing.

For a fixed query let $N_{\max}$ be the largest prescribed node
count across its groups. Nodes can be reused between groups, so

$$
f_{\min}=\min\{j\ge1:q^j>N_{\max}\}
=\lceil\log_q(N_{\max}+1)\rceil.
$$

Total node calls sum over groups and branches. That sum does not
belong in this formula. The same distinction applies to a family
of queries by taking a further maximum.

The integer $f_{\min}$ eventually stays at one. To see the
tradeoff before rounding, use the normalized log of the node budget

$$
z=\frac{\log_2 N_{\max}}{X_n}.
$$

For $d\sim\alpha\sqrt{n/\log_2 n}$, section 9 gives
$\log_2Y=n/(\kappa d)+O(\sqrt n)$. For the Section 7 schedule
with at least one shifted pair, $4Y^2\le K<N_{\max}\le Y^2 D_*$,
so $z=2/(\kappa\alpha)+o(1)$. Here $N_{\max}$ uses the prescribed sufficient count.
The actual degree may be lower. Eliminate $\alpha$
from the two terms in the [single-tape clock][cost] to obtain

$$
c_\kappa(z)=\max\left\{5z,\ 3z+\frac{1}{\kappa z}\right\}.
$$

The $5z$ is array work. The $3z$ pays for nodes and the frequency
product. The reciprocal term pays for the simultaneous intervals.
Given a normalized capacity $u=f\log_2q/X_n$, feasibility requires
$z<u$. The infimum for this continuous model is approached at
$\min(u,z_*)$ where

$$
z_*=\frac1{\sqrt{3\kappa}},\qquad
c_\kappa(z_*)=2\sqrt{3/\kappa}.
$$

| Chain | Optimal normalized node size | Conditional time constant |
|---|---:|---:|
| Integer | $1/\sqrt3$ | $\sqrt{12}$ |
| Mixed CM | $1/\sqrt6$ | $\sqrt6$ |

Even for $f=1$, $u\sim\sqrt{n/\log_2 n}$ diverges. Thus capacity
eventually stops constraining either optimum. Shrinking the node
budget further forces more intervals in this model. These are
minima of an upper bound, with no lower bound on other methods.

### 10.2 The finite experiment has a different optimum

[The toy sweep](241_code/toy_frontier.py) holds the inputs and
sphere $(0,2,5)$ fixed. Vary the number $g$ of radix places per
block, take $Y=B^g$, and replan the whole mixed chain. This
experiment permits **extra levels** beyond the usual minimum
$g=\lceil A/(2d)\rceil$. At eight bits the prescribed $g$ is one.
In particular $g=3$ is an experimental change. It does not enter
the derivation of $\sqrt6$.

For group $j$ let $s_j$ count transformed columns, $a_j$ count
two-sided indicator differences, and $h_j$ count quadratic tables,
including the scalar and top constraints. Alongside $N_{\max}$
measure

$$
\begin{aligned}
U &= \sum_j 2^{s_j}N_j,\\
F_j &= (8h_j)^{h_j}(J+1)(V_{*,j}+1)
                   \prod_{\ell}(H_{j,\ell}+1),\\
W_{\rm freq} &= \sum_j 2^{s_j}N_j\,2^{a_j}F_j .
\end{aligned}
$$

$F_j$ is the [Section 8.2 product of periods][periods10].
$W_{\rm freq}$ counts the planned combinations for one pass of
those tables per separated sum. It excludes auxiliary prime and
auxiliary evaluation loops, the transform of $f_P$ in the
manuscript's notation, zero shortcuts and work inside Section 9.
It is a diagnostic count, not elapsed time.

| $g$ | Worst $f_{\min}$ across ten models | Total $U$ | Total $W_{\rm freq}$ |
|---:|---:|---:|---:|
| 1 | 12 | $5.335\cdot10^{28}$ | $3.599\cdot10^{55}$ |
| 2 | 10 | $7.986\cdot10^{23}$ | $5.661\cdot10^{55}$ |
| 3 | 8 | $2.848\cdot10^{19}$ | $3.825\cdot10^{56}$ |
| 4 | 9 | $8.609\cdot10^{20}$ | $3.959\cdot10^{67}$ |
| 5 | 10 | $3.692\cdot10^{23}$ | $7.034\cdot10^{80}$ |
| 6 | 11 | $1.503\cdot10^{26}$ | $1.690\cdot10^{94}$ |

On every model $g=3$ minimizes both peak and total node counts.
It also attains the minimum extension degree, with some ties at
$g=4$. Six models need degree seven and four need degree eight.
Every model minimizes the frequency count at $g=1$.
Increasing $g$ from one to three cuts the combined calls by a
factor of about $1.87\cdot10^9$ while multiplying the combined
frequency count by about 10.6.

The [per-model data](241_code/toy_frontier.csv) show the cause.
For $(139,2)$, $K=436\,455\,936$ through $g=3$. The largest top
ball bound falls from $36\,492\,918\,799\,957$ to $12\,600$ as
more of the angle moves into low digits. At $g=4$ the floor
$4Y^2$ takes over, raising $K$ to $27\,903\,029\,764$. Each
additional level also inserts a frequency table.

**Why the sweep can stop.** Once $Y>\max(|a|,|b|)$ the chain
is fixed at place zero. There is still a quotient on each tested
model, so the exponent of $\Lambda$ in that term gives a shifted
pair. Put $m=H_1+1$. The low-digit bound gives $J_0\ge m$, hence
$N_{\max}\ge1+12Y^2m$. At least $g$ levels are active, giving
$F_j\ge(8(g+2))^{g+2}m^g$. Both floors increase with $g$.
The code stops when the first floor exceeds or equals the best
total calls so far and their product exceeds or equals the best
frequency count. This also rules out a smaller peak. No node
values or scalar candidates are enumerated.

### 10.3 Field-size sweep without fitting a hidden constant

[frontier.py](241_code/frontier.py) gives a conservative capacity
certificate for every permitted search center, width and energy
in a field-size bucket. It uses the **unregrouped** Section 7
schedule. In this comparison keep the ordinary parameter rule
$g=\lceil A/(\kappa d)\rceil$. For fixed $g$, the smallest
admissible $d$ minimizes the bounds below, since they are
nondecreasing in $d$ at fixed $g$. The program skips duplicate
plateaus of $\lceil\lceil A/\kappa\rceil/d\rceil$.

The following construction spells out the bound so the crossing
can be checked without knowing the constants in $D_*$.

1. Take $L=A+\operatorname{digits}_B(10AB+2)$, sufficient for the
   largest allowed center. The column count is bounded by
   $s=\kappa(L+g(d-1)+d)$. With
   $M=L(B-1)+A\lceil\sqrt{J_*}\rceil+1$, use
   $H_C=2sM$ and $H_W=2s(2\kappa d(Y-1)M+2)$.
   The $2s$ allows the shift in the first row. Use $h_0=4\kappa d-1$
   and at most $d$ quotients of multiplier at most $Y$ in the
   clearing and $K$ formulas of section 9.
2. Let $w=h_0+3d$, $H=\lfloor w(4B)^2/12\rfloor$,
   $l=\lceil\sqrt H\rceil$ and $A_r=\sqrt{B-1}$.
   Bound the largest top digit by
   $T=\lceil\sqrt{w(R+S)^2}\rceil$ where
   $S=\lceil(1+A_r)\lceil\sqrt{2H}\rceil/(B-1)\rceil$ and
   $R$ is the ceiling of the following maximum, taken **after**
   division by the appropriate radix power.

$$
R=\left\lceil\max\left(
\frac{5\lceil\sqrt K\rceil}{Y},\
\frac{4K}{Y^2},\
\frac{1+\lceil\sqrt{2K}\rceil}{Y},\
\frac B2,\
2+\frac{2K}{Y^2}\right)\right\rceil .
$$

3. Use $C=\max(1,\lceil\sqrt{J_*}\rceil,l,T,\lceil(gl+1+T)/2\rceil)$.
   Put $V=Y(T+\lceil(1+A_r)l/(B-1)\rceil)$.
   The triangular terms use angles of magnitude at most $V$.
   The products $|\nu k|$ are at most $V^2$ because their level
   counts add to $2g$. Thus
   $E_*=(h_0+2d)V(V+1)/2+dV^2$ suffices.
4. Bound the variable count by $v=A+h_0(2g+1)+d(6g+3)$.
   Each of at most $2+s+s(s+1)+(\kappa-1)$ unit bases contributes
   at most $\binom{v+2}{2}$ shifted pairs. Substitute these bounds
   into $\bar N=1+E_*+3Kr_0(C^2+1)$ and take the least $f$ with
   $(2^{b-1}+1)^f>\bar N$. This is valid for every odd field cardinality
   of $b$ bits in scope.

The program reports the best certificate and the prescribed
parameter choice separately. It also minimizes the displayed
clock proxy $\max(Y^{10},Y^6 n^{d/2})$ by comparing its square
in integers. The proxy suppresses $D_*$ and is unsuitable for
predicting finite runtimes.

**The Pareto frontier.** Minimize both the number of field bits
and the certified relative degree. For each degree budget below,
the entries give the **first** field bit length with a certificate
within budget, scanning from 11 bits. A larger field at the same
degree is dominated for this pair of objectives.

| Maximum degree | 10 | 9 | 8 | 7 | 6 | 5 | 4 | 3 | 2 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Integer chain, first $b$ | 22 | 25 | 28 | 32 | 39 | 51 | 65 | 93 | 152 | 388 |
| Mixed CM, first $b$ | 24 | 26 | 29 | 33 | 43 | 52 | 67 | 94 | 164 | 393 |

The CM bound pays for more columns even where the eventual leading
time constant is smaller. First feasibility does not imply feasibility
at every larger size. Here are pointwise results for the two CM rules.

| Field bits $b$ | Mixed CM minimum certified degree | Prescribed CM degree |
|---:|---:|---:|
| 12 | 17 | 20 |
| 32 | 8 | 8 |
| 64 | 5 | 5 |
| 128 | 3 | 3 |
| 256 | 2 | 2 |
| 393 | 1 | 2 |
| 409 | 1 | 1 |
| 418 | 1 | 2 |
| 425 | 1 | 1 |

Over $11\le b\le2048$, the first tuned degree-one certificates
occur at 388 bits for the integer chain and 393 for CM. With
the section 9 rule the CM certificate first fits at 409, requires
degree two at 418 when the radix changes, and fits
again from 425 through the end of the sweep. A looser upper
bound at smaller sizes cannot prove a shortage of nodes.
The scan uses no assumption about the existence of a particular
prime-order curve at every bit length.

If the objective instead is residue storage in a power basis over a prime field,
minimize $bf$ over the same range. The tuned CM minimum is 204
bits at $b=12,f=17,d=1,g=2$. The displayed time proxy there
prefers $d=2,g=1$ and its certificate needs degree 18. This
storage measure excludes the extra $p$-adic digits and the
number of stored coefficients. The lower endpoint 11 is a
convenient size where even the Hasse lower bound clears the
direct order test in both schedules. All eight-bit experiments
above deliberately bypass that test.

## 11. Which powers of Y are hidden?

The following audit applies to the asymptotic parameter regime
of section 9. It does not assume that the large finite factors
are close to one.

* **Top digits and shifts.** The $4K$ range in the reflected
  slice uses $2g$ levels. A middle slice with $j$ levels for
  $\nu$ uses $2g-j$ for $k$. Thus the potentially large
  contributions to $R$ in 10.3 are $\sqrt K/Y$ and $K/Y^2$.
  Since $K\le Y^2D_*$ both are at most $D_*$. Hence $C^2+1$,
  $V_*$ and the total exponent bound $W$ at a node are at most
  $D_*$. Charging a top digit of magnitude $K$ without its
  radix divisor would introduce a spurious power of $Y$.
* **[Section 8.1][crt10].** For relative degree $f$ over an input
  of absolute degree $m$, use absolute degree $m'=mf$ in a power
  basis. The reconstruction degree is $(m'-1)W$ and
  $\log_2 U_Z=s_z\log_2(2C+1)+h\log_2 M_0+W\log_2(m'M_0)$.
  It is the bit length of $U_Z$ that controls the auxiliary
  primes. For the minimum extension, $f$ eventually equals one.
  A polynomially bounded $f$ also leaves these estimates within
  $D_*$. Construction of an arbitrary extension is outside the
  original schedule. The degree experiments here count capacity.
* **[Section 8.2][periods10].** The individual shell cutoffs are
  $B^2 n^{O(1)}$. There are at most $2g$ levels, so their product
  costs $B^{4g}n^{O(g)}=Y^4D_*$. The top and energy factors
  occur once each. The common $(8h)^h$ costs $D_*$ because
  $h\le2g+2$. Both CM directions share the level tables.
  Damping and rounding use $\log N_f$ and the logarithm of a
  coefficient mass bound. The table entries have already been
  reduced modulo the auxiliary prime. The number of tuples is
  paid once, without a second multiplicative pass for precision.
* **[Section 9][windows10].** The endpoints contain $K$, $B^{2j}$
  and represented angles. Their lengths have $\log_2(2L)=
  O(\log K+\log D_*+\log n)=O(X_n)$. The number of scale
  groups is at most $[O(1+\log(2L)+\log n)]^d$.
  This dependence survives as $n^{d/2}D_*$ because
  $d\log\log n=O(\sqrt n)$. The [short-box step][boxes10]
  uses common extrapolation parameters and polynomially bounded
  endpoints. The argument relies on its stated Gaussian routine
  and precision estimates.
* **[Tape movement][local6].** Short data for each node are copied
  once. A scan across the retained arrays is charged in the
  outer term. The local calculation has no access to the arrays,
  so there is no further $Y^2$ scan per frequency tuple.

This audit finds no additional leading power of $Y$ under those
hypotheses. As a sensitivity check, if the per-node frequency
work were $Y^{4+\epsilon}$ with fixed $\epsilon>0$, the local
curve in 10.1 would become $(3+\epsilon/2)z+1/(\kappa z)$.
For CM the optimized constant would rise to $\sqrt{6+\epsilon}$.
The distinction between one shared product and separate products
is therefore consequential.

### Reproduce the two frontiers

~~~sh
python3 -IBS notes/241_code/toy_frontier.py --sphere 0 2 5
python3 -IBS notes/241_code/frontier.py 11 2048
python3 -IBS notes/241_code/plot_frontier.py
python3 -BS -m unittest discover -s notes/241_code
~~~

The first command prints the CSV. The second prints changes of
degree or proxy block length and the storage minima. The third
rebuilds the figure. [The tests](241_code/test_frontier.py)
compare the integer bounds with group data, check rounding at
capacity boundaries and verify the plateau search against direct
minimization over the depth parameter at selected bit lengths.

[crt10]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L3-L32
[periods10]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L36-L94
[windows10]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L76-L110
[boxes10]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/windows.tex#L114-L174
[order6]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L3-L8
[change6]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L83-L108
[clearing6]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L21-L42
[levels6]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L78-L134
[local6]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L91-L100
[regular]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L66-L85
[chain]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L73-L104
[isolation]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L48-L59
[cost]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L142-L166
[frequency]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L86-L94
[grouped]: 240_relation-and-gaussian-lattices.md#grouped-sphere-calculation
[weights]: 239_cm-shells.md#first-reproduce-the-gaussian-example-on-paper
[valence]: 239_cm-shells.md#feedback-on-the-published-bound
[shells]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L57-L65
[positive]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L35-L59
[forms]: 240_code/groups.py
[rotation]: 228_twin-rotation.md
[net]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L31-L50
[gate]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/nets.tex#L106-L128
[family]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L7-L21
[primary]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L16-L24
