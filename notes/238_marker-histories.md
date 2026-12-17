# Which CRT markers survive repeated motion?

Use the paired marks from [AUTOS](../AUTOS.md) for fields 79 and 97.
The smaller control uses fields 7 and 13, curve constants 3 and 6,
and marks (1,2) and (2,1). In both cases A has order q over p and B
has order p over q. The two point columns must be supplied together.

For a coordinate field of size r, the minus marker is the quadratic
character of x. The plus marker is the order-d character of x+j in the
quadratic extension, computed by raising it to $(r^2-1)/d$. The choices
$(r,j^2,d)$ are (7,3,4), (13,2,7), (79,7,5) and (97,7,7).
Here “plus” refers to a divisor of the **coordinate field** size plus
one. Both markers depend only on x. A third reading retains y. Each
marker records the identity separately.

## Count starts, including the initial reading

At depth h compare the ordered readings at times 0 through h.
Each observation is made on the moved point. An observer who only
kept the initial markers generally cannot produce the later ones.
The two local histories depend separately on the starting residues
modulo q and p. CRT therefore gives exactly the product of their
class sizes on the full paired space. An interval restriction on k
would require intersecting with that interval as well.

With both x characters on each side, tick 14 on the 79/97 pair gives
the following counts. The entries show A and B class sizes.

| Motion | Start | One step | Two steps | Three steps |
|---|---:|---:|---:|---:|
| Double | 8 × 10 | 2 × 2 | 2 × 2 | 2 × 2 |
| Halve | 8 × 10 | 2 × 4 | 2 × 2 | 2 × 2 |
| Add G | 8 × 10 | 1 × 1 | 1 × 1 | 1 × 1 |
| Subtract G | 8 × 10 | 4 × 1 | 2 × 1 | 1 × 1 |

For **all starts** on this pair, two steps of doubling or halving
leave exactly the independent sign choices. Four steps of either
translation separate all starts. On the smaller pair the initial
characters already distinguish the sign classes and one translation
separates all starts.

## Relations between markers

* Doubling and halving commute with negation. Each x history therefore
  identifies a point and its negative. Exhaustive checks establish
  that no further ambiguity remains at stabilization for the two
  combined x markers on these fixtures. A zero residue has one sign.
* The y reading is invariant under the order-three CM rotation.
  Its fibres are CM orbits here. Both scalar motions commute with CM,
  so even one more step adds no distinction to a y-only history.
* Translation by the mark breaks these symmetries. In particular
  $x(-P+G)=x(P-G)$, so reversing the sign exchanges the two directed
  translation histories for x markers.
* Write D for doubling and I for increment. Then $DI=I^2D$.
  Reversing a length-h walk exchanges a permutation and its inverse,
  taking the old endpoint as the new start. Their class-size histograms
  agree at each depth even when the counts for a fixed start differ.

The [motion check](238_code/motion.py) verifies the point permutations,
refines local classes until no class splits anywhere, and checks their
products against explicit paired histories. A plateau at one reference
does not establish global stability. The [static check](238_code/landscape.py)
covers all 64 initial marker selections. These counts describe exhaustive
toy partitions and say nothing about the cost of locating a class on a
larger curve.

```sh
python3 -Werror -m notes.238_code.landscape
python3 -Werror -m notes.238_code.motion
```

## Does the affine profile determine the doubling correction?

Run `python3 -Werror -m notes.238_code.affine_check` for the
[larger-field audit](238_code/affine_check.py). It counts the orders of
all models $y^2=x^3+b$ with $b\ne0$ at each split prime $128<p<256$.
For each distinct eligible prime order $q\ne p$ it uses one model and
the default marks from `EisensteinCover.from_primes(p,q)`. Both directions
are tested. Each row counts finite points only. The correction is the
carry when doubling the nearest source lift and centering it on the
companion. The verifier uses known lifts only for ground truth.

| p | q | b | Finite points | Distinct profiles | Shared profiles | Shared profiles with different corrections |
|---:|---:|---:|---:|---:|---:|---:|
| 139 | 163 | 2 | 162 | 162 | 0 | 0 |
| 163 | 139 | 2 | 138 | 138 | 0 | 0 |
| 163 | 181 | 32 | 180 | 180 | 0 | 0 |
| 181 | 163 | 32 | 162 | 156 | 6 | 6 |
| 199 | 211 | 3 | 210 | 204 | 6 | 6 |
| 211 | 199 | 2 | 198 | 198 | 0 | 0 |
| 211 | 241 | 32 | 240 | 240 | 0 | 0 |
| 223 | 229 | 20 | 228 | 228 | 0 | 0 |
| 229 | 223 | 6 | 222 | 216 | 6 | 6 |
| 241 | 211 | 178 | 210 | 210 | 0 | 0 |

Over field 181 with mark $(1,24)$, the points $(147,154)$ and $(144,125)$
both have profile $(67,49,155,115)$. Their doubled nearest lifts are
$4+6\omega$ and $14+4\omega$. The first stays centered. The second
reduces to $-1-7\omega$ by subtracting $\pi=15+11\omega$. The corrections
are therefore 0 and 1.

All 18 ties are pairs whose two coordinate lifts differ by a common
Eisenstein unit. This rotation disappears from the four squared lengths.
The profile is independent of the source mark. The correction depends
on it. Changing the source mark to $[v]A$ relabels the same point by
$v^{-1}$ modulo q. Across all nonidentity source marks, exactly 30 marks
on each of the three models with ties preserve the correction in every
tie. The denominators are 162, 210 and 222 respectively.

The default CM encoders, used independently forward and backward around
companion doubling, reproduce the nearest-transfer discrepancy at zero
of 1,950 finite points. The auxiliary 238 marker check uses the least
positive nonsquare and the smallest odd prime divisor of p+1 for each
source field. The polynomial degree check tests only expressions of
the form $xy f(y^2)$ for the field image of the correction. On every
model the minimum degree of f reaches the interpolation maximum.
These tests exclude specific representations. The original affine
coordinates retain distinctions lost by the four lengths.

## Exact counts from affine ratios

Fix $E:y^2=x^3+b$ over $\mathbb F_p$ of prime order $q>3$. Count finite
points only. Include one extra class if the identity gets a separate flag.
The [count check](238_code/profile_counts.py) covers **every** eligible
$b$ for $128<p<256$, extending the ten default models above to 325
equations. It verifies that these exhaust the equations by independent
point counts. It also checks every nonidentity source mark for each
equation. The results below concern the nearest transfer, doubling and
nearest return with zero shift.

### From a field ratio to six equal-profile pairs

Write $L$ for the canonical coordinate lift. As in [note 230](230_profile-scale.md),
the four readings specify the Gram matrix of $(L(x),L(y))$. Equal
profiles imply a common norm-one multiplier in $\mathbb Q(\omega)$.
Its denominator can be nontrivial. Since $x=0$ or $y=0$ would give
3- or 2-torsion, both coordinates are nonzero. Reducing the cross
product of the two lifts modulo $\pi$ shows that a distinct partner
must have the form $(ax,ay)$ with $a\ne0,1$ in the coordinate field.

For each inverse pair $\{a,a^{-1}\}$ retain the smaller integer residue.
The case $a=-1$ is impossible since it forces $x=0$. Subtract the
two curve equations to obtain

$$s_a=x^3=b(1+a)/a^2,\qquad y^2=s_a+b.$$

Keep the ratio only if $s_a$ is a nonzero cube and $s_a+b$ a nonzero
square. For **one** choice of roots $x,y$, put
$u=L(x),v=L(y),U=L(ax),V=L(ay)$. The final exact test is

$$N(u)=N(U),\qquad uV=Uv.$$

This is sufficient because $U/u$ then has norm one and carries both
limbs to their partners. It uses coordinate lifts alone. All three
choices of the cube root and both signs of the square root give the
same test result. They rotate the x limbs together and change both
y signs together. The audit checks unit equivariance of the nearest
lifts at every residue.

Let $m$ count the passing inverse pairs. Each contributes six pairs
of points. Across the audited range these pairs are disjoint, checked
directly on their endpoints. Therefore the **number of distinct profiles**
is

$$D=q-1-6m.$$

For a count outside this range, first check disjointness. In general
build the graph with the six edges per passing ratio and count its
components including isolated vertices. Subtract $|C|-1$ for each
nontrivial component $C$ from $q-1$. This also covers a triple collision.

The unit contribution to $m$ is one exactly when $-3b^2$ is a cube
and $-2b$ a square, by the order-six case of note 230. Counting only
units would miss the extra rational phases on some equations.

### Why all six agree or all six disagree

Let $h_A(P)$ denote the correction for source mark $A$. Signed CM
acts by $P\mapsto[\epsilon]P$ and carries the correction to
$\epsilon h_A(P)$ since centering commutes with units. The six
choices above form one signed CM orbit of pairs. Equality of their
corrections is consequently constant across the orbit. For one
representative $(P_a,Q_a)$ per passing ratio the **number of ambiguous
profiles** on these models is exactly

$$B_A=6\sum_a [h_A(P_a)\ne h_A(Q_a)].$$

This counts each conflicting profile once. Twice as many finite
points occur in conflicting profiles. For general overlapping edges
count each component with multiple correction values once.

The correction comparison requires marked geometry. In the verifier,
let $i_a,j_a$ be the known labels of this pair and put
$C(t)=\operatorname{round}(2(t\bmod\rho)/\pi)$ using centered
Eisenstein remainder. For mark $[v]A$ the comparison is between
$C(i_a/v)$ and $C(j_a/v)$ with division in $\mathbb F_q$.
This is a counting check with known toy labels. It does not furnish
a way to obtain a correction from an unknown point.

For one passing ratio, put $r=j_a/i_a$ and
$S_c=\{t\in\mathbb F_q^\times:C(t)=c\}$. The number of marks with
no conflict is $\sum_c |S_c\cap r^{-1}S_c|$. Each of the six unit
terms has the same size, by rotation. The three occurrences of 30
in the default audit have different decompositions.

| $(p,q,b)$ | Both zero | Both equal to a specified unit | Total agreeing marks |
|---|---:|---:|---:|
| (181,163,32) | 18 | 2 | 18 + 6 × 2 = 30 |
| (199,211,3) | 12 | 3 | 12 + 6 × 3 = 30 |
| (229,223,6) | 6 | 4 | 6 + 6 × 4 = 30 |

For multiple ratios the same inverse mark multiplier must work for
all comparisons. For example at $(p,q,b)=(229,223,39)$ the ratios
24 and 95 each pass. There are 210 profiles. Of the 222 possible marks,
54 give six ambiguous profiles and 168 give twelve. None give zero.

### All equations with the toolkit's default mark

| Distinct profiles | Ambiguous profiles | Equations |
|---|---:|---:|
| $q-1$ | 0 | 217 |
| $q-7$ | 0 | 18 |
| $q-7$ | 6 | 87 |
| $q-13$ | 6 | 2 |
| $q-13$ | 12 | 1 |

Run `python3 -Werror -m notes.238_code.profile_counts` to compare
the ratio predictions with full profile partitions and every mark.
The counts depend on the affine model and, for conflicts, the mark.
An isomorphism between two equations need not preserve the canonical
coordinate lifts.

### Exact points in ambiguous profiles

The [pair catalogue](238_code/ambiguous.csv) gives one row per shared
profile with unequal corrections. Each correction uses coefficients
$(a,b)$ for $a+b\omega$. The last four entries give the common profile.
The 325 equations with default marks contribute 546 pairs, comprising
1,092 marked affine points. The alternate mark $(151,152)$ on the
field-229 model with constant 39 adds 12 pairs. The alternate mark
$(74,154)$ on the model with constant 6 adds none. Models with zero
conflicts have no rows.

For any fixed model and mark in the audit, the affected points form
whole signed CM orbits. Their membership is therefore determined by
$x^3$ alone. Each listed value represents all three cube roots and
both signs of y on that curve. The profiles pair points across orbits.

| p | q | b | Mark | Values of x³ modulo p |
|---|---|---|---|---|
| 181 | 163 | 32 | (1,24) | 27, 154 |
| 199 | 211 | 3 | (1,2) | 42, 157 |
| 229 | 223 | 6 | (2,48) | 11, 218 |
| 229 | 223 | 6 | (74,154) | none |
| 229 | 223 | 39 | (4,65) | 43, 186 |
| 229 | 223 | 39 | (151,152) | 42, 43, 115, 186 |
| 229 | 223 | 66 | (4,78) | 108, 121, 177, 212 |
| 229 | 223 | 155 | (5,76) | 17, 212 |

The other seven default equations from the first audit have no affected
points. On the first three rows the affected set is exactly the locus
$x^6=-3b^2$. This shortcut depends on the model and mark. Membership
in the set only says that the profile alone loses the correction.

Regenerate with `python3 -Werror -m notes.238_code.ambiguous > notes/238_code/ambiguous.csv`.
The [exporter](238_code/ambiguous.py) uses known toy labels for verification.

### Curve equation alone, without sweeping the field

[affine_locus.py](238_code/affine_locus.py) accepts just $p,b$. For example
`python3 -Werror -m notes.238_code.affine_locus 229 39` produces twelve
pairs. It uses the closed-form j=0 curve order and factors at most
fourteen cubics. It reads no catalogue, mark, scalar labels or transfer
addresses. It gives exactly the **shared-profile pairs**. The independent
audit in [profile_counts.py](238_code/profile_counts.py) checks the
endpoints against all 325 eligible models and verifies that each pair
has conflicting corrections for at least one source mark.

Here is why the short list suffices for these fields. Write the common
norm-one phase as $n/d$ in lowest terms in the Eisenstein integers.
Then $d$ divides both coordinate lifts and $N(n)=N(d)$. Inert primes
and the ramified prime cannot divide the denominator since they would
also divide the numerator. At each split prime the numerator must take
the conjugate factor. Thus $n$ is a unit times $\bar d$.

* **Small denominator.** Below 13 the only possible norms are 1 and 7.
  Norm 1 gives one order-six phase up to inversion. At norm 7 choose
  $d=3+\omega$ by exchanging the endpoints if necessary. Its six phases
  are $\epsilon\bar d/d$ for the six units $\epsilon$. Reduce each
  phase to $a$ in the coordinate field and use the cubic for $x$ above.
* **Large denominator.** Write the lifts as $dU,dV$. Each canonical lift
  has norm at most $p/3$, so $N(U),N(V)\le p/39<7$ for $p<256$.
  The nonzero norms below seven are 1, 3 and 4. Up to units choose
  $U,V$ from $\{1,1-\omega,2\}$. Their quotients give at most seven
  slopes $t$ up to units. Solve $x^3-t^2x^2+b=0$ and restore all six
  signed CM images. Any omitted unit on the slope is obtained by these
  images.

Finally compare the actual four readings only among the resulting
candidates. This removes extraneous roots. The fourteen-cubic bound
uses the upper field-size limit. It is not a size-independent bound.
The equation alone cannot specify which of these pairs disagree for
a selected mark. For instance, the equation with $p=229,b=39$ has six
conflicts with mark $(4,65)$ and twelve with mark $(151,152)$.

### Scaling with the field size

For split primes $p>3$ and prime-order $j=0$ curves of order $q>3$,
use a variable cutoff $T$ on the **norm** of the reduced denominator.
The number of nonzero Eisenstein integers of norm at most $R$ is
$O(R)$ because $a^2-ab+b^2\ge(a^2+b^2)/2$. Quotienting by units
and conjugation changes only constant factors.

* $N(d)\le T$ gives $O(T)$ denominators. Each supplies at most six
  phases, each requiring at most one cubic.
* $N(d)>T$ forces $N(U),N(V)\le p/(3(T+1))$. This gives
  $O(p/T)$ choices per limb. Forming all ordered limb pairs costs
  $O((p/T)^2)$ before deduplicating the slopes. Each slope requires
  one cubic.

Thus a fixed cutoff would give quadratic work in forming limb pairs.
Instead choose $T=\lfloor(p/3)^{2/3}\rfloor$. Then

$$O(T+p^2/T^2)=O(p^{2/3}).$$

The code keeps the short cutoff of 12 for the original interval.
Each cubic yields a bounded number of candidate points after symmetry
expansion. Each profile contains at most three points because its slope
cuts the curve in at most three points. Hence the number of points
in shared profiles, and therefore also the number with ambiguous
corrections for any mark, is $O(p^{2/3})$. Relative to $q-1=\Theta(p)$
this is an $O(p^{-1/3})$ upper bound on the fraction. It is not a
prediction that this many collisions occur.

The implementation stores $O(p^{2/3})$ field-sized records. With
expected polynomial-in-log-p arithmetic for fixed-degree finite-field
factorization and root extraction, the expected bit cost is
$O(p^{2/3}\operatorname{polylog}p)$. In terms of the input bit length
$n$, the bound is exponential, $O(2^{2n/3}\operatorname{poly}(n))$.
This estimate covers the curve-only locus. It excludes the exhaustive
reference check and the separate task of selecting conflicts for a mark.

Run `python3 -Werror -m notes.238_code.locus_scaling` for the
[scale check](238_code/locus_scaling.py). The six fixtures were selected
to have the order-six collision locus. The cubic budget counts distinct
ratios and slopes before the power-residue filters.

| p | b | Ratios | Slopes | Cubic budget | Shared pairs |
|---:|---:|---:|---:|---:|---:|
| 349 | 18 | 19 | 7 | 26 | 6 |
| 1063 | 3 | 43 | 7 | 50 | 6 |
| 4159 | 3 | 97 | 31 | 128 | 6 |
| 16447 | 3 | 259 | 83 | 342 | 6 |
| 65557 | 5 | 649 | 215 | 864 | 6 |
| 262261 | 2 | 1633 | 621 | 2254 | 6 |

### Finding six pairs versus certifying completeness

The six scaling examples were selected for the same unit-phase family.
Its count is exact with two modular powers, implemented by
`unit_pair_count(p, b)`. Take $a$ of order six. Since $a^2=a-1$,
$s=b(1+a)/a^2$ satisfies $s^2=-3b^2$ and $s+b=2b/a$.
The first is a cube exactly when $s$ is a cube, and $-1/a$ is a square
since it has order three. Therefore the count of **unit-phase pairs** is

$$6[(-3b^2)^{(p-1)/3}=1\bmod p]\,[(-2b)^{(p-1)/2}=1\bmod p].$$

One cubic and a square root supply representatives when both tests pass.
Changing $b$ to $bt^6$ preserves both tests. Canonical lifts need not
respect this rescaling, so the contribution of non-unit phases can change.

The [independent census](238_code/locus_distribution.py) uses full Gram
matrices as a reference across every equation in six chosen sextic classes.
Run `python3 -Werror -m notes.238_code.locus_distribution`.

| p | q | Unit pairs | Equations with 0 pairs | With 6 | With 12 |
|---:|---:|---:|---:|---:|---:|
| 349 | 313 | 0 | 58 | 0 | 0 |
| 349 | 373 | 6 | 0 | 57 | 1 |
| 1033 | 1087 | 0 | 169 | 3 | 0 |
| 1063 | 1129 | 6 | 0 | 175 | 2 |
| 4111 | 4003 | 0 | 669 | 16 | 0 |
| 4159 | 4243 | 6 | 0 | 682 | 11 |

At fixed $(p,q)=(349,373)$, constants 18 and 63 give six and twelve
respectively. At $(1033,1087)$, constants 5 and 329 give zero and six.
In these selected families 33 of 1,843 equations have additional pairs.
This proportion is descriptive, with no assumption about other families.

### A smaller bound on mean output size

Fix p and one sextic class of prime order greater than three. Average
uniformly over its $(p-1)/6$ distinct constants b. A reduced denominator
$d$ of norm $D$ divides $L(x)$, so $L(x)=dU$ with $N(U)\le p/(3D)$.
This gives $O(p/D)$ possible x coordinates **across the entire class**.
For each of the at most six phases from d, the reduced multiplier a
forces $b=a^2x^3/(1+a)$. The excluded case $a=-1$ would require
$x=0$. Each x therefore contributes at most two y choices for one b.

There are $O(R)$ denominators with $R\le D<2R$. The total contribution
of a dyadic band to the number of pairs across all b is $O(Rp/R)=O(p)$.
There are $O(\log p)$ bands since $1\le D\le p/3$. Dividing by the
class size bounds the **mean number of pairs** by $O(\log p)$. This
also bounds the mean number of conflicting profiles for any choice of
marks. It does not give a logarithmic-time completeness check for a
specified equation. The worst-case cubic budget remains an upper bound
for the current method, with no matching lower bound established here.
