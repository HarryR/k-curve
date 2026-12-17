# Which toy pairs match the named k1 character tests?

For comparisons with a specific k1 pair, use the fixtures in
[matched.py](238_code/matched.py). Retain the small models from
[the marker experiment](238_marker-histories.md) as controls for
exhaustive checks. Their conclusions about particular collisions need
not extend to a named pair.

## Selection rule

Keep the source and companion in their stated order. Require distinct
split prime field sizes $p,q>128$, point orders $q,p$, and the same
ordering of $p$ versus $q$ as the target. Match both curve constants
exactly. For each field $r$ with its own curve constant $b$, require
the same two bits

$$C_3=[(-3b^2)^{(r-1)/3}=1],\qquad C_2=[(-2b)^{(r-1)/2}=1]$$

in that field. Also match $(v_2(r-1),v_2(r+1),v_3(r-1))$ on each
side. Since the fields split, $v_3(r+1)=0$. Finally match all four
cross-field gcds in the order

$$\gcd(p-1,q-1),\quad\gcd(p-1,q+1),\quad
  \gcd(p+1,q-1),\quad\gcd(p+1,q+1).$$

These gcds give the number of cycles for synchronized generators of
each pair of factors. The two bits determine the contribution of unit
phases to Hurwitz collisions. The test matches the truth values of the
two power-residue tests, without distinguishing the two nontrivial
cubic roots.

| Target | Toy p | Toy q | Constants | Bits on p, q | Four gcds |
|---|---:|---:|---|---|---|
| secp160k1 | 365611 | 366811 | 7, 32 | 00, 10 | 30, 2, 2, 4 |
| secp192k1 | 81799 | 81517 | 3, 32 | 11, 01 | 6, 2, 4, 2 |
| secp224k1 | 529237 | 530599 | 5, 6 | 01, 01 | 6, 4, 2, 2 |
| secp256k1 | 207327247 | 207312577 | 7, 7 | 01, 00 | 6, 2, 16, 2 |

None of the ten earlier default pairs matches this rule. Even looking
only at the bits, the only match is $(229,223)$ against secp192k1.
Its gcds are $(6,4,2,2)$, swapping the two mixed cycle counts relative
to the target.

## Reproduction and limits

The selector minimizes $\max(p,q)$ under the stated constraints.
For gap $g=|p-q|$ the CM equation gives
$4\max(p,q)=(g+1)^2+3f^2$ with $f$ odd and positive and $6\mid g$.
The rebuild enumerates these integers with the necessary congruences,
then verifies both curve orders. This checks minimality without
enumerating point groups.

```sh
python3 -Werror -m notes.238_code.matched
python3 -Werror -m notes.238_code.matched --rebuild
python3 -Werror -m notes.238_code.matched --profiles
```

Use `matched_cover(name)` from the selector in experiments. The quick
check verifies the cached pairs and marks. The profile check runs the
curve-only collision calculation on the eight toy equations. It is
much slower for the last pair. Avoid constructing the full paired grid
for these fixtures.

The selection does not constrain the remaining prime powers, embedding
degrees, order of doubling, non-unit collisions or relationships between
the marks and the correction regions. In particular a toy result about
the full profile count or marked ambiguity cannot certify that count
on the named pair. Those comparisons require separate evidence.

For the four selected toy pairs, the complete profile check found six
shared pairs on the secp192k1 analogue's source equation and zero on
the other seven equations. No additional non-unit pairs occurred. This
outcome was checked after selection, independently of the filters.

## Which correction does an affine transfer measure?

Let $T$ be the source-to-companion map and $S$ the return map, with
both choices fixed. Two point differences answer different questions.

* On the companion, $D_F=T(P+R)-(T(P)+T(R))$ is the adjustment needed
  to transport the source sum. Measuring it this way uses the source sum.
* On the source, $D_E=(P+R)-S(T(P)+T(R))$ is the adjustment needed
  after the return. A separate reverse encoder need not invert $T$.

For nearest transfer let $s$ be the sum of the two centered source
addresses. Write $s=r+\rho f=w+\pi h$, where $r,w$ are centered
modulo $\rho,\pi$ respectively. The forward difference is $[f]B$
because $-\rho=1\bmod\pi$. The return difference is $[h]A$ because
$\pi=1\bmod\rho$. The labels can differ because the two reductions
take place in different cells. In doubling take $R=P$.

Given a measured difference and its mark, the identity represents
zero. For a finite difference $(x,y)$ and mark $(a,b)$, the six
directions have $x^3=a^3$ and $y=\pm b$. The x coordinate selects
the CM rotation and the y coordinate selects the sign. The companion
uses the conjugate rotation. A difference outside these seven points
rejects the proposed seven-direction description for that operation.
Membership alone does not identify a map as nearest transfer.

[Run the check](238_code/transfer_laws.py) with
`python3 -Werror -m notes.238_code.transfer_laws`. For each matched toy
take 512 seeded starts, measuring doubling, adding the mark and adding
a second sampled point. The verifier uses known lifts to compute the
reference carries. The affine measurement uses the two default CM
encoders in opposite directions. The forward tag of the sum verifies
that applying the measured companion adjustment restores its encoding.
This tag cannot be assumed to equal either input tag.

| Across four toys | Cases | Nearest f and h differ | CM forward in seven | CM return in seven |
|---|---:|---:|---:|---:|
| Doubling | 2048 | 1 | 0 | 0 |
| Add mark | 2048 | 2 | 0 | 2 |
| Add second point | 2048 | 3 | 0 | 0 |

Both nearest labels were read correctly from their respective
differences in every sample. Neither CM difference matched its
corresponding nearest difference in any sample. A separate exact
counterexample on every fixture is doubling the source mark. Both
nearest corrections vanish and both CM differences are outside the
seven. This excludes the default affine encoders as replacements for
these nearest transfers. It leaves open whether another affine rule
recovers the nearest correction from a single source point.

## Can a permutation restore a seven-direction correction?

[Run the comparison](238_code/compare.py) with
`python3 -Werror -m notes.238_code.compare`. This test uses only affine
points, the public models and marks, and the default CM encoders. The
starts are drawn from affine x coordinates with a choice of y sign.
There is no nearest-transfer oracle, scalar labeling or point index.

On one curve write $X$ for the expected result, $Y$ for the result
of the other path, and $M$ for the mark. Define $K(O)$ as a separate
identity symbol and $K(x,y)=x^3$. On these curves two points have the
same key exactly when one is a signed CM rotation of the other. The
three cube-root choices handle x, and the curve equation fixes y up
to sign. For each $D$ in the identity plus the six signed CM images of
$M$, test $K(X-D)=K(Y)$. The answers give all corrections in the
frame of X. Independently rotating both sides introduces no other
cases, since a common rotation permutes the correction set.

For the forward comparison take $X=T(P+R)$ and $Y=T(P)+T(R)$.
For the return take $X=P+R$ and $Y=S(T(P)+T(R))$. The same two
independent encoders are used as above. No correction passed either
test on any of 6,144 new cases, or on the four public mark doublings.
Positive controls on each curve inserted all seven corrections and
checked the reduced comparison against all independent rotations.

For example, on the 192 analogue, $A=(1,2)$ and $B=(2,9172)$.
In the companion field of size 81517, $X=T(2A)=(36480,37645)$ and
$Y=2T(A)=(65442,56940)$. The key of Y is 69444. The seven keys of
$X-D$ are 1654, 8606, 22582, 24688, 54465, 70297 and 79178.
Thus even an arbitrary signed CM reorientation cannot repair this
example. This comparison tests the specified maps. It does not test
all possible transfer conventions or recover a nearest carry.

## What does a changing tag buy for repeated doubling?

Suppose a nonidentity source P is encoded by a companion point Q and
some auxiliary state. After every step the companion point must be
exactly twice its previous value. A fixed decoder must recover the
current source point from the current representation. Count any step
index, retained history or other varying context as auxiliary state.

Put $a=\operatorname{ord}_q(2)$ and $b=\operatorname{ord}_p(2)$.
Every nonidentity source point has doubling period a. At steps
$0,b,2b,\ldots$ the companion point is identical, including when Q
is the identity. The source points at those steps have period
$a/\gcd(a,b)$. Distinguishing them requires at least that many distinct
auxiliary states. In particular, for a fixed canonical encoding, returning
to P after a steps requires returning to Q, hence $b\mid a$ when Q
is nonidentity. This divisibility fails in both directions on all
four fixtures.

| Source analogue | a | b | Minimum states from period bound | Bits |
|---|---:|---:|---:|---:|
| 160 | 366810 | 365610 | 12227 | 14 |
| 192 | 81516 | 40899 | 27172 | 15 |
| 224 | 265299 | 529236 | 88433 | 17 |
| 256 | 51828144 | 103663623 | 17276048 | 25 |

This is a necessary condition. It gives no representation achieving
the bound. It does not constrain a single step, corrected companion
updates that change the point, or arbitrary external information
excluded from the model. The matched fixtures were not selected for
doubling periods, so the numerical bounds are specific to these toys.

[The affine operation checks](238_code/affine_operations.py) run with
`python3 -Werror -m notes.238_code.affine_operations`. They verify
signed CM transport using the original tag and the original decoder,
and check reversible row operations using two source registers. They
compare ordinary companion arithmetic with the required point part
of the canonical encoding before any choice of new tag. Neither
addition nor doubling matched in 128 finite samples per direction
per fixture. These samples supply counterexamples. The period proof
independently rules out a small changing tag for unbounded native
doubling under the stated conditions.

## What accumulates along an affine walk?

Write $E,F$ for the source and companion groups of orders $q,p$. Fix
marks $A,B$ and a deterministic point map $T:E\to F$ fixing the identity.
Set $M=T(A)$ for the companion increment. Taking $B$ instead adds the
constant $M-B$ to each local increment discrepancy. The two conventions
differ on all four matched toys.

Start with $X_0=P$, $Y_0=T(P)$ and retain **uncorrected** companion
positions. Apply integer steps $(a_i,b_i)$ in parallel:

$$X_{i+1}=[a_i]X_i+[b_i]A,\qquad
Y_{i+1}=[a_i]Y_i+[b_i]M.$$

The accumulated witness is $W_i=T(X_i)-Y_i$. The local discrepancy is
$d_i=T(X_{i+1})-[a_i]T(X_i)-[b_i]M$. Substitution gives

$$W_0=O,\qquad W_{i+1}=[a_i]W_i+d_i.$$

Thus doubling doubles all previous errors, and translating leaves
them unchanged before the new discrepancy is added. Correcting Y
after every step resets the accumulated witness to zero.

### Exact scalar dependence

Define $T([k]A)=[f(k)]B$ to describe the transfer in scalar coordinates.
If the integer composition is $k\mapsto uk+v$, then

$$W=[f((uk+v)\bmod q)-u f(k)-v f(1)]B.$$

The final bracket is modulo p. Two paths with the same integer affine
map have the same accumulated witness. For a relation modulo q alone
they can differ. In particular, increment then double and double then
increment twice agree. Performing q extra increments changes the witness.

For a decomposition into a wrap term and a transfer-dependent term,
choose canonical integer representatives and set
$g(k)=f(k)-k f(1)\bmod p$. Write $uk+v=qj+r$ with $0\le r<q$. Then

$$W=[g(r)-u g(k)-qj f(1)]B.$$

This decomposition depends on the choice of representatives. The
whole point W is directly measurable without k, f, g or j. Measuring
W does not separately measure either term.

### Full increment walk

For n increments, $W_{n+q}=W_n-[q]M$. If $M\ne O$, the shift
$-[q]M$ has order p since the orders are distinct primes. For each
fixed n modulo q the p witnesses at $n,n+q,\ldots,n+(p-1)q$ are
all the points of F, exactly once. In pq consecutive steps each
witness occurs exactly q times. This concerns accumulated witnesses,
even if the local discrepancies use a much smaller alphabet.

### Repeated doubling

For $a=\operatorname{ord}_q(2)$ and $b=\operatorname{ord}_p(2)$,

$$W_{n+ja}=T([2^n]P)-[2^n(2^a)^j]T(P).$$

For nonidentity P and T(P), a fixed source phase has exactly
$b/\gcd(a,b)$ different witnesses. The earlier metadata lower bound
holds the companion phase fixed instead. Across different source phases
the translated orbits can intersect, so these counts cannot simply be
multiplied by a.

[Run the affine checks](238_code/defect.py) with
`python3 -Werror -m notes.238_code.defect`. The point map here is the
point component of the raw CM encoder. No inverse, tag, lookup table
or hidden address enters the measurement. Each fixture uses 128
affine samples and three controls (identity, mark and its negative).
The verifier checks mixed steps, two paths to the same integer map,
and whole-period jumps by public group orders.

| Toy analogue | Shift after q increments | Distinct witnesses at fixed source doubling phase |
|---|---|---:|
| 160 | (249921,116043) | 12187 |
| 192 | (15727,50664) | 13633 |
| 224 | (60971,44174) | 176412 |
| 256 | (143221677,107212299) | 34554541 |

Each update uses a constant number of points, forward transfers and
scalar multiplications by the current public coefficients. For bounded
coefficients the operations are polynomial in field bit length. The
fixed-phase counts use the multiplicative orders on these toys.

## An area for two directed defects

Write $T:E\to F$ and $S:F\to E$ for the point parts of the two
default affine CM encoders. For $P,R$ on E, put $U=T(P), V=T(R)$ and

$$D=T(P+R)-U-V,\qquad D'=S(U+V)-S(U)-S(V).$$

The earlier return discrepancy is $P+R-S(U+V)$. It equals
$P-S(U)+R-S(V)-D'$, so it includes two round-trip errors.

For a finite point X take the canonical coordinate lifts in its own
field and form $z(X)=\overline{L(x)}L(y)$ in the common Eisenstein
basis. As in [note 82](82_oriented-metrics.md), the coefficient of
$\omega$ is the signed area of the two lifted vectors in lattice units.
Treat an identity as a separate case without affine coordinates.

A joint signed area in the common plane is

$$J(D,D')=\det(\overline{z(D)}, z(D'))=[\omega](z(D)z(D')).$$

Here the brackets extract a coefficient. For $z(D)=a+b\omega$ and
$z(D')=c+d\omega$ this gives $ad+bc-bd$. The conjugation aligns the two
orientations. Under a simultaneous source CM turn, D turns by the
inverse rotation and D' by the forward rotation. The two z values
therefore acquire factors $\omega$ and $\omega^{-1}$. Negation changes
both signs. Their product stays fixed under all six operations. This
uses unit-equivariant lifts. The invariant follows from the symmetry
alone, so it also works for other point pairs transforming oppositely.

Swapping the stored pair preserves J by commutativity. Running the
experiment anew from U,V replaces D with the forward defect at
$S(U),S(V)$. Those need not equal P,R. The symmetry proof gives no
conservation under this change or under doubling the inputs.

[Run the check](238_code/defect_area.py) with
`python3 -Werror -m notes.238_code.defect_area`. The four matched toys
each contribute 128 doublings and 128 additions. All defects were
finite. The 1,024 cases gave no equal individual area magnitudes, even
after dividing each by its field size. All 6,144 signed CM checks
preserved the joint product. Reversing and recomputing preserved the
joint area in zero cases, as did doubling both inputs. These are
sample counts. The exact symmetry argument covers all finite cases
with the stated lift convention.

## First appearance of a local defect

Run `python3 -Werror -m notes.238_code.defect_tree` for the
[tree experiment](238_code/defect_tree.py). Use the point part T of
the default CM transfer and start at the source mark A at depth zero.
Each edge costs one. Measure local errors, without accumulating prior ones:

$$H(P)=T(2P)-2T(P),\qquad I(P)=T(P+A)-T(P)-T(A).$$

These two functions obey an exact constraint from the two paths
to $2P+2A$,

$$2I(P)+H(P+A)=H(P)+I(2P)+I(2P+A).$$

It holds on points before discarding orientations. The fixed increment
is the image of A on the companion. Using the companion mark instead
would translate every increment error by the same point.

### What counts as a node?

A class is identified by the field and $x^3$ modulo that field, with
a separate identity. This quotient by six automorphisms is a set of
orbits. Addition of orbit classes is not defined. For a signed CM
unit u, $H(uP)=\bar u H(P)$, whereas $I(-A)=O$ and $I(A)=H(A)$ is
nonzero on all four matched toys. Even at the root one class has
several increment outputs.

* **Free orientations** allow every representative before a step with
  the mark fixed. Doubling has one output class, increment up to six.
  This is the quotient graph used below.
* **Fixed orientation** carries the actual point between steps and
  drops signs and rotations only when counting outputs. This also
  describes keeping the relative orientation to the mark.

Two different questions give two graphs. In the source walk, emit H or
I and continue at $2P$ or $P+A$. In the recursive walk, use the emitted
defect itself as the new input, switch curves and use that side's mark
and encoder. The latter starts at A and emits points on the companion
at odd depths. The rooted tree of words contains repetitions. The
implementation visits each reachable state once in increasing depth,
so the first edge emitting a given class gives its minimum depth.

A source walk cannot in general discard its source and keep just
the most recent error. For example, in the 192 toy, doubling either
$(3460,1469)$ or $(45770,76296)$ emits the class 40950, but doubling
the resulting source positions emits 65675 and 75460 respectively.
The recursive walk defines a different operation that really does use
the error as its state.

### Complete depth distribution on the matched 192 toy

Here $p=81799$, $q=81517$, $A=(1,2)$ and $B=(2,9172)$. The companion
has $1+(p-1)/6=13634$ classes. In the recursive walk with free
orientations the following counts refer to the **last** operation.
The last column counts first appearances by either operation. It
cannot be obtained by adding the previous two columns.

| Depth | First by doubling | First by increment | First by either |
|---:|---:|---:|---:|
| 1 | 1 | 3 | 3 |
| 3 | 15 | 84 | 98 |
| 5 | 662 | 3338 | 3838 |
| 7 | 6981 | 9413 | 9322 |
| 9 | 819 | 73 | 83 |
| Total | 8478 | 12911 | 13344 |

The other 290 companion classes are unreachable in this recursive
graph. The source walk instead emits 13351 classes, 8567 from doubling
and 12913 from increment. Its last new class appears at depth 13
with free orientations and depth 25 with fixed orientation.

The [depth table](238_code/defect_depths_192.csv) uses the companion
orbit key. The first two depth columns are for the fixed source walk,
the next two for the free source walk and the last two for the free
recursive walk. Empty entries mean unreachable by that last operation.
Classes absent from the file never appear in any of the three walks.
The table is experimental output. It is not an input to the traversal.

The 192 test exhausts these graphs. For the other three matched toys
the script reports fixed-orientation prefixes through depth 16 on
the source walk and 12 on the recursive walk. All transitions use
affine inputs. Exact first-depth counting uses memory proportional
to visited states and distinct emitted classes. Full graph traversal
can take linear space and work in field size, with several transfers
per state. These are measurements of toy graphs, not an efficient
depth formula for an arbitrary large input.
