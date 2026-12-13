# Aligned addition on the trace quotient: the consumer for the nontrivial modes

> **Built + verified** (expert-supplied identity; all 169 target pairs + 144 point pairs
> on `toy(7,3)`, `k=12`; [55_code/aligned_trace.py](55_code/aligned_trace.py)). New API:
> `CMTrace.modes` / `CMTrace.trace_of_sum`. Answers note
> [34](34_cm-orbit-fourier-capability.md)'s "consumer?" and closes the alignment gap of
> notes [37](37_cm-quotient-ladder-is-xtr.md)/[38](38_quotient-survival-orientation-levels.md).

## The identity

Write $L/K$ for the relative extension and $\sigma$ for its
marked cyclic generator. If the relative order is $d$ and $K$
contains a primitive $d$th root $\eta$, define
$A_j(t)=\sum_r\eta^{-jr}\sigma^r(t)$. For characteristic prime to
$d$, Fourier inversion turns multiplication into

$$
A_j(tu)=\frac1d\sum_i A_i(t)A_{j-i}(u),
$$

with indices modulo $d$. If an anchor supplies a nonzero
$\gamma$ with $\sigma(\gamma)=\eta\gamma$, the normalized modes
$A_j/\gamma^j$ lie in $K$. Wraparound in the convolution
multiplies by the shared constant $\gamma^d$. The formulas below
specialize this construction to the cubic CM action used by
`CMTrace`.

The nontrivial CM-orbit Fourier modes `A_1, A_2` (note 34's `Π_j`) had no realized
consumer — only `A_0 = S(P)` (the XTR trace, `CMTrace`) was used. They have one. With
`σ(t)=t^{p^{k/3}}` and the unnormalized modes `A_j(t)=Σ_r η^{−jr} σ^r(t)` (`A_0=S`),
finite-Fourier inversion gives

```
3·S(tu) = S(t)S(u) + A_1(t)A_2(u) + A_2(t)A_1(u).
```

The cross terms of `Σ_j A_j(t)A_{−j}(u)` vanish by character orthogonality except the
three with the **same** conjugate index. Since `e(P+R,Q)=e(P,Q)·e(R,Q)=tu`, this computes
`S(P+R)` from the **oriented modes** of `P` and `R` — **no new pairing**. Verified on all
169 ordered pairs of the order-13 target.

## What it resolves

Notes 37/38 found that the trace `S` supports **powering** (the `O(log m)` XTR ladder
`S↦S([m]P)`) but **not** binary addition: from `S(P), S(R)` alone you cannot tell which
of `S(P+R), S(P+ψR), S(P+ψ²R)` is meant — the relative orbit **alignment** is missing.
The identity supplies exactly that: the nontrivial modes `(A_1,A_2)` carry `P`'s orbit
**orientation**, and the aligned product reads off `S(P+R)`. So the trace quotient has
**both** operations — powering (`trace_ladder`, needs only `S`) and addition
(`trace_of_sum`, needs the modes). Rotating both inputs by the CM action `ψ` leaves
`S(P+R)` fixed; rotating one changes it (picks a different orbit member of `P+R`) —
alignment is relative, and orientation is **never recovered from the trace**, only
carried from the marked point (notes 38/39 stand).

## The API (`draft/cmtrace.py`)

- `modes(P)` → `(A_0, A_1, A_2)` of `t=e(P,Q)`, one pairing; `A_0 == trace(P)`.
- `trace_of_sum(modes(P), modes(R))` → `S(P+R)`, no new pairing, via the identity.
- `modes_of_sum(modes(P), modes(R))` → the **full** `A(P+R) = A(P)⋆A(R)` (`Z/3`
  convolution `(a⋆b)_j=⅓Σ_i a_i b_{j−i}`); `trace_of_sum` is its **`j=0` slice**.
- `modes_of_multiple(modes(P), m)` → `A([m]P)=A(P)^{⋆m}` by binary exponentiation from
  `A(O)=(3,0,0)`, `O(log m)`, no pairing — the oriented counterpart of `trace_ladder`.

Verified (self-test): `trace_of_sum == trace(P+R)` on all 144 point pairs; `A_0==trace`;
`modes_of_sum == modes(P+R)` and `modes_of_multiple == modes([m]P)`; the
both-rotate-fixed / one-rotate-changes alignment behaviour. **No efficiency win** over
powering `t` (note 56: `t=(A_0+A_1+A_2)/3`); these are the tidy operator form, kept for
API symmetry and callers that propagate orientation.

## Shipping scope (honest, per the expert)

This is a genuine computation for `A_1, A_2`, but **not** a new hardness assumption or a
demonstrated compression win, and **not** a reason for a general `WeilRep` class on
performance grounds:

- if a caller already holds `t, u`, multiplying and taking the trace is simpler;
- if storage is the goal, three full modes are redundant (inverse Fourier recovers `t`;
  an orbit of 3 needs only a 2-bit branch label beyond its trace);
- the real use is **alignment-sensitive trace arithmetic**: a caller that *retains modes*
  and needs aligned products/correlations (e.g. accumulating `S` of a sum of oriented
  points without re-pairing). `modes`/`trace_of_sum` is that helper; nothing larger is
  justified yet. Reference: [XTR and tori](https://eprint.iacr.org/2021/1659.pdf).

## A three-point relation determines the cubic of alignments

Take the same three marked points through each representation:
$R=P+Q$ on a prime-order CM eigenline, with $P,Q\ne O$.
On the scalar side the relation is $r=p+q$. On the trace side,
write $s=S(P)$, $t=S(Q)$, and $U_i=3S(P+\psi^i Q)-st$.
The two nontrivial Fourier weights give

$$
U_i=B\rho^i+C\rho^{-i},\qquad
B=A_2(P)A_1(Q),\quad C=A_1(P)A_2(Q),
$$

where $\rho$ is the cube-root phase for $\psi$ on $A_1$ on the
chosen line. The invariant product $BC$ is determined by the two
input traces and the XTR involution $\iota$ of the trace field
from [Note 35](35_decisional-orbit-fingerprint.md):

$$
\kappa=BC=(s^2-3\iota(s))(t^2-3\iota(t)).
$$

One observed relation, given by $S(R)$, determines the remaining
coefficient. Compute $u=3S(R)-st$ and $D=u^3-3\kappa u$.
Then the three centered alignment values are the roots, with
multiplicity, of

$$
Z^3-3\kappa Z-D.
$$

Indeed $D=B^3+C^3$. This computes the unlabelled family of
alignment outputs using the **three compressed traces** in the
same field. It uses neither another pairing nor the full oriented
modes. Dividing the cubic by the known factor $Z-u$ gives the
quadratic for the other two alignments.

The shared point frames supply a geometric phase label if a
representative for each CM orbit is already chosen. At a nonzero
abscissa, re-encoding $Q$ and $\psi^i Q$ gives the abscissa ratio
$\beta^i$ from the scale and first fold column. Note 40's line
frame gives the exponent converting this geometric root into
$\rho^i$. This labels the relative rotation independently of the
scalar index. It is an endpoint check using the complete CF fold.
The behavior of partial folds for this joint readout remains open.

On a common prime-order line with orbit-separating $S$, the
alignment values are distinct when $P$ and $Q$ belong to different
CM orbits. Equality between two outputs means
$p+\lambda^i q=\lambda^h(p+\lambda^j q)$ for $i\ne j$.
If $P,Q\ne O$, the two nonzero coefficients in this equation
force $q/p$ to be a cube root of unity. In the shared-orbit case
the three outputs come from $[2]P$ and two orbit mates of $-P$,
so one value repeats. The order-13 check verifies all 144
nonzero input pairs, with 120 single and 24 double occurrences of
the observed alignment value. The scalar ratio is used to describe
the exceptional locus in the proof. The compressed calculation
uses only trace values.

## A shared anchor for a set of relations

The two opposite Fourier weights form a separable matrix across
the points in the set. Write $B_{ij}=A_2(P_i)A_1(P_j)$ and
$K_j=A_1(P_j)A_2(P_j)$. Then

$$
B_{ij}B_{jk}=K_j B_{ik}.
$$

The factors $K_j$ are available from the individual traces.
Consequently, aligned edge products on a spanning tree with
nonzero intermediate $K_j$ determine the edge products between
any two vertices. To measure a directed edge from $T$ to $P$,
use the two labelled traces $S(T+P)$ and $S(T+\psi P)$ together
with $S(T),S(P)$. In the centered notation of the previous section,

$$
B_{TP}=\frac{U_1-\rho^{-1}U_0}{\rho-\rho^{-1}}.
$$

The marked CF abscissa and the eigenspace frame specify which
rotation gives $U_1$. With only $U_0$, the equation gives the
sum of the two edge weights. Their product is known, so the
weights are determined up to exchange.

A common anchor also makes the full addition fold closed in
the trace field. Choose $T$ with both nontrivial modes nonzero,
let $\gamma=A_1(T)$ and retain the shared constant $D=\gamma^3$.
Represent each input by

$$
(s,b,c)=\big(S(P),A_1(P)/\gamma,A_2(P)/\gamma^2\big).
$$

All three entries are fixed by $\sigma$, since numerator and
denominator in each quotient have the same Frobenius weight.
The marked edge measurement gives $b=B_{TP}/K_T$.
When $b\ne0$, the third coordinate is
$c=(s^2-3\iota(s))/(Db)$, so only $s$ and $b$ need to be retained
per input in this chart. The identity has coordinates $(3,0,0)$.

Convolve two such states $(s,b,c)$ and $(t,d,e)$ as

$$
\frac13\big(st+D(be+cd),\;sd+bt+Dce,\;se+bd+ct\big).
$$

Each term whose weights wrap modulo three picks up $D$. The
result is the state of the sum, and can be folded again. The
marked CM action is $(s,b,c)\mapsto(s,\rho b,\rho^{-1}c)$.
Thus a set of points calibrated to one anchor can evaluate later
relations in the same coordinates, including reassociation of sums
and known multiples by binary powering. A change to another
nonzero anchor with $\gamma'=r\gamma$ uses $r\in\operatorname{Fix}(\sigma)$:
rescale $b,c$ by $r^{-1},r^{-2}$ and $D$ by $r^3$.

On the order-13 fixture, one calibrated anchor and two labelled
relations per input suffice for all 121 ordered pairs with neither
input equal to the anchor and all 1,728 ordered triples of nonzero
inputs. The labelled relation traces are calibration inputs.

## Resolving the phase from a partial CF fold

Suppose the orbit is given by an abscissa reference and its
ordinate $y$. Write $X_i$ for the three exact lifts of the
cubic rotations of that reference and $Y$ for the exact lift
of $y$. A prefix fold with first column $(A,C)$ gives a
certificate on these three lifts. If an orbit member extends
the prefix with suffix column $(U,V)$ and scale $s$, then
$Y=sC(U+(D/C)V)$ and $AY-CX_i=\pm sV$. The geometric-series
bound for a canonical suffix in [Note 64](64_exact-cf-gap-recovery.md#asymptotic-cost-of-a-missing-suffix)
therefore implies

$$
4N(C)N(AY-CX_i)\le 3N(Y).
$$

A candidate that violates the inequality can be discarded
without its CF address, the scale, the suffix, or the total
depth. For a known remaining length $k$, multiply the right
side by $(1-3^{-k})^2$. The three abscissa lifts have pairwise
distance $\sqrt3\,|X_i|$, so the cone contains at most one of
them once $N(C)>|Y|/|X_i|$. A singleton provides an exact
rotation label relative to the reference.

| Cohort | Eligible points | Cone resolved before termination | Cone resolved on first digit | Exact first-digit prefix oracle |
| --- | ---: | ---: | ---: | ---: |
| $y^2=x^3+2$ over $\mathbb F_{19}$ | 6 | 6 | 6 | 6 |
| $y^2=x^3+3$ over $\mathbb F_{79}$ | 84 | 72 | 66 | 66 |
| $y^2=x^3+5$ over $\mathbb F_{103}$ | 96 | 93 | 88 | 90 |
| secp256k1, seeded sample | 64 | 64 | 49 | 51 |

Eligibility requires nonzero abscissa and ordinate and at least
two digits. The secp256k1 sample had median depth 78. Supplying
the total length did not change these counts. The full-word
oracle precomputes every candidate address as a control. The
cone uses only their coordinate lifts. The orbit reference
already supplies the three geometric candidates, so this test
measures how far into a word one must read to label an orbit.
It makes no claim of recovering an orbit reference from a
trace or of distinguishing an unknown scalar.

## Native arithmetic in the fixed subfield

Let $L$ be the pairing field and $K=\operatorname{Fix}(\sigma)$
for the marked order-three action. The construction needs a
generator of $K$ over the base field. A trace can give one if
it generates the whole fixed field. Otherwise choose a separate
generator of $K$. Its minimal polynomial defines the native
model, and its powers give the basis for converting values
between that model and $L$.

Convert the calibration traces and the anchor constant $D$ once.
The normalized coordinates, their fold, and the XTR involution
$\iota$ then live in $K$. The same conversion applies to
`CMTrace.trace_ladder` and `orbit_cubic`. Pairing values and
unscaled nontrivial modes still live in $L$. The cubic degree
comes from the relative order of $\sigma$. The number of
base-field coefficients used for a trace is the degree of $K$
over the base field.

The `draft/` API exposes two context-bound types. Call
`cm.native_trace(P)` for an `XTRTrace`, which supports
powering by a known scalar. Call `cm.native_modes(P)` for an
`XTRModes`, which retains orientation and supports target-group
multiplication and powering. For example, `(a * b).trace`
gives the native trace of the product of two oriented values.
`(a * b).to_pairing()` embeds and reconstructs the full target
value. Both operations use the basis owned by the same
`CMTrace` context. The context chooses its normalization from
the Frobenius eigenspace, independently of any calibration
point. For legacy callers, `cm.trace_ladder(S, m)` accepts and
returns an ambient element while computing in the fixed field.

### Recovery paths

`modes.to_ambient_modes()` is the inverse of
`cm.to_native_modes()` in the same context. It undoes the
basis scaling directly. `trace.pairing_orbit()` instead
factors the orbit cubic and returns the distinct target
representatives as a set.

For a trace $s$ and native weights $b,c$, the identity
$Dbc=s^2-3\iota(s)$ recovers one weight when the other is
nonzero. `cm.complete_modes(trace, weight_one=b)` and its
`weight_two` counterpart use this redundancy and check that
the reconstructed value belongs to the pairing subgroup.
A different valid conjugate passes the same check. When
the retained weight vanishes on a nonidentity orbit, this
identity leaves the alignment unresolved.

### Verification and timing fixtures

- Embedding native values back into $L$ reproduces the ambient
  fold, the orbit cubic, and the ladder outputs. The test also
  checks the coordinate conversion for each subfield of its
  ambient model.
- On the toy timing fixture, the normalized chain and the existing
  XTR ladder ran about five times faster in the native model.
  Direct multiplication of pairing values followed by one trace
  was faster than the normalized chain. Timings exclude calibration,
  basis conversion, and pairing.
- In the combined check, four first-digit labels selected the
  coefficient $\rho^i$ for supplied relation traces. The native
  states reproduced all 16 ordered pair traces. Curve parameters,
  field degrees, and timings are reported by the script.

## Operation sequences across the cubic fold

Let $P,R$ lie on the marked source line and $Q$ on the dual
line. Put $t=e(P,Q)$ and $u=e(R,Q)$. Choose the Eisenstein unit
$\epsilon\in\{\omega,\omega^2\}$ whose scalar on the source
line matches the target Frobenius $\sigma$. The eigenline
frame fixes this comparison. The Rosati adjoint is conjugation,
so the same target step can be made on either side:

$$
\sigma(t)=e([\epsilon]P,Q)=e(P,[\bar\epsilon]Q).
$$

Applying the same unit to both source arguments preserves the
target value because $\epsilon\bar\epsilon=1$. The Eisenstein
roots label the relative action. The target eigenspace basis
element $\gamma$ instead satisfies $\sigma(\gamma)=\eta\gamma$
and $\gamma^3=D\in K$.

### Power first or fold first

For known integers $a,c$, the source sequence
$P\mapsto[a]P$, $Q\mapsto[c]Q$, then pairing, gives
$e([a]P,[c]Q)=(t^a)^c=t^{ac}$. If only the trace is
needed, pair once, fold to $S(t)\in K$, and apply the XTR
ladder with exponent $ac$. The two routes give the same
trace because raising to a power commutes with $\sigma$.
The ladder acts on the orbit and computes $S(t^{ac})$.

### Multiply, then fold, or carry orientation through the fold

The source sequence with two inputs is

$$
e([a]P+[b]R,[c]Q)=(t^a u^b)^c.
$$

One route forms that product in $L$ and then takes its trace.
In the native route, decompose $L=K\oplus\gamma K\oplus\gamma^2K$.
Keep the normalized invariant and two weights in $K$ and
multiply their cubic expressions with the rule $\gamma^3=D$.
In the code, with `Q` fixed by `cm`:

```python
T, U = cm.native_modes(P), cm.native_modes(R)
result = ((T ** a) * (U ** b)) ** c
trace = result.trace
```

Those three slots together use the full dimension of $L$.
Keeping only the invariant reduces the dimension to $[L:\mathbb
F_p]/3$. If both inputs are folded that far first, the relative
rotation is missing. The possible product traces are
$S(t\,\sigma^i(u))$, indexed by the three relative CM phases.
A mark can select an alignment. Without a mark, the traces of
those candidates can coincide. This is the distinction between
a smaller trace and an oriented product in smaller-field coordinates.

## Factor the six-way transform into cubic and sign stages

In the XTR setting write $\tau(z)=z^q$, with
$\sigma=\tau^2$ and $\kappa=\tau^3$. The latter acts on the
pairing subgroup by $t\mapsto t^{-1}$. The two commuting
actions generate the order-six orbit. Their fixed fields give
the sequence

$$
L \supset K=L^{\langle\sigma\rangle}
\supset K_0=K^{\langle\kappa\rangle},\qquad
k\longrightarrow k/3\longrightarrow k/6.
$$

The cubic trace $S(t)$ is an element of $K$. Inversion acts on
it by the quadratic involution $\iota=\kappa|_K$, so
$S(t^{-1})=\iota(S(t))$. The even and odd parts
$S_\pm=(S\pm\iota(S))/2$ locate where the inversion sign goes.
The cubic trace retains both parts. Projecting onto the even
part loses the odd channel. For a nonidentity element of the
odd prime-order pairing subgroup, inversion lies outside the
order-three orbit, so the odd part is nonzero when the trace
separates cubic orbits.

An unordered sextic orbit can be retained by
$(S_+,S_-^2)$ in $K_0$: the two cubic traces are the roots of
$(Z-S_+)^2-S_-^2$. The even part alone only records their
average. With the signed odd part restored, their ordering
relative to the original cubic trace is restored as well.

For the reversible transform, keep the three cubic weights and
split each into even and odd channels:

$$
T_{j,b}(t)=\frac{A_j(t)+(-1)^b\kappa(A_j(t))}{6}.
$$

These are the six Fourier projectors of $\tau$, indexed by
$(j\bmod3,b\bmod2)$. The Eisenstein character labels $j$,
while $b$ labels inversion parity. The parity split commutes
with the cubic split. This is a mixed-radix factorization of
the orbit DFT.

To compose in $K_0$, choose a weight-one, even eigenvector
$\gamma$ and a weight-zero, odd eigenvector $\delta$. Each
$T_{j,b}/(\gamma^j\delta^b)$ lies in $K_0$. Multiply these
coefficients by convolution on the two indices, using
$\gamma^3\in K_0$ and $\delta^2\in K_0$ as the two wrap
factors. In particular, two odd inputs contribute to an even
output, just as opposite cubic weights contribute to the
cubic invariant. Dropping a channel early can therefore change
an invariant computed after multiplication. All six slots
retain the full dimension of $L$.
The experiment compares the two-stage projectors with a direct
six-point DFT, reconstructs the pairing value, and checks the
same folded product against multiplication in $L$.

## Joint alignment from sextic product relations

Use the faithful sextic label $(S_+,S_-^2)$. On a prime-order
line, write the two input values as $z^a,z^b$, with $a,b\ne0$,
and let $h$ be the eigenline value of the marked sextic unit.
Two relative phases $i\ne j$ give the same sextic product
orbit precisely when for some $r$

$$
a+h^i b=h^r(a+h^j b).
$$

Equivalently $b/a=h^{-i}(h^r-1)/(1-h^{r+j-i})$.
Here $r$ and $r+j-i$ are distinct nonzero indices, since
$a,b\ne0$. The nonzero unit differences in the Eisenstein ring
are associates of $1$, $1-\omega$ or $2$. Varying the ordered
pair of distinct differences and the common unit gives the
collision locus on the eigenline:

$$
b/a\in \mu_6\cdot\{x/y:x,y\in\{1,1-\omega,2\}\},
$$

with coefficients evaluated in the scalar field. Reduction can
identify some of these classes. This is a locus for *some*
collision. The observed alignment at a particular ratio can
still have a singleton label.

### Four inputs on a shared eigenline

The test starts with four points $A,B,C,D\in G_1$ on the
same prime-order CM line. Choose a fixed nonzero dual point
$Q\in G_2$. Construct the source points from a nonzero anchor
$A$ by

$$
[2]B=[\omega^2(1-\omega)]A,\qquad
C=[2\omega]A,\qquad
[1-\omega]D=-[2]A.
$$

These equations build the fixture. They are withheld from the
alignment solver, since supplying them would already specify
the other marked points given $A$.

For $\mathcal P=\{A,B,C,D\}\subset G_1$, the marked pairing
family is $\{(X,t_X):X\in\mathcal P,\ t_X=e(X,Q)\}\subset G_1\times G_T$.
For each edge $XY\in\{AB,AC,AD,BC,BD,CD\}$ form
$t_Xt_Y=e(X+Y,Q)$. Let $\mathcal L$ denote the sextic label
$(S_+,S_-^2)$. The solver receives the four labels
$\mathcal L(t_X)$ and the six labelled edge observations
$\mathcal L(t_Xt_Y)$. It receives neither the marked source
points nor the original target representatives.

Choose an arbitrary reference $r_X$ in each recovered target
orbit. The unknown $a_X\in\mathbb Z/6$ marks the rotation of
$r_X$. The constraint on edge $XY$ is

$$
\mathcal L\!\left(\tau^{a_X}(r_X)\tau^{a_Y}(r_Y)\right)
=\mathcal L(t_Xt_Y).
$$

Removing the common rotation $a_X$ leaves a constraint on
$a_Y-a_X$. Fixing the label at $A$ chooses coordinates for
the remaining labels. The question is whether the edge
constraints determine those labels jointly.

On one tested eigenline, each edge allows two relative labels.
When the original representatives are used as references, the
planted assignment has all labels zero. With the
marked unit $-\omega$, the nonidentity alternatives on edges
$AB,AC,AD,BC,BD,CD$ are respectively $1,4,1,5,2,3$ modulo six.
Every triangle still has two assignments up to common rotation.
With $A$ fixed, the $BC$ constraint forces the label of $C$ to
be zero, the $CD$ constraint then forces $D$ to zero, and $BD$
forces $B$ to zero. All four input orbits are distinct.

Four of the alternative edge relations already hold over the
Eisenstein lattice after clearing denominators. The alternatives
on $BC$ and $BD$ have nonzero residuals in the eigenline ideal.
They become relations upon reduction. The script checks this
distinction and verifies the full witness using actual points,
pairings and native trace values. It then starts again from
arbitrary representatives selected independently from the folded
target orbits. The solution recovers the same tuple up to one
common rotation.

### Exact branch projection

Write $M_{XY}\subseteq\mathbb Z/6$ for the mask from the supplied
edge observation and fix $a_A=0$. For each branch $b\in M_{AB}$,
define

$$
C_b=M_{AC}\cap(b+M_{BC}),\qquad
D_b=M_{AD}\cap(b+M_{BD}).
$$

The branch extends to a solution exactly when
$(D_b-C_b)\cap M_{CD}\ne\varnothing$. Once $A$ and $B$ are fixed,
all constraints involving $C$ or $D$ are included in the two sets
except the edge $CD$, which this intersection imposes. On the
witness, $b=0$ gives $(C_b,D_b)=(\{0\},\{0\})$ and $b=1$ gives
$(\{0\},\{1\})$. The latter forces difference one, while
$M_{CD}=\{0,3\}$, so the branch has no completion.

The harness checks this projection against full assignment enumeration
for every subset of the six observations, both with planted and with
independently chosen representatives. More generally, two subgraphs
can pass the supported joint assignments on their shared vertices,
intersect them, and eliminate the interior vertices. The joint
assignments matter because separate one-vertex masks discard edge
constraints. This gives exact recursive composition when the shared
sets stay small. The witness splits a relative-phase branch on a
supplied relation graph. Applying it to a CF subtree requires a
certified relation on every completion in that subtree and an
observed label to test against it.

### A prefix cone in place of the $CD$ observation

On the same quartet, withhold $M_{CD}$ and supply the first canonical
digit of the marked source frame of $D$. The reference for $D$ may
be any representative in its source sextic orbit. Apply the prefix
cone separately to the six coordinate lifts for $(-\omega)^iD$,
using each phase's own ordinate lift. For prefix first column
$(p,q)$, a completion of phase $i$ must satisfy

$$
4N(q)N(pY_i-qX_i)\le 3N(Y_i).
$$

With the planted markings, the five remaining edge masks allow
$(0,0,0,0)$ and $(0,1,0,1)$. The cone allows $D$ phases $\{0,5\}$,
so it excludes the second assignment and leaves the first. The
prefix is nonterminal, and the computation uses neither its suffix
nor the total length. The graph supplies the relation from $D$ to
$B$. The cone supplies a unary necessary constraint on $D$ and need
not determine its phase by itself. It can be intersected directly
with $M_{AD}$ since the gauge has $a_A=0$.

The harness checks the substitution under all six source references
for $D$, and verifies that no actual prefix on the fixture curve
excludes its own phase. This branch split assumes the source orbit
reference and the marked prefix are supplied as additional inputs
alongside the five folded edge observations. The prefix cone does
not derive either input from the pairing traces.

| Toy group order | Nonzero ratios in collision locus | All-ambiguous triangles, jointly unique | All-ambiguous quartets, jointly unique |
| ---: | ---: | ---: | ---: |
| 13 | 12 | 0 of 40 | 8 of 80 |
| 97 | 42 | 0 of 64 | 4 of 40 |
| 349 | 42 | 0 of 58 | 0 of 32 |

Each catalogue fixes the first exponent to one and enumerates
distinct input elements in the remaining slots. Joint solutions
are measured modulo common rotation. The candidate ratio
formula agreed with direct enumeration for every nonzero ratio
on each curve. These checks establish a four-input witness
and show why the eigenline ideal matters. The triangle counts
are confined to the three tested groups.

### Source-group baseline and the quotient parent

For affine source points on the split $j=0$ curve, $x(P)^3$
is itself a faithful sextic orbit label. Equality of these
values implies that the abscissae differ by a cubic root of
unity and that the ordinates agree up to sign. Give infinity a
separate label. With the source points and observed source sums
available, computing this label on $P+[-\omega]^iR$ gives the
same admissible phase mask as pairing and folding the product.
The script checks equality of the two masks on every edge of
the four-input witness.

The sextic relation supplies a constraint graph. The parent
of a quotient direction requires its own rule. The ordinary
CF parent can give different direction orbits when applied to
two representatives of one orbit. For example, canonicalizing
the negative of the slope with word $[0,2]$ gives $[-1,2]$.
The parents have slopes $0$ and $-1$, in distinct unit orbits.

A source-only baseline chooses the shortest canonical word in
each unit orbit of slopes, breaking ties lexicographically.
Drop the final digit and take the orbit of that parent. The
minimum word depth in the parent orbit is at most the depth
of the chosen parent's word, so it strictly decreases at
each step. This gives a quotient direction tree of logarithmic
depth by the existing canonical bound. For exact scaled frames
the scale remains a separate datum. This rule gives a tree
on directions. A relation-aware tree would additionally need
a way to carry or update its relation observations along
these parent steps.

## Reproducible code

[55_code/aligned_trace.py](55_code/aligned_trace.py) — the identity on all 169 target
pairs, `trace_of_sum==trace(P+R)` on 144 point pairs, and the relative-alignment check.
It also verifies the three-trace cubic and its CF phase label.
The shared-anchor check reconstructs the normalized states from labelled traces
and folds pairs and triples in native trace-field coordinates.
[55_code/partial_phase.py](55_code/partial_phase.py) reports the prefix counts.
[55_code/sextic_relations.py](55_code/sextic_relations.py) checks the sextic
collision locus and joint relation witnesses.
