# What survives the square-root-of-12 construction on our CM curves?

**Verdict from the [finite checks](239_code/check.py).** The weighted
integer identity works in the cases below, including mixed widths and
signed cancellations. The proposed CM rotation on digit labels is
impossible on a single scalar label at every radix selected by the
manuscript. The [paired-label check](#two-labels-at-the-original-radix)
shows exactly where the obstruction ends.

The December 16 [single-tape manuscript][paper] uses two different
quadratic forms even before we introduce CM. The [search sphere][search]
isolates a balanced integer expansion. The [shell identity][shells]
assigns total weight one to every residue tuple in a redundant expansion.
Only the second construction is varied here. We can check it independently
of the point order, the unknown scalar and the companion map.

**Result.** The Gaussian identity in the paper has an elementary
degree-two certificate for its example. An Eisenstein version has a
different degree-two certificate on six nonzero labels. Both are exact.
The unit actions explain the counts. Neither calculation establishes a
new running time or verifies the complete algorithm.

## Keep the three moduli separate

Use the [note 238 control](238_marker-histories.md) with
$E:y^2=x^3+6$ over $\mathbb F_{229}$ of order $223$.
Here $p=229$ is the coordinate modulus, $q=223$ is the point order,
and $B$ below is an auxiliary integer radix. The manuscript uses $q$
for the field size. Its $q$ corresponds to our $p$ on this side.

Take $P=(2,48)$. We have $48^2\equiv14=2^3+6\bmod229$.
The root $94$ satisfies $94^2\equiv134$ and $94^3\equiv1\bmod229$.
Thus $\rho(x,y)=(94x,y)$ cycles

$$ (2,48)\longrightarrow(188,48)\longrightarrow(39,48)
   \longrightarrow(2,48). $$

Negation gives the other three points with $y=181$. The horizontal
line through the first three gives $P+\rho P+\rho^2P=O$.
These checks use affine coordinates alone. They hold with the same
proof on each [matched fixture](238_matched-pairs.md) for a nonidentity
point with $xy\ne0$ and a chosen primitive cube root in its field.

The equation $u^2+u+1=0$ has roots $39,183$ modulo $223$.
The orbit above does not select a scalar root by identifying it with
the coordinate root $94$. Nor does the order-six orbit make the
auxiliary radix a curve parameter. We need no such identification.
The [transfer discrepancy](238_matched-pairs.md#what-accumulates-along-an-affine-walk)
would have to be included if we moved additions across curves.

## First reproduce the Gaussian example on paper

For a form $Q$ and a residue map $L$, let

$$ V_b(t)=\sum_{L(v,w)=b}t^{Q(v,w)},\qquad
   a_j(z)=[t^j]\prod_{i=1}^h V_{z_i}(t). $$

All pairs are integral and the equality in $L$ is modulo $B$.
The test is $\sum_j c_j a_j(z)=1$ for **every** tuple $z$.
There is no averaging over points or over unit orbits.

In [the manuscript's example][example], $B=5$, $h=2$,
$Q=v^2+w^2$ and $L=v+2w$. The turn $(v,w)\mapsto(-w,v)$
preserves $Q$ and multiplies $L$ by $2$. More generally the multiplier
is $A$ for $B=A^2+1$. This proves equality of the entire series within
each unit orbit. For even $A$, both $A-1$ and $A+1$ are coprime to
$B$, so every nonzero orbit has size four, even for composite $B$.

At $B=5$ the four axial unit vectors hit the four nonzero labels
once each. The four vectors $(\pm1,\pm1)$ do the same at degree two.
Hence $V_0=1$ and $V_b=t+t^2$ for $b\ne0$, modulo $t^3$.

| Nonzero entries of $z$ | Tuples | $a_0$ | $a_1$ | $a_2$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 |
| 1 | 8 | 0 | 1 | 1 |
| 2 | 16 | 0 | 0 | 1 |

Thus $c_0=c_2=1$, with every other weight zero. Degree two is
minimal since the last row vanishes through degree one. The paper's
degree-66 example still serves its stated purpose of testing a
denominator divisible by three. The two certificates test different
aspects of the same identity.

## Change the lattice in the shell test

Use the [row action of note 228](228_twin-rotation.md) with
$\omega^2+\omega+1=0$. For the element $v+\omega w$ take

$$ Q_E=v^2-vw+w^2,\qquad R(v,w)=(-w,v-w). $$

Direct substitution gives $Q_E(Rx)=Q_E(x)$. The Gaussian form fails
this test already at $(0,1)$, which goes to $(-1,-1)$.
To have $L_E=v+uw$ transform by $u$, compare coefficients in

$$ L_E(R(v,w))=uv-(1+u)w,\qquad uL_E(v,w)=uv+u^2w. $$

This works exactly when $u^2+u+1=0\bmod B$. There is no root
modulo five. Changing only the norm therefore fails to transport the
turn. The weighted sum itself can still work, as the checks below show.

In fact the [parameter rule][params] takes $A=2^k$ for positive
$k$, hence $B=4^k+1\equiv2\bmod3$. At least one prime divisor
$r$ of $B$ is $2\bmod3$. A root modulo $B$ would reduce to a
nontrivial cube root modulo $r$ since $r\ne3$. This contradicts
$3\nmid r-1$. No choice of multiplier fixes the problem. More
generally any surjective linear label map carrying $R$ to a scalar
would force that scalar to satisfy the same polynomial by
$R^2+R+I=0$.

For the smallest split prime example take $B=7$, $u=2$, $h=2$.
Seven is a **digit modulus** here. The curve remains over 229.
The six vectors $\pm(1,0),\pm(0,1),\pm(1,1)$ have norm one
and labels $\pm1,\pm2,\pm3$. These exhaust norm one by
$4Q_E=(2v-w)^2+3w^2$. Norm two is impossible since
$Q_E\equiv(v+w)^2\bmod3$. Hence $V_0=1$ and $V_b=t$ for
nonzero $b$, modulo $t^3$.

| Nonzero entries of $z$ | Tuples | $a_0$ | $a_1$ | $a_2$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 |
| 1 | 12 | 0 | 1 | 0 |
| 2 | 36 | 0 | 0 | 1 |

Here the unique certificate through degree two is
$c_0=c_1=c_2=1$. The Gaussian weights would miss exactly 12 of
the 49 tuples. This gives a negative control for any comparison.
The toy identity also cannot be extrapolated unchanged to $h=3$.
A tuple with three nonzero entries first contributes at degree three.

## Can the six labels stand for the six affine points?

Evaluate a vector on the same toy curve by
$\Phi(v,w)=[v]P+[w]\rho P$. The horizontal-line identity gives
$\Phi(Rx)=\rho\Phi(x)$. On the six units this gives the following
complete correspondence.

| Label mod 7 | Vector | Point |
|---:|---|---|
| 1 | $(1,0)$ | $(2,48)$ |
| 2 | $(0,1)$ | $(188,48)$ |
| 4 | $(-1,-1)$ | $(39,48)$ |
| 6 | $(-1,0)$ | $(2,181)$ |
| 5 | $(0,-1)$ | $(188,181)$ |
| 3 | $(1,1)$ | $(39,181)$ |

Now double label 1. The vectors $(2,0)$ and $(0,1)$ both have
label 2. The tangent slope at $P$ is $12/96=86\bmod229$, giving

$$ \Phi(2,0)=[2]P=(64,116),\qquad
   \Phi(0,1)=\rho P=(188,48). $$

Thus the table intertwines the turns but fails on the first doubling.
The general obstruction is that $(B,0)$ has zero label and evaluates
to $[B]P$. Descent through the label map requires both $[B]P=O$
and $\rho P=[u]P$, since $(B,0)$ and $(-u,1)$ generate its kernel.
These conditions are also sufficient by additivity. For a nonzero
point of prime order $q$ the first already fails whenever $q\nmid B$.
This tests a proposed identification of labels with points. The
manuscript only uses the labels to count representations.

## Reproduce the finite checks

Run from the repository root with Python 3. The check imports only
the standard library. It does not load or execute upstream code.

~~~sh
python3 -IBS notes/239_code/check.py
python3 -IBS notes/239_code/check.py --field 229 --constant 6
python3 -BS -m unittest discover -s notes/239_code
~~~

The default sweep uses eight-bit primes. Change the size with
`--bits` or select a single prime with `--field`. For each split
field the program tries all nonzero constants in increasing order,
keeping the first per distinct prime order greater than three.
An explicit `--constant` tests just that model. The order includes
the point at infinity. The turn uses the smaller primitive cube root.
This is an exhaustive toy calculation, with quadratic work per field.
The fixed shell examples are independent of the selected point fields.

For each width the check constructs one row per ordered residue tuple.
It reduces the all-ones vector against successive degree columns over
the rationals. The first degree with zero residual is minimal since all
earlier columns have already been included. It checks the resulting
weights against every row. At width two it also sums over actual
integer vectors directly, including a separate run with the authors'
original degree-66 weights. No orbit compression is assumed.

| Radix | Width | Gaussian $u$, minimum degree | Eisenstein $u$, minimum degree |
|---:|---:|---:|---:|
| 5 | 2 | 2, 2 | 2, 6 |
| 13 | 2 | 5, 8 | 3, 6 |
| 13 | 3 | 5, 19 | 3, 11 |

At radix 5 the Eisenstein weights for degrees $0,1,2,3,4,6$ are
$(20,6,8,1,4,2)/32$. This is a counterexample to requiring an
equivariant turn for the common-weight identity. At radix 13 both
turns exist. The Gaussian multiplier satisfies $5^2=-1\bmod13$,
but $13\ne5^2+1$. This comparison isolates the two residue systems
and does not instantiate the published parameter rule.

### Does it survive integer carries?

Use $B=13,u=3$ and three coordinates with respectively three, two
and one low levels. For each $r\in[-6,6]^3$ test the integer tuple

$$ (r_1+5B-6B^2+B^3,\quad r_2-6B-B^2,\quad r_3). $$

This covers every low residue tuple once, with fixed upper digits.
The first level uses the width-three weights in degree order $0$ to
$11$,

$$ (1,2,1,4,-4,4,-3,1,0,-2,0,1). $$

The check enumerates the actual lattice vectors, groups equal integer
outputs, and follows every nonzero-weight choice of digits $d$ to
$(y-d)/B$ on the active coordinates. Finished coordinates retain
their top values. It checks reconstruction, the [top bound][levels]
with $\sqrt{22}$ rounded up to 5, and the sum of the products of
weights. The final two levels use widths two and one.

| Observation | Targets out of 2,197 |
|---|---:|
| Total weight exactly one | 2,197 |
| At least one negative contribution | 1,996 |
| More than one distinct top tuple | 1,964 |
| Weight incorrect if only the balanced top $(1,-1,0)$ is retained | 2,073 |

The last row deliberately drops representations. It tests why the
paper keeps a whole top region. It does not challenge the paper's
bound. In general, once the per-level identities hold and no top
value is excluded, induction proves the carry identity for any
integer tuple. For the Eisenstein form, $2Q_E=v^2+w^2+(v-w)^2$
gives the coordinate bound needed for this part of the argument.

### Does the label action survive on the curve?

The default sweep finds ten models across eight fields and checks
1,950 affine points. Every orbit has six images and there are zero
doubling matches. The sweep independently selects the 229 control
with constant 6 and enumerates its 222 affine points.
All 222 have six distinct unit images on the curve. **Zero** satisfy
$[2]P=\rho P$. The count confirms the example above. Independently,
such equality would imply $[7]P=O$ by $\rho^2+\rho+1=0$ and
therefore cannot hold for any nonidentity point of order 223.

## How far does the comparison reach?

The unit action on each lattice is independent of the curve.
For example, the Eisenstein turn still acts on the residue labels
if the point input is removed entirely. A CM-specific advantage
would require a further identity linking the point-dependent weights
to the shell weights. Simultaneous rotation of a point relation
rotates its target as well. With a fixed nonzero target, the six
rotated equations cannot simply be counted as six copies of one query.

There are three separate proof obligations before claiming a general
replacement for the paper's shells.

1. Establish common weights for all required widths and radices,
   including their bit lengths. The [theta argument][theta] uses the
   Gaussian lattice's Gram matrix and level. Neither is inherited
   from an order-three action.
2. Check the [multi-level identity][levels] including the top bound
   and the signed restrictions. Equal residue series alone do not
   imply equal integer carries. For example at $B=7$, $(1,1)$
   represents 3 and its turn $(-1,0)$ represents $-1=2\cdot3-7$.
3. Keep the [balanced expansion proof][search] separate. Its
   shortest-vector inequality uses the ordinary sum of squares.
   No change to that inequality follows from the shell example.

## Two labels at the original radix

[Note 10](10_matrix-order-unification.md) identifies two Eisenstein
coordinates with $\mathbb Z[\omega,i]$. [Note 81](81_hurwitz-cell-actions.md)
keeps the two commuting turns explicit. Apply that description to
two of the manuscript's digit labels together. Write
$v=x+y\omega$, $w=s+t\omega$, $B=A^2+1$ and

$$L(v,w)=v+Aw\bmod B=(x+As,\ y+At)\bmod B.$$

This is the original pair of residue tests, with four integer variables
and $B^2$ outputs. The two identities

$$L(-w,v)=A L(v,w),\qquad
L(\omega v,\omega w)=R L(v,w),\quad R(a,b)=(-b,a-b)$$

hold even for composite $B$. The second uses a matrix. There is no
need for a scalar cube root modulo $B$. When $B$ is prime and
$B\equiv2\bmod3$, this is the inert quadratic case analogous to
[note 54](54_surface-gaussian-frame-over-fp2.md), with the two rings
interchanged.

**Which shell is preserved?** The paper uses $x^2+y^2+s^2+t^2$.
The turn sends $(v,w)=(\omega,0)$ from degree one to degree two.
At $B=5$ even the number of degree-one representations changes from
one at $(0,1)$ to zero at $(-1,-1)$. Thus the turn cannot be used
to identify those rows of the original shell matrix.

The mean of the two oriented readings in [note 82](82_oriented-metrics.md)
is $X=N(v)+N(w)=x^2-xy+y^2+s^2-st+t^2$. Both turns preserve $X$.
Direct counts at $B=5$ for this changed form give

| Number of label pairs | $a_0$ | $a_1$ | $a_2$ |
|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 |
| 12 | 0 | 1 | 1 |
| 12 | 0 | 0 | 2 |

The unique degree-two weights are $(1,1/2,1/2)$. Reusing the original
$(1,0,1)$ gives weight two on the last twelve pairs. The degree did
not improve and denominators appeared. The [paired tests](239_code/test_paired.py)
also compare both turns through degree two at $B=17$. They make no
claim about an all-width identity, odd leftover coordinates or the
signed restrictions. These two labels are auxiliary integers. They
are independent of the two point groups in a companion pair.

## Other connections to earlier notes

* [Note 80](80_chirality-of-cm-subset-sums.md) explains the width-one
  result at 13. Its shells $\mu_6$ and $(1-\omega)\mu_6$ have norms
  one and three. At $\omega=3\bmod13$ their labels are
  $\{\pm1,\pm3,\pm4\}$ and $\{\pm2,\pm5,\pm6\}$. Together with
  zero this gives degrees $0,1,3$ exactly. Count each lattice vector
  once. The subset multiplicities in note 80 count a different object.
* [Note 79](79_carries-and-block-boundaries.md) separates terminal
  carries from the allowed tails. [Note 231](231_recursive-support.md)
  bounds the number of distinct outputs for a particular cubic digit
  alphabet. A signed path sum also needs the mass at each output.
  For example two contributions $1,-1$ and two contributions $1,1$
  have identical reachability and path counts. Their masses differ.
  The seven-state result does not bound the signed shell calculation.
* [Note 20](20_equivariant-lift-theorem.md) concerns choosing one
  equivariant representative. A shell identity sums over many lifts.
  [Note 48](48_mu6-dft-bridges-per-point-to-sextic.md) explains why
  averaging an entire unit orbit loses nontrivial character components.
  A constant shell count cannot certify preservation of an oriented
  observable.
* [Note 33](33_weil-representation-fourier-crossing.md) has the same
  translation and modulation commutator as the [theta proof][theta].
  Its finite torsion calculation does not supply the complex
  transformation law, lattice level or cusp bounds needed there.

## Feedback on the published bound

In the [finite vanishing test][theta] let $N=4B$ and
$m=[\mathrm{SL}_2(\mathbb Z):\Gamma_1(N)]$. The primitive bottom
rows modulo $N$ give $m=N^2\prod_{\ell\mid N,\ \ell\ {\rm prime}}
(1-\ell^{-2})$ by counting modulo prime powers. The product in the
paper contains both the identity and a representative of $-I$ since
$N>2$. The latter contributes the same vanishing order because
$F|_h(-I)=(-1)^hF$. Thus the twelfth power of the product vanishes
to order at least $24\,\mathrm{ord}_\infty F$. Keeping the paper's
upper bound $hm$ gives the sufficient cutoff $\lfloor hm/24\rfloor$.
This uses the original product and its original character argument.

For $B=5,h=2$ we get $N=20,m=288$. The published cutoff is 66,
the refined sufficient cutoff is 24, and the exact minimum is 2.
These numbers concern the Gaussian example only.

The [single-tape bound][cost] gives the leading expression

$$ \max\{10/\alpha,\ 6/\alpha+\alpha/2\}. $$

At $\alpha=\sqrt{12}$ the second term dominates. The 12 in this
optimization comes from minimizing $6/\alpha+\alpha/2$. The 12
in the modular vanishing argument comes from the valence formula.
Changing that cutoff by a constant factor leaves the power of $B$
unchanged. Even a fixed factor per low level over $2g$ levels has
logarithmic cost $O(g)$, negligible on the manuscript's scale.

**Suggested author feedback.** Include the degree-two Gaussian
certificate beside the characteristic-three stress test. The pair
separates the common-weight identity from denominator handling.
The two central cosets also give a shorter cutoff proof. Is there
a bound for the least degree representing the constant functional
on these residue series, independent of the stronger requirement
that truncation detect every nonzero form in their span?

The independent checks cover the finite identities and toy curve sweep.
They do not check the signed cone restrictions, elliptic nets, lifting,
the Lean hypotheses, or an end-to-end running time.

[params]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L27-L37
[paper]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/proof-guide.md
[search]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L39-L59
[shells]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L5-L20
[theta]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L22-L60
[example]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L68-L70
[levels]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/shells.tex#L106-L134
[cost]: ../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L150-L177
