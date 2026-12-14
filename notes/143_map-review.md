# What survives the round trip? A review of notes 123–142

[Cover](../draft/cover.py) · [Affine transfers](../draft/cover_map.py) · [Reproducible checks](143_code/review.py)

**Keep the map from notes 123–127 as the reference.** Given a common
address, we can project onto both marked curves, add states and reverse
a chosen transfer. A stronger result holds on the four named k1 pairs.
The smaller point group embeds as a set in the larger by nearest transfer,
and nearest transfer back is exact everywhere on that subset. On
secp256k1 the smaller group is the original outer curve.

## Three operations that need separate names

| Starting information | Operation | What survives |
|---|---|---|
| Common address $z$ | Project with **cover.points(z)** | Both points of this visit. The pair uniquely determines the common residue mathematically. |
| Centered source address | Choose the nearest partner with **cover.to_inner** or **cover.to_outer** | The source returns exactly with the saved return shift. This chooses a particular lift. |
| Bare affine point | Locate it with **CoverPointMap**, then apply the nearest rule | Same geometric answer. The current locator builds a linear-size index or performs a worst-case linear scan. |

The middle scalar is a **ring** $\mathbb Z/(Np)\simeq\mathbb F_N\times
\mathbb F_p$. A tick, a common Eisenstein address modulo $L=\rho\pi$
and the two supplied scalar labels are efficiently interchangeable.
For fixed marks the map $t\mapsto([t]G,[t]S)$ is an additive bijection
onto the **product**. Uniform ticks give independent uniform points.
Specifying the outer point still leaves $p$ possible partners. Choosing
the nearest partner selects one of those possibilities.

### The same affine input, twice

In the original 97/79 example both visits below have outer point
$(25,67)$. The nearest transfer in both cases returns $(82,92)$
with return shift $1+\omega$.

| Step | Common address | Actual partner | Nearest inner label | Offset modulo 79 |
|---|---|---|---:|---:|
| 1 | $6+3\omega$ | $(27,26)$ | 36 | 56 |
| 97 | $-33-43\omega$ | $(26,11)$ | 36 | 15 |

Without the return shift the nearest reverse gives $(41,6)$. With it
the reverse gives $(25,67)$. Either way, discarding the original
address loses which partner occurred. The **branch** distinguishes
source points sharing a nearest target. The **offset** distinguishes
actual partners above a given source. The two cannot substitute for
one another.

For simultaneous addition retain $z\bmod L$ or the full **CoverState**.
For example, doubling the centered pair of labels $(14,36)$ gives
$(28,72)$, while reselecting the nearest partner gives $(28,49)$.
The offset 23 accounts for the difference. An additive homomorphism
between the two prime-order groups alone must be zero because its
image order divides both primes.

## Which results belong to the map?

| Notes | What to carry forward |
|---|---|
| [123](123_inside-out.md), [124](124_matching-the-grids.md), [125](125_addition-through-the-cover.md) | The product is the minimal simultaneous additive cover. The nearest rule specifies a subset. A branch and an offset make the two kinds of loss explicit. |
| [126](126_affine-transfer.md), [127](127_transfer-without-an-index.md) | The reversible point interface works both ways. A retained address bypasses location. Even a target-only evaluator of this exact nearest rule on arbitrary points would suffice for scalar location by the doubling argument in 127. |
| [128](128_seeded-construction.md), [129](129_k1-common-phase.md), [130](130_recovering-the-seed.md), [131](131_ninth-cyclotomic.md) | Construct or recover the period and calibrate ticks. The special integer seed family and cyclotomic parameter choices are optional. The two primes fix the oriented period under the toolkit convention. They do not specify arbitrary marks or a visit. |
| [132](132_relative-trace.md), [133](133_ecdsa-trace.md) | Outer relations propagate. Changing the inner lift can preserve every outer observation. |
| [134](134_scalar-action.md), [135](135_addition-loop.md), [136](136_angles-and-counts.md), [137](137_harmonic-transfer.md) | The loops measure the difference between transporting a lift and choosing a fresh one. Calibrated angles and relative displacements work once their inputs are present. |
| [138](138_translated-harmonics.md), [139](139_two-marks.md), [140](140_global-winding.md) | Local harmonics recover the signed input. They do not distinguish the two visits above. The linear and degree bounds concern specific proposed readouts. |
| [141](141_common-scalars.md), [142](142_reflected-routes.md) | Keep the scalar decomposition as a consistency check. The route metric takes both labels as inputs. It cannot decide which inner point to assign to an outer point. |

## A stronger round-trip guarantee for the named pairs

Let $A,B$ be the periods in increasing order of norm, $s=|A|^2$ and
$\ell=|B|^2$. Let $V$ be the closed unit Eisenstein Voronoi hexagon.
A scalar site is represented by a lattice point in $AV$ or $BV$.
Centered representatives are unique here, as in [note 112](112_paired-domains.md).

**Containment test.** Write $A\bar B=c+d\omega$. Then

$$
AV\subseteq BV\quad\Longleftrightarrow\quad
\max(|c|,|d|,|c-d|)\le\ell .
$$

Indeed the six vertices of $V$ are unit multiples of $(2+\omega)/3$.
Divide by $B$ and test these vertices of $AV$ against the six inequalities
$\operatorname{Tr}(x\bar u)\le1$ for units $u$. The largest left side
is the displayed maximum divided by $\ell$. Under containment every
centered small address stays centered on the large side. Its reverse
therefore uses exactly the same address. The small-to-large map is
injective and the reverse is onto.

**At most two preimages.** Here $4\ell<9s$. Two distinct large
representatives of the same small label differ by $A$ times a unit,
since their separation is at most $2|B|/\sqrt3<\sqrt3|A|$. Three
would form an equilateral triangle, written $m+A v_i$ around its
centroid $m$ with $v_i$ three alternating vertices of $V$.

For each of the six outward unit normals $n$ of $BV$, one of $Bv_i$
lies on that face. Since $m+Av_i$ is inside, its projection gives
$\operatorname{Re}(m\bar n)\le |B-A|/\sqrt3=1/\sqrt3$.
Some normal lies within 30 degrees of the direction of $m$, so
$|m|\le2/3$. Write $\epsilon=B-A=\pm1$. Since $(1-\omega)v_i$ is a unit,
$(1-\omega)m$ is a lattice point of magnitude at most $2/\sqrt3$.
It is nonzero since $A$ has norm prime to 3. It must therefore be
a unit, giving $m=\pm\epsilon v_i$ for some $i$.

The positive sign puts one representative exactly at a vertex of
$BV$, impossible since $\ell$ is prime to 3. For the negative sign
relabel so $m=-\epsilon v_1$, $v_2=\omega v_1$, $v_3=\omega^2v_1$.
The displacements from the other two vertices $Bv_2,Bv_3$ are
$\epsilon v_3,\epsilon v_2$. Rotating each vertex back to $Bv_1$
makes those directions 120 degrees apart. They cannot both lie
strictly inside the same 120-degree vertex cone. This excludes a triple.

**Counts.** Under both conditions, exactly $\ell-s$ small targets
have two large preimages and $2s-\ell$ have one. For a uniform large
input the unshifted round trip changes exactly the fraction
$(\ell-s)/\ell$. A bit distinguishing the two branches suffices
given the located target. The implementation records the geometric
return shift. Neither count measures the cost of locating the target.

| Named pair | Always reversible from | Fraction changed starting on the larger side |
|---|---|---:|
| secp160k1 | inner | $2^{-79.215}$ |
| secp192k1 | outer | $2^{-95.114}$ |
| secp224k1 | inner | $2^{-111.102}$ |
| secp256k1 | outer | $2^{-127.654}$ |

The exponents are rounded. The checks use exact integer inequalities
and exhibit an actual collision for each pair. The positive containment
margin on secp256k1 is 64502973549206556628585045361533709078.
Testing random points alone could easily miss the exceptional branches.

## Verification and scope

Run `python3 -Werror -m notes.143_code.review`. The toy checks start
from affine points, including the identity, and use the indexed map.

| Outer / inner | Mutual nearest pairs | Exact returns with saved shift, both directions |
|---|---:|---:|
| 97 / 79 | 79 | 176 / 176 |
| 1447 / 1483 | 1,447 | 2,930 / 2,930 |
| 673 / 661 | 655 | 1,334 / 1,334 |

Continuous containment suffices for all small sites to round-trip.
It is unnecessary on the 1447/1483 discrete grids, whose containment
margin is $-1$. The 673/661 example shows why one must check the
geometry for each pair. At named sizes the checks use generated
addresses with both affine scans disabled.

The test for further progress is whether a proposal changes what can
be evaluated from the original input. For a generated trajectory keep
its common address. For a fresh affine point the missing operation
is efficient evaluation of the marked nearest map, even on the
one-to-one side. A route length computed after supplying both labels
does not supply that operation.
