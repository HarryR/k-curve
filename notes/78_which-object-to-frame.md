# Which object can carry a branch label?

The point frame of [Note 12](12_shared-reference-frame.md) and the
signed shared frame of [Note 76](76_shared-frame-sign-window.md) answer
different questions. The former can recover a public point; the latter
can propagate an orientation once its reference is available.
[Note 77](77_two-digit-shared-frame-routing.md) tested one way to obtain
that reference and bounded its reach. Here we test whether the object
being framed fits the operation required of it.

## A restriction on a single global point label

Let $L=\langle G\rangle$ have prime order $n$, let $u$ be invertible on
$L$, and put $T_0(P)=uP$, $T_1(P)=uP+G$. Suppose one label $f(P)$
has deterministic updates for both moves on **all of** $L$.
Then $f$ is constant or injective.

Indeed, each move permutes $L$, so its induced map on the finite set
$f(L)$ is surjective and hence a permutation. Consequently the
composite $T_1T_0^{-1}$, translation by $G$, also permutes the labels.
All labels lie on the single orbit of $f(O)$ under that permutation.
Its length divides $n$, since $nG=O$, so it is one or $n$.

The hypothesis is global deterministic transport. It leaves room for
branch-conditioned labels, one-sided exclusion, and labels that retain
several possible successors. An injective frame can also expose useful
structure; the result says how many distinguishable states it needs,
and gives no time lower bound. The local tree of Note 76 lives on a
lift and satisfies different hypotheses. The example of a collision in
[Note 63](63_point-operations-and-reduced-frames.md) and the growing
transition supports in [Note 69](69_local-residue-transitions.md) prompted
this test. For the positive CF case, a shared CF prefix acts on primitive
columns by the same unimodular matrix and preserves their determinant
valuation. That is a transport law for those columns.
[Note 67](67_sparse-projective-residue-trees.md)

## A test for a branch-relative frame

For a public branch $H+B$ and signed query $Q$, form the relative
point $R=Q-H$. Under a common affine move $(Q,H)\mapsto(uQ+D,uH+D)$
the residual becomes $uR$. For any proposed observation $f(R)$, the
smallest sound acceptance set that uses only this observation is
$$
 f^{-1}(f(B)).
$$
Every fiber meeting $B$ must be accepted. With an orbit label for a
group $K$, this set is $KB=\bigcup_{k\in K}kB$. Thus the observation
can decide membership exactly if and only if **the branch template
$B$ is a union of whole $K$-orbits**. This tests a frame against an
operation on the allowed family and can rule it out before training
a classifier. The stabilizer can be smaller one level up the tree.

For Note 77's tree, let $S$ comprise complete sextic seed orbits,
$t=1-\omega$, and use digits $0,\pm G$. After removing its center,
a leaf has template $B=[t]^2 S$. The parent template is
$B'=B+\{O,\pm[t]G\}$. Every sextic unit preserves $B$.
Negation preserves $B'$; a cubic rotation also rotates the two
nonzero offsets and need not preserve $B'$. One can establish these
guaranteed symmetries from the alphabet and tails before constructing
the descendants.

## Comparison on identical public branches

We supplied the *exact* label support of each branch and counted
all compatible (query, branch) assignments divided by the true
number, including overlaps and every query outside the union.
One means that the observation suffices for exact membership.
This gives each candidate its best possible selectivity on these
fixtures. It deliberately sets aside the cost of obtaining that support.

| Label of $Q-H$ | Compact parent | Spread parent | Compact leaf | Spread leaf |
|---|---:|---:|---:|---:|
| First canonical point-CF digit | 8.94 | 8.41 | 21.47 | 22.03 |
| Sextic orbit | 1.22 | 2.31 | 1.00 | 1.00 |
| Sign orbit $\{R,-R\}$ | 1.00 | 1.00 | 1.00 | 1.00 |

These are the order-1093 fixtures from Note 77. On order 127 the
same two stabilizers occurred. As a control, replacing the signed
seed families with equally many randomly chosen individual tails on
each line left only the identity CM symmetry at either level. The
sign-orbit leaf test then admitted twice the true assignments on both
fixtures. The orbit result for complete seed orbits follows from the
declared seed construction; it supplies no evidence that arbitrary
samples acquire that symmetry.

A second check refined the first-digit and sextic partitions until
both affine moves acted deterministically. On the order-1093 line
both refinements distinguished all 1093 points after two refinement
rounds. This exemplifies the global lemma. It does not measure the
utility of a longer CF prefix for a restricted family.

## What still merits comparison

The centered sign label reduces storage for a signed parent support
table. It still requires a candidate center and a representation of
that support. In the two-level fixture the shared suffix table already
tests three centers per query. No exponent improvement follows.

[Note 70](70_exact-block-exclusions.md) frames a different object
again: a relation between a **whole block** and the public query. Its
signed source check or target product can exclude an unregistered
query from a specified block, with a cost that grows with the block.
The remaining representation question is whether that relation has
a small description under composition for a stated family of tails.
Measure construction, storage and query work alongside fiber inflation.
For a genuinely independently observed tuple, the joint phase masks
of [Note 55](55_aligned-trace-product.md) give a separate control.
Constructing additional deterministic views of one input does not
supply such an independent observation.

Run the [fixture check](78_code/frame_fit.py) with
`python3 notes/78_code/frame_fit.py` from the repository root.
