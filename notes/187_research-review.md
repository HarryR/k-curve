# Research review after the full Witt plane

[GL₂ action](186_witt-gl2.md) · [Map review](143_map-review.md) ·
[Original checklist](TODO.txt) · [Cubic fold worklog](../scratchpad/fold-worklog.md)

The useful dividing line is the input to an experiment. A signed point,
a point with a supplied companion, a retained tangent and two full Witt
coordinates support different measurements. The last three require
provenance. A construction that initializes them from the same signed
point cannot distinguish two visits to that point.

## What each starting position buys us

| Starting data | Available result and tool | Remaining limitation |
|---|---|---|
| Signed affine points | [Hurwitz and chord frames](84_oriented-chord-frame.md), [relative motion](90_relative-motion.md) and [endpoint comparison](95_endpoint-recovery.md) give exact displacement and oriented chord geometry | Endpoints can bound several paths. The order of intermediate turns and accumulated signed area generally need more data. |
| A reduced coordinate and calibrated readings | [CoordinateResponse](181_coordinate-stabilizers.md) inverts a calibrated derivative. [Three shifts](182_scalar-plane.md) at 0, A, 5A distinguish every sixfold branch for the stated prime orders above 19. | The shifted observations must be available. Resolving a branch still leaves the whole scalar-plane fibre. |
| Known update and start | [Motion](103_associative-motion.md), [normal forms](176_motion-normal-forms.md), [chord products](179_chord-product.md) and [WittAction](186_witt-gl2.md) compose and power known actions. | Evaluating a known iterate is different from determining the iteration count. A general word costs at least its input length. |
| Common address and two marks | [EisensteinCover](123_inside-out.md) and [paired addition](125_addition-through-the-cover.md) give exact projection, addition and round trips with retained data. | One component of a product does not determine the other. A chosen correspondence is extra structure. |
| Supplied multiplier or retained command | [Harmonics](157_prime-harmonics.md), [Frobenius calibration](163_harmonic-calibration.md), [Witt carries](166_witt-carry.md) and [jet products](169_jet-product.md) support exact decomposition and action. | A phase of a supplied multiplier is not automatically a reading on an arbitrary point. The 32-fold structure alone does not fix global phase. |
| Arbitrary point, known scalar | [AffineJet and JetCover](168_jet-lowering.md) lift and lower canonically. [Cost comparison](173_lift-cost.md) supports keeping split coordinates when a digit matters. | Lifting for the sole purpose of lowering a known scalar multiple adds work. The torsion section sets history digits to zero. |
| Two arbitrary unlabelled points | [PointAction](171_point-actions.md) specifies a marked multiplication law and [complementary labels](172_graph-geometry.md) enable special products. | Evaluating the general marked product is a computational Diffie–Hellman task. Reading a numerical label is a discrete logarithm. These are distinct output requirements. |
| Transported unit and known block | [Principal logarithm](180_signature-direction.md) reads a winding residue at the precision supported by the block. [PlaneLift](183_plane-lift.md) and [PlaneWitt](184_plane-witt.md) realize additive memory with its carry. | The initial and final units must be retained. Arbitrary lift conventions can manufacture different apparent winding. |
| Two full same-prime registers | [FullWittPlane](185_full-witt-plane.md) restores additive shears. [WittAction](186_witt-gl2.md) gives exact frame transport and an observation precision test. | Register mixing is available on the enlarged state. A base point alone does not supply the second register. |

## Returning to the paired tori

[Note 111](111_doubling-and-translation.md) remains a good diagnostic.
The example loop leaves the first mark $(50,5)$ fixed and moves the
companion from $(1,43)$ to $(37,86)$. Any deterministic measurement of
the first point alone repeats. Observing the companion distinguishes
the visits. Its value came from the retained walk.

There is a structural reason to separate that experiment from note 186.
A homomorphism between cyclic groups of distinct prime orders has image
order dividing both, so it is trivial. Every additive endomorphism of
their product acts separately on the two primary components. A quarter
turn exchanging the two full Witt registers works because both have the
**same** modulus. On the common ring with the two distinct primes,
CRT instead gives one independent matrix per prime. It does not turn
the outer group into the inner one.

For the specific commands of [note 146](146_lockstep.md), the rotated
doubling choice leaves exactly a shared cubic phase on 97/79 and
secp256k1. Admitting both doubling choices removes even that distinction.
This is a result for the specified moves. A full common additive
bijection between different prime orders is impossible. Efficient
evaluation of a selected geometric correspondence from one fresh point
remains a separate question. [Note 143](143_map-review.md) records
the index and scan costs for the earlier nearest convention.

## Three meanings of recovery

1. **Orientation.** A calibrated derivative or sufficient translated
   readings can select a signed point from a small coordinate fibre.
2. **History.** Two actual visits can end at the same signed point.
   Distinguishing them from that point alone is impossible. Retaining
   another component can distinguish them to a stated precision.
3. **Scalar position.** With a fixed generator there is one scalar
   residue per point. The issue is efficient evaluation. The
   [global winding criterion](140_global-winding.md) asks for a coordinate
   increasing by one under translation, including the wrap. No current
   tool here establishes a general polylogarithmic construction from
   an arbitrary endpoint. The history argument does not prove a
   complexity lower bound for this distinct problem.

[Public ECDSA traces](133_ecdsa-trace.md) and [signature triangles](180_signature-direction.md)
give consistency relations. In the tested comparisons, changing frames
consistently cancels the derivative around the triangle. No signing
tangent was measured. Moving a coordinate frame with the state repeats
the original reading by the same inverse-row identity as in note 186.

## The older checklist

The [checklist](TODO.txt) contains four checked experiments and 18
unchecked tasks. Its seven groups remain useful for interpreting claims.
The following is a status review of the recorded evidence, without
rerunning the older benchmark suite or changing its completion flags.

| Group | Current assessment |
|---|---|
| 1. Comparable costs | The shared-table baseline exists. Matched setup, storage, coverage, misses and verification work are still required for each competing method. |
| 2. Signed cubic fold | The three declared experiments are recorded as completed. Selection of a suitable lifted model for a fresh input remains open. |
| 3. Geometric covers | [Notes 73–75](75_translating-a-folded-lift.md) and the worklog distinguish a supplied rational model from canonical coordinate lifts. The Witt registers supply no compact bound for all descendants of a block. |
| 4. Observable strides | [Registered signs](76_shared-frame-sign-window.md) and [two-digit transport](77_two-digit-shared-frame-routing.md) have restricted domains. The new fixed-matrix trace result rules out accumulating extra digits by repeated observation in that model alone. |
| 5. Exact exclusion and verification | The matched product and lookup benchmarks remain outstanding. Matrix powering of a known action is not a benchmark for testing membership in a large block. |
| 6. Other exact quotients | The coordinate and Witt experiments supply precise positive controls. They do not meet the original requirement for an independently available extra observation on a fresh input. |
| 7. Spectral and learned rankings | No new held-out comparison was made. The reported pilot difference precedes feature costs. This remains exploratory. |

## Decision for the next experiment

For a proposed new measurement, write down the inputs at initialization,
the operation that updates them and the actual readout. Use two controls.
First replay note 111 with the companion withheld, then supplied. Second
compare an active register change with transporting the observation row
as well. Report which control separates the states and what it costs to
obtain that extra reading. A row derived from the original reading alone
cannot distinguish histories that have already merged.

For fixed linear observations of a full two-register state the precision
question is now settled by note 186. The remaining geometric question is
which independently measurable quantities a given construction really
supplies before lowering. A larger state space alone does not resolve it.
