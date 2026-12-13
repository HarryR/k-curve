# Local residue transitions under radix child moves

The [held-out routing experiment](68_routing-seed-generated-descendants.md)
compares labels at the endpoints of a block. Here we test whether carrying
local transition sets through the intermediate digit improves routing.

On two larger toy lines, divide the canonical integer parent interval
into four windows, with $9a+8<\ell$ throughout. First apply
$T_e([a]G)=[3a+e]G$ and then $T_d$, giving $[9a+3e+d]G$. For each
window and each block $(e,d)$, collect the following relations on
public labels $f$:

$$
f([a]G)\longrightarrow f([3a+e]G)
\longrightarrow f([9a+3e+d]G).
$$

The two one-digit tables are conditioned on the same window, and the
second also on the first digit. Their composition can enlarge the
support because distinct intermediate points share a label. Compare
it to the direct relation between the endpoints. Report the size of
each support as a fraction of all observed destination labels in that
window and block, weighted by how often the parent label occurs.
The exhaustive tables measure that enlargement separately from
missing transitions in a sample.

Also fit each window with half its parent scalars as seeds. Measure
whether the composed seed tables contain the true label of a held-out
descendant. For a separate statistical check, predict held-out child
labels with a conditional table shrunk toward the branch marginal
using 16 pseudocounts. Score the average log probability gain in bits
relative to that marginal. Positive gain would mean the parent label
improves prediction for this fitted model.

The angular observable uses twelve sectors of the sixth power of the
normalized phase of the lattice lift of $x$. The finite sextic
observable uses the existing `Curve.chi` on both public coordinates.
The joint label combines the angular sector and the CF projective
residue modulo $\tau^2$. Calibrate composition with the known scalar
modulo 12, which is used only as a positive control.

Across the two lines, the CF residue and angular sector separately
retain about 99.8% of destination labels after composition even with
exhaustive support. The finite sextic labels give 25.0–42.7% direct
support, which increases to 88.8–99.8% under composition. The joint
CF and angular label gives 8.0–20.4% composed support. The latter
is measured with all transitions available. The joint seed tables
retained the true held-out destination only 2.0–5.5% of the time.
All tested public labels gave negative held-out log-score gains under the chosen
smoothing, while the scalar control gave positive gains and composed
exactly. These results concern window-local composition under the
chosen radix-three action, with one seed split per window.

Run `python3 notes/69_code/residue_transitions.py` to reproduce the
support sizes, held-out support recall and log-score gains.
[Transition experiment](69_code/residue_transitions.py)

For exact algebraic block exclusions with the same kind of seed-generated tree, see [Note 70](70_exact-block-exclusions.md).
