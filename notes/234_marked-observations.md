# How much of a folded history does the endpoint reveal?

On the [AUTOS pair](../AUTOS.md#worked-example), a single observed A
point is compatible with 210 generated histories in the example below.
The synchronized B endpoint leaves four. A displacement from a second
walk leaves two, and a recorded swap distinguishes them.

## The experiment

Use $G=(A,B)$ of order $M=97\cdot79$, the common turn
$\Phi=(\phi_A,\phi_B^2)$ and $T=I-\Phi$. Fix the seed family

$$S=\{[z]G:z\in\mathbb Z[\omega],\ 0<N(z)\le21\}.$$

Its 84 elements amount to $1.10\%$ of the paired space and $0.96\sqrt M$.
Their A projections already occupy 84 of the 97 A positions.
Choose a seed and a length-$h$ ternary word independently and uniformly.
For $w=(a_0,\ldots,a_{h-1})$, let

$$F_a(P)=\Phi^a(G+TP),\qquad Q=F_{a_0}\cdots F_{a_{h-1}}(P).$$

Read the word from right to left in execution order. The outer turn
$a_0$ executes last. One history is a pair $(P,w)$. A fresh uniform
point can fall outside the generated support. Conditional counts here
use uniformly generated histories, so endpoints with several histories
receive proportionally greater weight.

The observations have different acquisition requirements.

* $Q_A$ is the ordinary first column. Observing the paired endpoint $Q$
  requires the synchronized second column for this start and word.
* A second start $P+G$ through the same folds gives $Q'$. The difference
  $\Delta=Q'-Q=T^h\Phi^{\sum_i a_i}G$ identifies the sum modulo three.
  The [base trace](226_projected-fields.md) of either displacement
  pairing distinguishes its three rotations on these fixtures. The two
  displacement $y$ readings stay constant.
* The [internal B swap](233_marked-swap.md) immediately before the
  last fold retains the ordinary endpoint and a tag for $a_0$.
  Its output is equivalent to $(Q,a_0)$ since both registers can be
  reconstructed from that pair. Retaining the swapped outputs at both
  starts also gives the ordinary displacement.

The experiment groups complete forward records by each reading.
It checks the trace classes by Frobenius sums and replays the worked
histories by point operations. Counting distinguishable records prices
neither an index nor the cost of acquiring an extra observation.

## One five-fold endpoint

For $w=10102$ and $z=-5-4\omega$ the operation sequence is
$F_2,F_0,F_1,F_0,F_1$. Of the $84\cdot3^5$ histories, 210 give
$Q_A=(44,5)$, spanning 78 seeds and 210 words. Exactly four give
$Q=((44,5),(90,27))$.

| Seed coefficient | Word, outermost first | Turn sum mod 3 | Last executed turn |
|---|---|---:|---:|
| $5+\omega$ | 00010 | 1 | 0 |
| $4\omega$ | 10100 | 2 | 1 |
| $3-\omega$ | 10101 | 0 | 1 |
| $-5-4\omega$ | 10102 | 1 | 1 |

For the chosen history, the displacement selects the first and fourth
rows. The swap alone selects the last three rows. Their intersection
is the fourth row. This accounts for exactly two bits of ambiguity
after conditioning on this particular paired endpoint.

## Across the whole family

Every percentage in the last four columns is the fraction of generated
histories with exactly one compatible seed-word pair. The coverage column
counts distinct ordinary paired endpoints divided by $M$. The spread
control uses the same number of seeds in reproducibly sampled sextic
orbits of the paired marks, excluding the axes.

| Seeds | Folds | Coverage | $Q$ | $Q,a_0$ | $Q,\Delta$ | $Q,a_0,\Delta$ |
|---|---:|---:|---:|---:|---:|---:|
| Compact | 4 | 35.94% | 7.14% | 7.14% | 100% | 100% |
| Compact | 5 | 97.95% | 2.59% | 7.14% | 99.65% | 100% |
| Spread | 4 | 54.04% | 34.66% | 64.95% | 67.59% | 79.37% |
| Spread | 5 | 89.74% | 8.61% | 34.66% | 34.44% | 67.59% |

At five folds $Q,\Delta$ leaves 72 of 20,412 compact histories
ambiguous. The last-turn tag separates those remaining pairs.
On the spread control 6,615 histories remain ambiguous even with both
extra readings. The compact trial's full separation depends on the
support geometry.

## Why one extra reading is enough at four folds

All compact lifted endpoints at depth four have modulus at most
$9\sqrt{21}+8/(\sqrt3-1)$. They are all $1\bmod t$ for $t=1-\omega$.
Two distinct lifts with the same paired projection must differ by a
nonzero multiple of $tL$, where $L$ is the common period of norm $M$.
Twice the radius bound is less than $\sqrt{3M}$, so no such pair exists.
By [note 232](232_frame-tower.md) the endpoint therefore fixes the
three outer turns. Ambiguity can occur at the seed layer. For instance

$$F_0(1)=F_1(-2-2\omega)=F_2(-1+\omega)=1+t$$

in coefficient coordinates. Appending the same outer word $120$ preserves
the merger. The turn sum separates the remaining letter. For a fixed word,
each fold is a permutation of the finite paired space, so the seed is unique.
At five folds the swap supplies the outer letter. Removing its known
action and subtracting its phase from the sum reduces the question to
the four-fold case. This proves full separation for the compact trial.

The same argument works at depth $h$ for distinct seeds with chosen
coefficient lifts of modulus at most $R$ whenever

$$2\left(3^{h/2}R+\frac{3^{h/2}-1}{\sqrt3-1}\right)<\sqrt{3M}.$$

This sufficient condition gives uniqueness from $Q,\Delta$ at depth
$h$ and from $Q,a_0,\Delta$ at depth $h+1$. It concerns histories
generated from the stated lifts. Testing a point outside that family
and reading its history are separate computational questions.

## Exact information accounting

Take entropies in trits. Write $P$ for the random start, $W_h$ for the
independent word and $Q_h$ for its output. Conditional on a fixed word,
the output is a permutation of the start. Consequently

$$I(W_h;Q_h)=H(Q_h)-H(P).$$

Conditioning only on the outer $k$ turns leaves a permuted copy of the
earlier endpoint distribution. Thus

$$I((a_0,\ldots,a_{k-1});Q_h)=H(Q_h)-H(Q_{h-k}).$$

For compact seeds and five folds, the first column reveals 0.131 trits
of the five-turn word on average. The paired endpoint reveals 4.063.
Adding the displacement brings the mean to 4.998 trits. With both
observations it reaches five. A single relative trit can have very
different value depending on which ambiguity remains.

For a uniform start on the whole paired space, every word gives the same
uniform distribution. An ordinary paired endpoint then reveals zero trits
about the word. The two-fold control leaves all nine words at every
endpoint. Conversely for the single fixed AUTOS start $[14]G$ all 81
four-fold words have different paired endpoints. These controls specify
what the seed promise contributes.

Run `python3 -Werror notes/234_code/observations.py` from the repository root.
