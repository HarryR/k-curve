# How many candidates survive recursive folding?

For the balanced cubic tree, forgetting the CM orientation after **every**
fold leaves at most seven times the nominal number of seed-word pairs
in the resulting support, at every depth. This gives a uniform mean
bound on live prefixes. The first membership test still has a
storage–work tradeoff.

## Which suffixes to allow

Use the marked line of [note 77](77_two-digit-shared-frame-routing.md)
of order $n$, with generator $G$, $t=1-\omega$ invertible on the line
and $m$ distinct seeds $S$ closed under the six units. Put
$A=\{0,1,-1\}$ and $U=\{0\}\cup\mu_6$. The exact supports are

$$F_0=S,\qquad F_{j+1}=tF_j+A G.$$

For any label $f$, let $\operatorname{sat}_f(X)=f^{-1}(f(X))$.
Propagate the entire allowed set from the previous level,

$$B_0=S,\qquad B_{j+1}=\operatorname{sat}_f(tB_j+A G).$$

Induction gives $F_j\subseteq B_j$. This iterates the fiber test of
[note 78](78_which-object-to-frame.md). Merely saturating $F_j$ once
can give a smaller set. The sign quotient stays exact because $S$ and
$A$ are symmetric. On the sextic quotient each $B_j$ is unit-stable,
so the next support is exactly $tB_j+U G$. The choice of orientation
can now change independently at each digit.

## A finite carry certificate

Write $D_j(V)=\sum_{i<j}t^i V$ for a digit alphabet $V$ in the
Eisenstein lattice. Then

$$3^j=|D_j(A)|\le |D_j(U)|\le 7\cdot 3^j.$$

To prove the upper bound, group the words over $U$ by their normalized
balanced word. Starting at $C=\{0\}$, the possible carries after the next
specified output digit $d\in A$ are

$$T_d(C)=\{(c+u-d)/t:c\in C,\ u\in U,\ c+u\equiv d\bmod t\}.$$

The congruence for $a+b\omega$ reads $a+b\equiv0\bmod3$ after
subtracting $d$. This is the [carry calculation of note 79](79_carries-and-block-boundaries.md)
with all allowed unit digits at once. Inductively each value above a
fixed balanced word $w$ is exactly $w+t^jc$ for a terminal carry $c$.
Distinct words are disjoint modulo $t^j$.

The [finite check](231_code/recursive_support.py) starts with the singleton,
applies all three transitions to every newly seen set, and stops at closure.
It checks each division by multiplying back. The reachable sets are

| Size of carry set | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Number of sets | 1 | 0 | 2 | 6 | 18 | 24 | 3 |

Thus each of the $3^j$ balanced words accounts for at most seven values.
Counting transitions with multiplicity gives $|D_j(U)|$ in $O(j)$
fixed-width state updates on growing integers. At depth 20 the ratio
to $3^j$ is about 5.842. Reduction and collisions can only decrease
the union size, so $|B_j|\le 7m3^j$. The denominator here counts
seed-word pairs before reduction. The claim does not bound the ratio
to the number of distinct reduced points by seven.

## Exact mean work and sparse levels

At depth $h$ a prefix of length $i$ with value $w$ passes at $Q$ if
$Q\in wG+t^iB_{h-i}$. At $i=h$ the exact signed seed test closes the
path. All valid paths survive, including alternative representations.
Every accepted prefix passes each earlier test by the support recurrence.
For a uniform root on the entire line, linearity of expectation gives

$$W_0=1,\qquad W_i=\frac{3^i|B_{h-i}|}{n}\quad(1\le i\le h).$$

This counts paths. Two words with the same reduced center count twice.
The root is unfiltered. If $\lambda=m3^h/n$, every checked level
has mean width at most $7\lambda$ for sextic labels and $\lambda$ for
sign labels. At constant load this gives $O(h)$ mean table probes
when every level is stored. It does not give a worst-case bound for
a particular root or the same average for uniformly sampled paths.

For a jump from level $i$ to $j$, test every intervening word as one
block. The mean number of lookups is $3^{j-i}W_i$. The best fixed
schedule over available levels follows from

$$L_0=0,\qquad L_j=\min_{i<j}\{L_i+3^{j-i}W_i\}.$$

In particular inserting $j$ between $i$ and $k$ saves lookups exactly
when $3^{j-i}W_i+3^{k-j}W_j<3^{k-i}W_i$. The script checks the minimum
against every subset of intermediate levels and independently counts
probes by recursion over all toy roots. This objective prices one lookup
per tested word. Forming offsets, evaluating labels, building tables,
and writing matches are separate costs.

## Where the first jump costs work

Suppose the first test is at $i$, with $M$ stored keys, each admitting
at most $b$ residual points. If the generated tree covers a fraction
$\rho$ of the line, the union bound gives

$$\rho n\le 3^i |B_{h-i}|\le 3^i bM.$$

For $b=2$ or $6$ and constant coverage, storing $M=n^\alpha$ keys
forces $\Omega(n^{1-\alpha})$ initial probes in this explicit schedule.
Counting setup as at least one write per key, the one-query exponent is
at least $\max(\alpha,1-\alpha)\ge1/2$. With all levels present the
first table alone has linear size. For $R$ queries the corresponding
amortized lower bound in writes and probes is $M/R+\rho n/(bM)$.
This applies to explicit bounded-fiber tables with all words tested
at the first jump. A different block test needs its own accounting.

## Exhaustive toy comparison

Use the compact and spread seed orbits from note 77, $m$ close to
$\sqrt n$, and the smallest $h$ with $m3^h\ge n$. For each of the
three orders 127, 1,093 and 9,967, an independent scalar polynomial
generates the true endpoint multiplicities. The recursive counts agree
at every point, including misses, under each tested schedule.

On the largest fixture $m=102$, $h=5$, and coverage is 98.0% for compact
seeds and 92.7% for spread seeds. The leaf-only check needs $3^h$
lookups per root. These rows minimize uniform mean lookups for the
specified representation. Storage counts retained label entries
including the signed seed list. Setup counts forward child arcs through
the deepest required suffix, excluding seed acquisition and label costs.

| Seeds | Filter | Levels checked | Entries / $n$ | Setup arcs / $n$ | Mean lookups / $3^h$ |
|---|---|---|---:|---:|---:|
| Either | Seed list alone | 5 | 1.02% | 0 | 100% |
| Compact | Sign | 2,3,4,5 | 20.98% | 0.399 | 12.9% |
| Compact | Sextic | 2,3,4,5 | 9.43% | 0.475 | 14.9% |
| Spread | Sign | 1,2,3,4,5 | 48.35% | 1.117 | 12.1% |
| Spread | Sextic | 3,4,5 | 6.86% | 0.242 | 27.5% |

For the spread sextic row the first jump checks $27$ words. On average
$7.558$ survive, then $5.705$, then $2.487$ exact paths. The mean is
$27+3(7.558+5.705)\simeq66.79$ lookups. Weighting roots by generated
paths gives 69.63 and conditioning on misses gives 60.83.

As controls the script propagates point CF prefixes and the projected
x-coordinate CF digit at index three from the feature survey. On both
largest fixtures the minimum skips every intermediate test for that
digit and for the first point CF digit. Three point CF digits retain
enough information to reduce probes, at over $0.60n$ retained entries.
The CF controls use full-line scans to expand fibers. Only the two
symmetry quotients have local fiber expansion here.

Run `python3 notes/231_code/recursive_support.py` from the project root.
