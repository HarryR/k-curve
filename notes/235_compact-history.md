# Reading a compact history without storing the tree

For the disk in [note 234](234_marked-observations.md), **one observed
outer turn leaves at most one lift to follow** at depths four and five.
The other turns down to the seed layer follow by exact division. The
displacement fixes the remaining turn. This gives an exact membership
test including misses.

The input to this calculation is a pair of marked scalar labels. For
point inputs the [toy experiment](235_code/compact_history.py) pays for
two complete point-to-label tables. That distinction controls the cost
of a single query.

## Operation sequence

Use $G=(A,B)$ with respective orders $q,p$, $M=qp$, $t=1-\omega$,
$L=\pi(\pi-1)$ and $N(L)=M$. Write $F_a(z)=\omega^a(1+tz)$.
The history and its observations are

$$
\begin{aligned}
s&\in S_D=\{s\in\mathbb Z[\omega]:0<N(s)\le D\},\quad
w=(a_0,\dots,a_{h-1})\in\{0,1,2\}^h,\\
z&=F_{a_0}\cdots F_{a_{h-1}}(s),\quad
Q=[z]G=([i]A,[j]B),\\
c&=a_0,\qquad \sigma=\sum_r a_r\bmod 3.
\end{aligned}
$$

The optional $c$ comes from a swap before the final executed fold.
The optional $\sigma$ comes from running $s+1$ through the same word
and measuring the displacement. Both are extra observations. The two
entries of the AUTOS graph of a single point do not supply these.

For the five-fold witness in note 234, the paired endpoint has labels
$(61,32)$. Its centered address $24+26\omega$ is **neither** of the
two valid lifts. Using the centered value alone would discard every match.

| Turn $c$ | Lift | Prefix read from it | Words after testing the disk |
|---:|---|---|---|
| 0 | $71-28\omega$ | 0001 | 00010 |
| 1 | $-77-21\omega$ | 1010 | 10100, 10101, 10102 |
| 2 | none | | |

With $c=1$ only the second row is visited. Its prefix sums to two,
so $\sigma=1$ forces the last letter $1-2=2\bmod3$. The inverse fold
returns $s=-5-4\omega$. Without either extra reading both rows survive.

## Bounding the possible lifts

Set $R_0=\sqrt D$ and $R_{r+1}=1+\sqrt3 R_r$. The triangle inequality
gives $|z|\le R_h$. Let $B_h$ be an integer upper bound on $N(z)$.
The script rounds radicals upwards at fixed precision and floors the
final square since the norm is integral.

For $h\ge2$, the previous lift equals one modulo $t$. Hence

$$z\equiv1+(1-c)t\pmod {t^2},\qquad (t^2)=(3).$$

Write $u=\pi i-(\pi-1)j$, so all lifts of the marked labels are
$z=u+Lk$. Since $3\nmid M$, the turn imposes one residue on both
coordinates of $k$,

$$k\equiv(1+(1-c)t-u)\overline L M^{-1}\pmod 3.$$

Put $x=u\overline L$. Then $N(x+Mk)=M N(z)\le M B_h$.
In the basis $1,\omega$, the norm is at least three quarters of
the square of either coordinate. For each coordinate $r$ enumerate
only the integers in the specified residue class satisfying

$$|x_r+Mk_r|\le \left\lfloor\sqrt{4MB_h/3}\right\rfloor.$$

**If $16B_h<27M$, each interval has length less than three in $k_r$.**
There is at most one pair of coordinates to test per turn. Discard
any lift failing the norm bound. Without a recorded turn try the three
residue classes. The same procedure enumerates all bounded lifts when
the intervals are wider.

For each surviving lift, [note 232](232_frame-tower.md) reads the
unique next letter $a$ and replaces $z$ by $(\omega^{-a}z-1)/t$.
Repeat $h-1$ times. At the seed layer subtract the prefix sum from
$\sigma$ modulo three, or try all three letters if $\sigma$ is absent.
Check the inverse image against the exact seed set. Every valid history
meets the interval and residue conditions, and each accepted inverse
sequence replays to the observed endpoint. Thus this procedure returns
the entire set of histories, including an empty set.

## Where the cost sits

Write $m=|S_D|=\Theta(D)$, $H=m3^h$ and $n=\#E$ for one column with
$p\asymp q\asymp n$. Then $M\asymp n^2$. The two intervals together
give $O(1+B_h/M)=O(1+H/M)$ candidate pairs per turn. At bounded
$H/M$ the following costs count ring operations on $O(\log M)$-bit
operands, group additions and expected hash lookups.

| Input | Setup | Retained entries | Per observation |
|---|---|---|---|
| Labels $(i,j)$ and disk bound | $O(h)$ | $O(1)$ | $O(h)$ |
| Synchronized points with full column tables | $O(p+q+h)$ | $p+q$ plus constants | two lookups and $O(h)$ |
| Enumerated histories grouped by point | at least $H$ writes | $H$ history rows | lookup and filter the bucket |

The disk test needs only $D$. A specified subset additionally needs a
membership test. Working space for a word is $O(h)$ trits. For $K$
point queries the column method costs $O((p+q)/K+h)$ per query including
setup. At $H=\Theta(M)$ it replaces a quadratic history table in $n$
with linear storage in $n$. A cold point query with these tables still
costs $\Theta(n)$, above the $\sqrt n$ scale for a single column.
There is no way here to infer a missing synchronized column.

## Computation checks

For $q,p=97,79$ and $D=21$, compare the full answer set against direct
forward point operations for every paired point and every combination
of the two optional trits. At each depth this gives $16M$ observations.
Across depths four and five all 245,216 sets agree, including 169,544
misses and 18,354 ambiguous cases. The faster flat index, computed by
evaluating each affine word on the seed labels, also agrees with the
forward records including multiplicities.

The following counts average uniformly over the $3M$ pairs $(Q,c)$,
before applying $\sigma$ or the seed test. The spread control also has
84 starts, stored as an explicit set of centered lifts.

| Support | Depth | Mean lifts visited | Minimum | Maximum |
|---|---:|---:|---:|---:|
| Disk | 4 | 0.144 | 0 | 1 |
| Disk | 5 | 0.439 | 0 | 1 |
| Disk | 6 | 1.334 | 1 | 3 |
| Disk | 7 | 4.031 | 3 | 7 |
| Spread | 5 | 28.611 | 27 | 31 |

For the spread sample the enclosing disk needs $D=2119$. The reader
reproduces every occupied fully tagged bucket, including the 6,615
ambiguous histories of note 234. For a sparse set dispersed over a
disk with $D=\Theta(M)$, the interval work can grow as $3^h$.

## Timings

One local Python run, medians of five batches. Each batch has 512
queries with both trits, either generated histories or uniform paired
points with independent uniform trits. Setup includes column indexing.
Observation acquisition, curve construction and test data generation
are excluded. The [larger toy pair](142_reflected-routes.md) uses
$D=360$, $m=1284$. There the script checks generated histories exactly
and replays all matches on uniform inputs. It skips the flat table.

| $q,p$ | $h$ | $H/M$ | $(q+p)/H$ | Setup ms | Generated µs | Uniform µs |
|---|---:|---:|---:|---:|---:|---:|
| 97, 79 | 4 | 0.89 | 2.59% | 0.064 | 14.2 | 4.4 |
| 97, 79 | 5 | 2.66 | 0.862% | 0.063 | 17.2 | 9.3 |
| 1447, 1483 | 7 | 1.31 | 0.104% | 1.451 | 24.3 | 6.4 |
| 1447, 1483 | 8 | 3.93 | 0.0348% | 1.426 | 27.8 | 14.6 |

The storage ratios compare entry counts. Actual bytes depend on the
representation. At five folds the flat index took 7.24 ms to build
and 0.46 µs per generated query. Equating setup plus query time puts
the crossover near 430 queries on that fixture. The flat index wins
on repeated lookup time when its storage fits. The crossover depends
on the implementation and workload.

Run `python3 -Werror notes/235_code/compact_history.py` from the repository root.
