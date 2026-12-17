# How precise must the marked frame be to read a turn?

A coarse position on each marked torus suffices to read the next turn
of the compact walk. On the larger [note 235](235_compact-history.md)
example **eight bits per column per step** suffice. A direct test of
the signed angular sectors leaves all three turns possible. Obtaining
the torus readings from points remains the expensive part.

## What the query supplies

Use the paired mark $G=(A,B)$, common turn $\Phi$ and $T=I-\Phi$ of
[note 232](232_frame-tower.md). Given the paired endpoint $Q$ and
recorded outer turn $c$, form the parent by public point operations,

$$P=T^{-1}(\Phi^{-c}Q-G).$$

The [swap](233_marked-swap.md) supplies $c$ during the walk. The
following rule reads the next unknown turn $a$ from $P$ whenever
there are at least two folds left and the radius condition below holds.
It uses no further swaps. Removing this turn gives the next parent by
the same formula. The remaining turn sum from the synchronized
displacement determines the seed-layer letter. Check the resulting
seed point against the sampled set. Without the sum, try all three
letters at that layer. A point outside the support can pass an
intermediate decision, so the seed check matters.

## Why division by three separates the branches

Put $\mathcal O=\mathbb Z[\omega]$, $t=1-\omega$, $\rho=\pi-1$,
$L=\rho\pi$ and $M=N(L)=qp$. Write $P=[z]G$ with the promised lift
$|z|\le R$. Each turn corresponds to a different residue

$$r_a=1+(1-a)t\equiv z\pmod{t^2},\qquad (t^2)=(3).$$

Use $Y=[3]^{-1}P$. Division by three is unique on both finite groups.
For a coefficient $y$ of $Y$, we have $3y=z+Lk$ for some $k\in\mathcal O$.
On the common torus $\mathbb C/\mathcal O$ this gives

$$
\frac yL=\frac{z}{3L}+\frac{k}{3},\qquad
k\equiv -r_a L^{-1}\pmod 3.
$$

Thus $y/L$ lies within $R/(3\sqrt M)$ of one of three fixed centers
$C_a=(-r_aL^{-1}\bmod3)/3$. Their pairwise torus distance is
$1/\sqrt3$. Indeed the nonzero differences of the numerators lie in
$(t)/(3)$ and have shortest representatives $\pm t$. Multiplication
by $L^{-1}$ permutes these two nonzero classes.

For the proof only, denote the labels of $Y$ by $(i,j)$. The
[common-address identity](141_common-scalars.md) gives

$$\frac yL\equiv\frac i\rho-\frac j\pi\pmod{\mathcal O}.$$

Round the two terms separately to the triangular grid
$g^{-1}\mathcal O/\mathcal O$, with $g^2$ cells. Subtract the rounded
positions and take the nearest of the three centers in torus distance.
Each rounding contributes at most $1/(\sqrt3 g)$ by the circumradius
of the triangular lattice. The triangle inequality proves uniqueness if

$$\boxed{\frac{R}{3\sqrt M}+\frac{2}{\sqrt3 g}
             <\frac{1}{2\sqrt3}.}$$

For an integer norm bound $B$ on $z$ the script checks
$4Bg^2<3M(g-4)^2$ with $g>4$. The radius decreases down the remaining
tree. At any fixed positive margin below $R/\sqrt M=\sqrt3/2$ a
constant grid works independently of the two orders.

## What the experiment actually stores

For the first column walk by $[3]A$ while advancing a torus position
by $1/\rho$. Assign each visited point the current rounded cell. Use
$[3]B$ and $1/\pi$ in the other column. This incorporates the division
into the calibration. The point reader receives only the two cell
indices for each decision. The centers are computed from the period
before examining any histories.

This takes $q+p$ point keys and additions, plus the terminal seed set
for full membership. A $16\times16$ cell fits in one byte. The Python
test represents it as two small integers. Each turn uses two lookups
and a fixed-size distance comparison, followed by an inverse fold
on points. Inverse multiplication by $T$ uses known scalars in the
toy code and can take $O(\log n)$ group additions for orders of
size $n$. The full column calibration still costs $\Theta(n)$.

## Which readings lose a necessary distinction?

On the small pair, strip the recorded turn of the five-fold walk.
The remaining four-fold support has 2,754 distinct paired points.

* The [marked angular sector](../scratchpad/marked-sectors.md) of
  each column, together with the remaining sum, gives 45 occupied
  combinations including identity cases. Every combination admits
  all three next turns. The same holds on $[3]^{-1}P$.
* Fix the remaining sum to zero. Connect two A points if some common
  B partner requires different next turns for them. Any deterministic
  summary of A used alongside B must distinguish the endpoints of
  every such edge. The verifier exhibits a clique of seven nonidentity
  A points and, reversing the roles, eight B points. Even an arbitrary
  six-valued local orientation on one side therefore fails with the
  opposite point fully supplied. This argument concerns separate
  summaries and leaves genuinely joint observations open.
* At $g=6$ every one of the 876 occupied cell pairs determines a
  single next turn, yet the nearest-center rule ties on 123 of the
  2,754 points. A table learned from the entire support could break
  those ties. The calibrated geometric rule uses the larger grid.

The full reader agrees with independent forward point operations on
all $3M=22{,}989$ parent and remaining-sum combinations at $g=12$ on
the small pair, including misses. For the [worked history](234_marked-observations.md)
the recorded turn removes the first 1 of 10102, the cell comparisons
read 010, and the remaining sum selects 2.

The exhaustive forward check at $g=16$ covers each intermediate depth
from two through the indicated parent depth. Counts below are for the
deepest layer, weighting each seed-word pair once.

| Column orders | Parent depth | Cells used per column | Correct next turns / histories | Failures or ties at $g=12$ |
|---|---:|---|---:|---:|
| 97, 79 | 4 | 97, 79 | 6,804 / 6,804 | 0 |
| 1447, 1483 | 7 | 256, 256 | 2,808,108 / 2,808,108 | 129 |

Only the second pair demonstrates a many-to-one reading at $g=16$.
The radius proof supplies the guarantee. The smaller grid's rare
failures show why an empirical accuracy close to one would be insufficient.

## Why a small output still carries substantial information

On either column of order $n$ two distinct torus positions are at
least $1/\sqrt n$ apart. If the cell readings agree for two points,
their distance is at most $\delta=2/(\sqrt3 g)$. For $g=16$,
$2\delta<1/2$, so doubling a difference this small doubles its
torus distance exactly. If the readings continue to agree through
$r$ doublings, the original distance was at most $\delta/2^r$.
Thus the sequence distinguishes all points once $4n<3g^2 4^r$.

On the larger pair, the number of distinct sequences after one, two
and three readings is respectively $256,1288,1447$ on A and
$256,1300,1483$ on B. This is an information statement related to
[note 127](127_transfer-without-an-index.md). It establishes no time
lower bound. The open issue is the cost of a joint next-turn reading
restricted to the compact family, without globally indexing each column.

Run `python3 -Werror notes/236_code/turn_cells.py` from the repository root.
