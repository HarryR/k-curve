# Sparse projective residue trees for CF blocks

Let $R=\mathbb Z[\omega]$ and let $\pi$ generate a prime ideal. Residue
depth $n$ records $[A:C]\in\mathbb P^1(R/(\pi^n))$ for a primitive CF
column $(A,C)$. The root at depth zero is a single node. Write $q=N(\pi)$.
The root has $q+1$ children and each later node has $q$ lifts. This is the
projective residue description of the rooted Bruhat–Tits tree.
[Projective description](https://link.springer.com/article/10.1007/s40687-023-00419-6)

For two primitive columns $v=(A,C)$ and $w=(B,D)$,

$$
[v]=[w]\pmod{\pi^n}\quad\Longleftrightarrow\quad
\pi^n\mid AD-BC.
$$

Choose a unit coordinate in $v$ modulo $\pi^n$. The determinant condition
makes $w$ a multiple of $v$ by the ratio in that coordinate, and primitivity
of $w$ makes the ratio a unit. Consequently the deepest shared residue
node through a cap $N$ has depth $\min\{N,\nu_\pi(AD-BC)\}$, with
$\nu_\pi(0)=\infty$. Binary search finds this depth in $O(\log(N+1))$
divisibility tests. A known edge ending at depth $j$ needs one test
modulo $\pi^j$ to check the entire skipped segment.

Write $F(P)$ for the full CF fold of a prefix $P$, and
$v_B=F(B)(1,0)^\mathsf T$ for a block $B$. Then

$$
v_{PB}=F(P)v_B,\qquad
\det(F(P)v_B,F(P)v_{B'})=\det F(P)\,\det(v_B,v_{B'}).
$$

Since $\det F(P)=(-1)^{|P|}$, all split depths are preserved by the
same prefix. Given a catalog $\mathcal B$ of suffix blocks, a known
prefix $P$ and a target projective residue $z$, the lookup is

$$
z\ \xrightarrow{\ F(P)^{-1}\ }\ z'\ \xrightarrow{\ \text{residue tree}\ }\
\{B\in\mathcal B:[v_B]=z'\bmod\pi^N\}.
$$

This can jump over $|B|$ CF digits as one indexed block. Retain every block
in a collision bucket, check canonicality in the exact prefix context,
and use the full $F(B)$ to compose the next block. The first column alone
is sufficient to query a block's endpoint. The full matrix is required
to transport the following suffix. The prototype stores branch points
and occupied leaves, at most $2s-1$ nodes for $s>0$ occupied leaf labels.
Lookup follows the branches and checks the skipped edges. Its worst-case
path can still contain $\min\{N,s-1\}$ branch points. The divisibility
count for locating a shared depth is separate from the bit cost at large
moduli and from building the catalog.

## What the unrestricted CF tree contributes

A fixed CF prefix does give a residue constraint with exactly one
remaining digit. The relative endpoint is $[a:1]$, so it lies in the
chart with unit denominator. With exactly two remaining digits the
relative endpoint is $[ab+1:b]$. Every projective residue occurs. For
the chart $[x:1]$ use $(a,b)=(x-1,1)$. For the other chart $[1:y]$,
where $y\equiv0\pmod\pi$, use $(a,b)=(0,y)$. Lift each digit by a
multiple of $\pi^N$ until its norm exceeds four, which makes the
extension canonical after any prefix. The invertible prefix fold
permutes the target labels. The same argument gives full coverage for
any fixed number of remaining digits greater than two by first
appending arbitrary canonical digits up to the final two.

Thus a sparse tree for longer jumps needs a restricted set of blocks,
for example a finite catalog or a digit bound induced by an independent
height constraint. The residue label here belongs to the primitive
column of a frame. Frame scale and scalar relations in the pairing
groups require separate constraints.

Run `python3 notes/67_code/residue_tree.py`. The checks use the prime
over three and the prime over two. They test the same registered
branches in two CF frames, rejection inside a skipped edge, collisions
at the depth cap, and full two-digit coverage at residue depth three.
[Prototype and checks](67_code/residue_tree.py)
