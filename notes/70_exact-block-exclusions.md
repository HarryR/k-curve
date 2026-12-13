# Exact algebraic exclusions for a radix block

Let $S$ be the seed points, $U$ the high-block states generated from
$S$, and $m$ the low-block radix power. Each branch asks whether
$Q-[d]G\in[m]U$ for $0\le d<m$. A surviving branch continues
from $[m^{-1}](Q-[d]G)$ on the smaller tree when $m$ is invertible
on the source line.

## Source-curve exclusion with Semaev’s polynomial

On the source curve, use the set of
abscissae of $[m]U$ and form the product of
$S_3(X,x(Q),x(H))$ over those abscissae $x(H)$. Reduce the product
modulo the polynomial with roots $x([d]G)$ of the nonzero offsets.
A gcd finds the potentially viable offsets of the whole block. The
survivors need a signed point check, with the identity handled
separately. [Semaev's summation polynomials](https://eprint.iacr.org/2004/031.pdf)

On the order-11827 fixture the high side has 189 states and the
low side 27 offsets. On 24 inside and 24 outside queries the
abscissa certificate retains an average of 2.33 and 1.17 offsets,
respectively. It excludes no true offset, and the signed check
matches direct membership in all cases. The implementation
multiplies one quadratic per distinct high abscissa per query.
Direct point lookup is much faster at this size.

## Pairing-target exclusion with a geometric product

Fix a nonzero dual point $R$. Write $z=e(G,R)$ and $t=e(Q,R)$.
If $H$ is the target
image of the high states, then $P(Y)=\prod_{h\in H}(Y-h)$ certifies
each branch by $P(tz^{-d})=0$. Each seeded high interval of length
$L$ gives a run of roots $c r^j$ for $0\le j<L$. Its signed
coefficients in descending order satisfy

$$
b_0=1,\qquad
b_k=-b_{k-1}c r^{k-1}\frac{1-r^{L-k+1}}{1-r^k}
$$

for $L<\operatorname{ord}(r)$. Thus the block polynomial can be
constructed directly from the seed and the run length. The target
test constructs the run coefficients without listing the high
points, and uses a separate point list only as an oracle.

For $P(Y)=\sum_k p_kY^k$ and $w=z^{-1}$, the evaluations form one
geometric convolution:

$$
P(tw^d)=w^{-\binom d2}\sum_k
\left(p_k t^k w^{-\binom k2}\right)w^{\binom{d+k}2}.
$$

For one high run with $r=z^m$, the product over the entire low
block simplifies to a single interval product:

$$
\prod_{d=0}^{m-1}\prod_{j=0}^{L-1}(tz^{-d}-c z^{mj})
=z^{-L\binom m2}\prod_{k=0}^{mL-1}(t-cz^k).
$$

Its nonzero value certifies that the block is empty using one field
value. The product formula on its own still has $mL$ factors.
The harness verifies these identities on all 97 elements of an
actual pairing target.
The product polynomial still has degree equal to the number of
distinct roots when the runs are disjoint. The convolution produces
one output per candidate offset. The construction avoids part of
the explicit point enumeration, while its coefficient and output
sizes still grow with the block.

## Reproduction

From the repository root, run the timed demo or the reference checks.

```sh
python3 notes/70_code/block_exclusions.py
python3 notes/70_code/block_exclusions.py --width 9 --high-length 6 --seed-count 5 --inside
python3 notes/70_code/block_exclusions.py --check
```

The demo samples uniformly on the toy line by default. `--inside`
samples from the generated subtree. The scalar is used to generate
the query point and check the result. The recovery stage receives
only the public point. The output reports the precompute size and
time, then the time for the abscissa test and signed verification.

To query your own curve, put `notes/70_code` on the import path and
reuse the same precompute across public queries.

```python
from block_exclusions import precompute_source

index = precompute_source(curve, generator, seed_scalars, width=m, high_length=L)
matches = index.recover(public_point)
```

The indexed descendants of a seed scalar $s$ are
$[m(s+j)+d]G$ for $0\le j<L$ and $0\le d<m$. The result maps each
verified low offset to matching scalars modulo the curve order. An
empty result means the supplied point falls outside the generated
subtree. Precomputation enumerates the high side and the low offsets
separately.
[Block exclusion checks](70_code/block_exclusions.py)
