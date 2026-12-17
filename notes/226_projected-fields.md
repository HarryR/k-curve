# The pairing targets of the A, B rectangle

In the [79/97 worked example](../AUTOS.md#worked-example), either
base-field pairing trace supplies the three-way distinction lost by
the two $y$ coordinates on the [624-step doubling walk](199_paired-coordinates.md).
This is an exact result for this marked walk. The same projection
can collapse every nonidentity element on other toy curves.

## Two extra fields

Choose independent second-line marks $Q_A,Q_B$ on the two extension
curves. Write $u=e_{97}(A,Q_A)$ and $v=e_{79}(B,Q_B)$ using reduced
Tate pairings. The input marks are the original $A=(50,5)$ and
$B=(1,43)$, including the choice of sign.

| | A column | B column |
|---|---|---|
| Coordinate field | $\mathbb F_{79}$ | $\mathbb F_{97}$ |
| Scalar field | $\mathbb F_{97}$ | $\mathbb F_{79}$ |
| Embedding degree | 16 | 13 |
| Ambient target field | $\mathbb F_{79^{16}}$ | $\mathbb F_{97^{13}}$ |
| Pairing image | $\mu_{97}$ | $\mu_{79}$ |
| Base trace values including identity | 7 | 7 |

With second arguments fixed the image of a row is
$([c]A,[c]B)\mapsto(u^c,v^c)$. This is faithful since both marks
have full prime order in their respective targets. Adding rows
multiplies images. For $C,D$ the exponent pairs are $(14,14)$ and
$(15,15)$. For the diagonals they are $(14,15)$ and $(15,14)$.
Multiplying either pair of rows gives $(u^{29},v^{29})$. The marked
product row has image $(u^{16},v^{52})$ since $210$ reduces differently
in the two columns. Producing a mixed term by bilinearity would require
a second-line input as in [note 225](225_toy-pairings.md).

## Simultaneous Frobenius

On the two **target values** the operation is $(z,w)\mapsto(z^{79},w^{97})$.
Equivalently we can apply Frobenius to each second-line mark. Applying
it to the rational first arguments alone fixes both.

The CRT multiplier is $176$ modulo $7663$, with residues $79$ and $18$.
It has order $\operatorname{lcm}(16,13)=208$. On the doubling walk,

$$176\equiv 2^{255}\pmod{7663},\qquad \gcd(255,624)=3.$$

Thus one Frobenius orbit visits exactly one residue class of step
indices modulo three. It also visits every index modulo 208, since
$\gcd(255,208)=1$. The 208-element orbit and the 208-position
$y$ quotient have different roles.

## The trace supplies the missing trit

For $z\in\mu_r$ define $S(z)=\sum_{i=0}^{k-1} z^{p^i}$.
It is constant on each Frobenius orbit. For the chosen second-line
marks the actual readings are

| Doubling step $n\bmod 3$ | $S(u^{2^n})$ over 79 | $S(v^{2^n})$ over 97 |
|---|---:|---:|
| 0 | 20 | 72 |
| 1 | 6 | 60 |
| 2 | 66 | 89 |

Each column has three distinct values. Changing the auxiliary marks
can change the table. The two $y$ readings determine $n\bmod208$,
as checked again on all 624 steps. Because 208 and 3 are coprime,
either trace together with both $y$ readings identifies the step.
The trit refers to the doubling index $n$, not to the point scalar
$2^n$ reduced modulo three. No arbitrary point decoder follows.

## Compare the other toys

Counts below include the target identity. The full image has $r$
values. The base trace can have at most $1+(r-1)/k$ values.

| Model | $p$ | $r$ | $k$ | Distinct base traces | Upper bound |
|---|---:|---:|---:|---:|---:|
| Smaller swapped pair, first column ($b=3$) | 7 | 13 | 12 | 2 | 2 |
| Smaller swapped pair, second column ($b=6$) | 13 | 7 | 2 | 4 | 4 |
| BN | 19 | 13 | 12 | 2 | 2 |
| BLS12 | 37 | 13 | 12 | 2 | 2 |
| Degree-six control | 43 | 13 | 6 | 3 | 3 |
| BN | 103 | 97 | 12 | 9 | 9 |
| BLS12 | 727 | 241 | 12 | 20 | 21 |

On BLS12-727 one trace fibre has 24 elements, joining two orbits
of size 12. For every tested $k$ divisible by six, the two relative
traces down to degrees $k/2$ and $k/3$ together distinguish all $r$
target elements. Conversely, the relative norm to **any** proper
subfield is always one on $\mu_r$, since $r$ divides $p^k-1$ but
does not divide $p^d-1$ for a proper divisor $d$ of $k$.

[Reproduce the projections](226_code/projected.py) with
`python3 -Werror -m notes.226_code.projected`. The checks evaluate
pairings on the worked rows and enumerate powers of the paired marks
to count trace fibres, avoiding repeated Miller evaluations.
