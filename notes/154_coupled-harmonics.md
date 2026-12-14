# Coupled harmonics of the 32-position circuit

[Experiment](154_code/coupling.py) · [The projected grid](153_positions.md) ·
[Doubling on the tangent projection](105_doubling-orbits.md)

On both small controls, two rotation-invariant readings jointly label
every doubling column. They allow a calibrated correction of the first
harmonic. The table still needs one entry for every column. We also
test two ways one might hope to dispense with that table.

## 1. The two shifts

Use the grid of note 153. Its entries are $c(W^i[2^j]G)$ with
$i\bmod32$ and $j\bmod R$. Here $c=1-3b/y^2$. Let $\zeta$ have
order 32 in $\mathbb F_{p^2}$. Normalize the transform by 32 so that
multiplication of coordinate readings becomes cyclic convolution:

$$
Z_f(P)=\frac1{32}\sum_{i=0}^{31}\zeta^{-fi}c(W^iP).
$$

The rotation acts diagonally, $Z_f(WP)=\zeta^f Z_f(P)$. Doubling
mixes frequencies. Write $Z=Z(P)$, $Z'=Z(2P)$ and let $\delta$ be
one at frequency zero and zero elsewhere. With $*$ denoting cyclic
convolution modulo 32, we have
$$
D=4\delta-3Z*Z,\qquad (\delta-Z')*D*D=64(\delta-Z).
$$
This is exactly the transform of
$(1-c(2P))(4-3c(P)^2)^2=64(1-c(P))$.
It gives a law for all 32 modes including the terms responsible for
changes in the normalization. Rotation respects this coupling because
the indices in every convolution term add to the output index.

## 2. Conjugation and the alternating mode

Frobenius gives $Z_f^p=Z_{pf\bmod32}$ since $c$ is field-valued.
There are two fixed modes, 0 and 16, plus fifteen conjugate pairs.
Write $N_f=Z_f Z_f^p$. Its rotation weight is $(1+p)f\bmod32$.

| $p\bmod32$ | Conjugate of odd $f$ | $N_f(WP)$ for odd $f$ | Invariant $A_f$ |
|---:|---|---|---|
| 31 | $-f$ | $N_f(P)$ | $N_f$ |
| 15 | $16-f$ | $-N_f(P)$ | $N_f/Z_{16}$ |

The second row also describes the field arithmetic of secp256k1.
For example $Z_1^p=Z_{15}$ and $Z_3^p=Z_{13}$ in that row.
The alternating mode $Z_{16}$ flips sign on every step, exactly
canceling the sign of both norms. This formula requires a nonzero
denominator. All 32 modes are nonzero throughout the two tested grids.

## 3. Recovering the correction with a table

Use $A(P)=(A_1(P),A_3(P))$. Taking each doubling column once is
enough because $A(WP)=A(P)$.

| $q$ | $p$ | Columns $R$ | Distinct $A_1$ | Distinct $A_3$ | Distinct pairs |
|---:|---:|---:|---:|---:|---:|
| 2096449 | 2099263 | 10919 | 10881 | 10895 | 10919 |
| 2527297 | 2528527 | 13163 | 13130 | 13138 | 13163 |

Each single reading has collisions. The pairs have none on these
examples. Store the following value at the key of each column:
$$
K(A([2^j]G))=1/Z_1([2^j]G).
$$
Then the corrected reading is
$$
\boxed{F(P)=K(A(P))Z_1(P),\qquad F(W^i[2^j]G)=\zeta^i.}
$$
It obeys both $F(WP)=\zeta F(P)$ and $F(2P)=F(P)$, including the
wrap. Each point has six equivalent signed CM representatives in this
grid. The reading gives its projected row, without distinguishing the
six representatives. The paired key identifies the column relative to
the chosen mark. There is no proof of injectivity on other pairs.

After setup a query needs a single short circuit and a lookup.
Calibration takes $O(32R)$ coordinate samples and $O(R)$ stored entries.
The two observed counts alone do not establish a special identity
between the two invariants. Two field values also give a large space
in which distinct columns can land.

## 4. Can a product or ratio replace the table?

On **each tested grid**, even arbitrary fixed integer powers of all
32 modes cannot give a nonconstant rotation that is invariant under
doubling. Negative powers include ratios. To see this, first replace
each conjugate mode by the $p$th power of its partner. This gives a
multiplicative character of the product group
$$
T=(\mathbb F_p^\times)^2\times(\mathbb F_{p^2}^\times)^{15}.
$$
Here a monomial is a homomorphism into the extension field's units,
possibly multiplied by an overall constant. To be doubling-invariant
it must kill the coordinatewise ratios of the mode vectors at
$[2^j]G$ and $G$.

The first 48 such ratios already generate $T$. For every prime $\ell$
dividing $p^2-1$, project each cyclic coordinate of order $n$ divisible
by $\ell$ to its $\ell$th roots via exponent $n/\ell$. Write these
roots as powers of one generator of order $\ell$. The resulting
vectors span $T/T^\ell$ in every case.

| $p$ | Rank 17 of 17 | Rank 15 of 15 |
|---:|---|---|
| 2099263 | 2, 3, 11, 17, 1871 | 32801 |
| 2528527 | 2, 3, 7, 11, 13, 421 | 23, 6871 |

A proper generated subgroup would leave a nontrivial finite abelian
quotient and thus a prime-order quotient, contradicting one of these
rank checks. Hence any monomial constant under doubling is constant
everywhere on the grid. This explains why the invariant pair can help
as a key even though no fixed product of powers supplies the correction.

## 5. Ratios of sums through degree three

Suppose a ratio $P(Z)/Q(Z)$, defined everywhere on the grid, reads the
first rotating phase. Normalize its value at the mark to one. Split
each polynomial into components by weight, adding the frequency
indices of each monomial modulo 32. For every doubling column $Z_j$
we must have
$$
P_{f+1}(Z_j)=Q_f(Z_j)\qquad(f\bmod32).
$$
Indeed the ratio on row $i$ is $\zeta^i$, and the 32 rotations give
these equations by Fourier inversion. The split allows completely
arbitrary polynomials, including ones mixing all weights.

For total degree at most three in each polynomial, every adjacent
pair of weights contains 409 or 410 monomials in total. On the first
412 doubling columns, the corresponding evaluation matrices all have
full column rank over $\mathbb F_{p^2}$ on both curves. The only
solution has all coefficients zero, contradicting a valid denominator.
This excludes that degree range for the normalized first phase using
these inputs. It gives no bound on higher-degree circuits, alternative
observables, or samples from more than one doubling step.

Run `python3 -Werror -m notes.154_code.coupling`. The script computes
the full grids and verifies conjugation, nonvanishing and column keys.
It checks the convolution formula at four transitions including the
wrap, the correction at every column of the reference row and every
rotation of the first column, and the rank certificates above. Only
the two small controls are enumerated. No large-curve calibration or
rank claim is implied.
