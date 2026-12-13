# The real CF fold spectrum and mixed Hecke moments

The real canonical CF transfer operator has a natural mod-two extension.
In finite approximations its leading eigenvalue in the phase-carrying
block is about **−0.567** relative to the scalar leading eigenvalue.
A bounded-denominator rational control and the matched prime and
composite samples all show alternating, decreasing real phase moments
over the first five lags. The larger matched sample shows no clear
prime-specific difference in the mixed sixth-harmonic averages tested
here.

## How to follow the code from a point

Run `python3 notes/62_code/fold_spectrum.py --point-example` to trace
`Curve.toy(2281, 164).point(8, 26).frame()`. The example reads
`Frame.address()`, appends each digit with `eis_canon.fold_step()`,
and reads both columns at each prefix. `Frame.fold()` uses the same
step. Multiplying the first column by `Frame.s` and evaluating both
coordinates in the base field recovers the point at the endpoint.
The trace also displays the mod-two label of each primitive column and
which scaled prefixes lie on the curve.
[Frame](../draft/frame.py) · [Canonical fold](../draft/eis_canon.py)

The exact fold works for Eisenstein digits. The three-colour labels
and the real remainder-grid spectrum in this note apply to words with
real integer digits. To read the Frobenius phase on the norm-one slice,
the input is the coefficient slope of the marked Frobenius generator.
The worked point uses its lifted coordinate slope to show the same
fold step.

The full script checks the real branch rule against `draft`, reports
the finite-grid spectrum, then replays real rational words to check
the recursive modes against exact prefix columns. Finally it reuses
Note 61's matched prime and composite samples to measure the angular
and residue moments, and checks exact folds on large curves. The
sampled words show whether the sign pattern seen on the grid also
appears in the terminal phase measurements.

## Transfer operator for the canonical denominator ratio

Let $r=Q_{k-1}/Q_k$ be the ratio of successive denominators after a
prefix. Appending $q$ takes $r$ to $h_q(r)=1/(q+r)$. This is
the inverse branch used by the nearest-integer Gauss map in
[Kim, Lee & Lim, §1.2](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.70333).
Here we use the **real** coefficient slice of the Eisenstein canonical
tree. Past the first tail digit, the admissibility rule for integer
$q$ is $\lvert q+r\rvert>2$. In particular $q=2$ requires
$r>0$, and $q=-2$ requires $r<0$. The first tail digit has the
special midpoint rule in [canonical addressing](../draft/eis_canon.py).
The grid uses branch interiors. The rational samples use the exact
canonical address, including its boundary choices.

Write $D(q)=\begin{pmatrix}q&1\\1&0\end{pmatrix}$, and let $g$ be the
fold modulo two. The extended operator at the real Jacobian weight is

$$
(Lf)(r,g)=
\sum_{q:\,\lvert q+r\rvert>2}
\frac{f\bigl(h_q(r),\,g\,\overline{D(q)}\bigr)}{\lvert q+r\rvert^2}.
$$

This uses the one-dimensional Jacobian. The paper uses the
two-dimensional Jacobian and a scalar exponential weight for an
additive digit cost. Here each branch applies a permutation of the
six elements of $\mathrm{GL}_2(\mathbb F_2)\cong S_3$. In the sign
block, the even update acts by $-1$ and the odd update by $+1$.
For the two-dimensional standard block, use the permutation action on
the three nonzero columns restricted to the subspace whose coordinates
sum to zero. This block carries the nonconstant first-column phase
observable. The regular representation has two copies of the standard
block.

The finite matrix averages the real branch Jacobian over equal
source intervals. Its entries are computed from exact interval-overlap
formulas, evaluated in floating point. Digits are truncated at
$\lvert q\rvert\le M$, omitting a central interval of length
$2/(M+1/2)$ from the branch images. We divide the largest-modulus
eigenvalues of the two nontrivial blocks by the leading scalar
eigenvalue for the same grid and cutoff.

| Bins | Digit cutoff | Scalar eigenvalue | Relative sign | Relative standard |
| ---: | ---: | ---: | ---: | ---: |
| 80 | 80 | 0.974197 | −0.221824 | −0.567256 |
| 80 | 320 | 0.993524 | −0.217511 | −0.567050 |
| 160 | 320 | 0.993519 | −0.217808 | −0.567048 |
| 320 | 320 | 0.993517 | −0.217862 | −0.566974 |
| 320 | 640 | 0.996756 | −0.217154 | −0.566957 |

The negative standard eigenvalue suggests alternating phase memory in
the real interior model. These are eigenvalues of finite matrices.
A spectral bound for the infinite operator and a decay law for
norm-conditioned words would require separate arguments.

## Recursive folds for the two modes

Every mod-two fold permutes the three phase labels by
$j\mapsto t+\epsilon j$ modulo three, where $\epsilon\in\{1,-1\}$.
A digit acts as $(t_q,\epsilon_q)=(2,-1)$ for even $q$ and $(1,1)$
for odd $q$. Concatenating blocks composes their actions in word order.
The composition law is

$$
(t,\epsilon)(u,\eta)=(t+\epsilon u\bmod3,\ \epsilon\eta).
$$

The identity is $(0,1)$. The first-column phase of a block is $t$,
its action on label zero. For a prefix $(t,\epsilon)$ and a suffix
$(u,\eta)$, the relative terminal phase is $\zeta^{\epsilon u}$ with
$\zeta=\exp(2\pi i/3)$. Thus the shift of the prefix cancels and its
sign tells us whether to conjugate the suffix mode.

Let $K_{\rm e}$ and $K_{\rm o}$ sum the real inverse branches with even
and odd digits, respectively, using the Jacobian above. Start with
$F_0=1$ for the empty suffix and append branch choices by

$$
F_{\ell+1}
=\zeta K_{\rm o}F_\ell+\zeta^2 K_{\rm e}\overline{F_\ell}.
$$

$F_\ell(r)$ sums the relative phase over $\ell$-digit continuations
from $r$ with positive prefix sign. A negative prefix sign reads its
conjugate. This is a real-linear recurrence on one complex function.
In real and imaginary coordinates it is the standard block used in
the finite-matrix experiment.

The angular mode also has an exact recursion. If the two columns of
the integer CF fold represent Eisenstein integers $z=a+b\omega$ and
$w=c+d\omega$, the next digit replaces $(z,w)$ by $(qz+w,z)$. Put
$\xi=w/z$. Then

$$
\xi'=\frac{1}{q+\xi},\qquad
H'=H\left(\frac{\overline{q+\xi}}{q+\xi}\right)^3,\qquad
N(z')=N(z)\lvert q+\xi\rvert^2.
$$

The denominator ratio $r$ still governs admissibility. The words
$[0,4]$ and $[2,4]$ have the same $r$ and mod-two fold, while their
first columns represent $1+4\omega$ and $9+4\omega$ and have different
sixth harmonics. The complex ratio $\xi$ supplies the angular branch
factor. To fold a mixed moment recursively, carry both residue signs,
multiply each branch by its angular factor, and change the residue
sign by $\epsilon_q$. Conjugating the whole mixed function would flip
the angular harmonic as well. The angular factors telescope to the
endpoint phase ratio, and a prime-norm restriction enters through
the terminal norm.

## Phase memory in rational words

Label each nonzero first column modulo two by the phase from
[Note 61](61_partial-cf-fold-and-terminal-phase.md), and write
$P_k=\exp(2\pi i j_k/3)$ for this label at prefix length $k$.
On the norm-one slice $P_n$ is the Frobenius phase mode. For a word
of depth $n$, measure $Z_s=P_n\overline{P_{n-s}}$ at lag $s\ge1$.
Use all words with $n>s$ in each comparison. The exact last-digit
exclusion gives $\operatorname{Re}Z_1=-1/2$ for every word.

The rational control enumerates reduced $a/b$ in $(-1/2,1/2)$
with $100\le b<300$, with no norm or primality restrictions. For
the norm cohorts, use the same seeded pairing and eligibility rules
as Note 61, including the marked primary representative and matching
by angular sector, log-norm bin, first digit and total depth.

| Lag | Rational words | Real mean | Matched pairs, $200{,}000\le N<10^6$ | Prime real mean | Composite real mean |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24,314 | −0.5000 | 14,188 | −0.5000 | −0.5000 |
| 2 | 23,914 | +0.2868 | 14,089 | +0.2842 | +0.2949 |
| 3 | 20,788 | −0.1673 | 13,183 | −0.1595 | −0.1709 |
| 4 | 12,392 | +0.1057 | 9,406 | +0.0998 | +0.1062 |
| 5 | 3,460 | −0.0712 | 4,723 | −0.0722 | −0.0636 |

The sign alternation agrees with the finite-matrix prediction.
The table compares terminal moments from changing subsets of words
and includes the canonical boundary and stopping rules. It does not
estimate an asymptotic per-digit decay rate.

## The joint residue and angular mode

Use $H=\exp(-6i\arg(a+b\omega))$, the conjugate of the sixth angular
mode in [Note 60](60_cf-angular-action-and-phase-statistics.md).
At lag zero use $Z_0=P_n$ to recover Note 60's endpoint observable
$Z_0H$. For the other lags compare $Z_sH$, the angularly weighted
memory of the prefix phase. Subtract the matched angular sector's
midpoint mode $H_{\rm mid}$ in a second calculation to look
at $Z_s(H-H_{\rm mid})$ within sectors. This is a fixed-reference
contrast. The two variants each retain possible dependence on the
residue marginal.

The table shows **prime minus composite** means in the larger range.
The two entries in parentheses are the descriptive paired standard
errors of the real and imaginary components.

| Lag | Joint difference (SE) | Within-sector difference (SE) |
| ---: | --- | --- |
| 0 | −0.00255 + 0.00498i (0.00840, 0.00835) | +0.00245 − 0.00091i (0.00190, 0.00187) |
| 1 | +0.00287 + 0.00007i (0.00748, 0.00726) | +0.00207 − 0.00024i (0.00183, 0.00182) |
| 2 | +0.00003 − 0.00067i (0.00812, 0.00813) | −0.00046 + 0.00061i (0.00188, 0.00186) |
| 3 | −0.00253 − 0.00008i (0.00873, 0.00855) | +0.00046 − 0.00116i (0.00192, 0.00195) |
| 4 | +0.00594 + 0.01625i (0.01013, 0.01041) | −0.00162 + 0.00393i (0.00231, 0.00226) |
| 5 | −0.00904 + 0.00191i (0.01482, 0.01428) | −0.00028 − 0.00329i (0.00323, 0.00342) |

Every component in the larger range is within two paired standard
errors of zero. In particular, the raw lag-one joint mean has real
part $+0.02345$ for primes and $+0.02058$ for composites. The
matched comparison supports a shared CF explanation for the phase
memory at these scales. Equality of the prime and composite
distributions and independence from the angle remain open.

## Exact folds at full curve size

Run `python3 notes/62_code/fold_spectrum.py --large-curves` to reproduce
the scaling check. With seed 62, the script samples field $x$ values
until it has 16 points on each curve. These four primes are $3\bmod4$,
so it chooses the $y$ returned by raising the right-hand side to
$(p+1)/4$ and checks the square. BN254 and BLS12-381 use the standard
seeds from [`draft/family.py`](../draft/family.py).

Each point passes `point.frame().xy() == point.xy()`. For the same
word, the script also checks that reducing all four fold entries after
each digit gives the same result as reducing the exact final fold.
The depth ranges below are for these samples. The median timings
are from one local run and cover point construction, frame construction
and reconstruction, before the separate mod-two check.

| Curve | Field bits | Point-frame digits | Real point words (of 16) | Frobenius-frame digits | Median round-trip (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| secp160k1 | 160 | 43–55 | 0 | 36 | 5.13 |
| secp256k1 | 256 | 71–83 | 0 | 52 | 8.90 |
| BN254 | 254 | 70–80 | 0 | 3 | 8.61 |
| BLS12-381 | 381 | 108–123 | 0 | 5 | 16.03 |

The exact fold takes one update per digit and uses integers that grow
with the input. The mod-two fold keeps a fixed-size matrix. The complex
digits in the point samples give matrices in $\mathrm{SL}_2(\mathbb F_4)$,
of order 60. The real-slice spectrum above uses the six-element group
over $\mathbb F_2$. Measuring the spectrum for general point frames
would require the complex branch geometry and its residue extension.

Frobenius words are the real coefficient addresses of the marked
`curve.pi`. BN254 and BLS12-381 have short Frobenius words even though
their point frames have many digits. Field size alone gives little
guidance about how many digits of Frobenius phase memory can be tested
on those family members.

For the active-phase check, the script also builds `Curve.j0(2**255 + 821, 7)`
over a fixed 256-bit prime congruent to $1\bmod12$. Its Frobenius word
has 48 digits. The mod-two fold gives active twist indices **0 and 3**,
and direct reduction of the six unit multiples of Frobenius modulo
four gives the same two indices. This is a full-size check of the
exact phase rule from [Note 59](59_cf-frobenius-residue-and-sextic-modes.md).

## Reproduction

With NumPy, SciPy and the repository dependencies installed, run
`python3 notes/62_code/fold_spectrum.py` from the repository root.
The script checks the real interior branch rule against the exact
canonical rule, verifies the recursive residue and angular products
on the rational cohorts, reports the eigenvalues, and prints the
complex moments for both denominator bands and both matched norm ranges.
Use `--large-curves` for the scaling check or `--point-example` for the
exact point trace. The shared harness also runs the point-operation
and gap checks documented in Notes 63–65.
[Experiment script](62_code/fold_spectrum.py)
