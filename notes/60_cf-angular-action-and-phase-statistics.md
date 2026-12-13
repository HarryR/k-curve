# An angular Hecke mode on CF directions and a test of the mod-four phase

[Note 59](59_cf-frobenius-residue-and-sextic-modes.md) gives an exact finite
observable from the CF word of the Frobenius coefficient pair. Here we
compare it with an angular character. The exact multiplication action and
the exploratory statistics address different questions.

## Multiplication on CF directions

Take the rational slice of the Eisenstein direction tree. Multiplication
by $\alpha=a+b\omega$ acts on the coefficients of $x+y\omega$ by

$$
M_\alpha=\begin{pmatrix}a&-b\\b&a-b\end{pmatrix},
\qquad \det M_\alpha=N(\alpha).
$$

Apply the matrix and canonicalize the resulting direction using
`Frame.from_vector`. For $6\mid m$, the function

$$
H_m([x:y])=\left(\frac{x+y\omega}{|x+y\omega|}\right)^m
$$

satisfies

$$
H_m(M_\alpha[x:y])=\left(\frac{\alpha}{|\alpha|}\right)^m H_m([x:y]).
$$

Positive scale cancels and the exponent removes unit ambiguity, so the
multiplier is the conductor-one angular character of the principal ideal
$(\alpha)$. For prime norm the matrix acts by a finite-index change of
lattice. Ordinary CF steps in `Move` have unit determinant.

The script checks the sixth harmonic exactly by cross multiplication in
$R$: the phase of a nonzero $\beta$ is $(\beta/\bar\beta)^3$.
For $\alpha=-7+3\omega$, its application to $[3:2]$ gives the word
`[2, 2, 5]`. Dropping that word's last digit gives `[2, 2]`.
Applying the matrix to the parent of $[3:2]$ instead gives
`[1, 2, 3]`. Thus the eigenfunction identity concerns multiplication
on encoded directions. There is still a question about what spectral
information a transfer operator for CF descent can recover.

An endpoint phase ratio alone cannot change that transfer spectrum on
a function space where multiplication by $H_m$ is invertible. For a
transfer operator $Lf(x)=\sum_{Ty=x}w(y)f(y)$, weighting a branch by
$H_m(y)/H_m(x)$ gives exactly $H_m^{-1}L H_m$. A spectral test that
uses additional state, such as the fold modulo four, can distinguish
information beyond this conjugation.

## Condition on the first CF digit

Use the primary Eisenstein generator of each prime $p\equiv1\pmod{12}$,
conjugating it when necessary to select the upper half-plane. Each
rational prime then contributes one observation. The finite phase
$k\in\{0,1,2\}$ is the first active twist index in Note 59. It is computed
for this marked generator. It can shift when the curve model chooses
a different unit multiple.

Group the observations by first CF digit and keep groups with at least
30 primes and words with at least two digits. Test three observables
against 199 shuffles of the phase labels **within** those groups, using
seed 60. The first two scores are sums of Pearson statistics across
groups, with the second and last CF digits reduced modulo 4. The third
score is the absolute mixed Fourier average
`|mean(exp(2πik/3) exp(−6i arg α))|`. Shuffling within groups keeps the
phase frequencies of each first-digit group fixed.

| Prime range | Primes | Observable | Observed score | Shuffle 95th percentile | Upper-tail fraction |
| --- | ---: | --- | ---: | ---: | ---: |
| Below 200,000 | 4,086 | Second digit | 61.94 | 95.10 | 0.840 |
| Below 200,000 | 4,086 | Last digit | 130.18 | 94.31 | 0.005 |
| Below 200,000 | 4,086 | Angular mode 6 | 0.00783 | 0.02160 | 0.690 |
| 200,000 to 1,000,000 | 14,341 | Second digit | 87.83 | 163.10 | 1.000 |
| 200,000 to 1,000,000 | 14,341 | Last digit | 135.42 | 156.13 | 0.410 |
| 200,000 to 1,000,000 | 14,341 | Angular mode 6 | 0.00400 | 0.01059 | 0.705 |

The last digit had an elevated score in the smaller range and fell
inside the shuffle range on the disjoint larger sample. Neither the
second digit nor the mixed angular mode had an elevated score in
either range. These are exploratory comparisons with a conditional
shuffle model. They do not establish independence of the phase from
the digits or the angle. The complete CF word still recovers the
phase exactly by the fold in Note 59.

A follow-on is to compare **partial fold matrices modulo 4**, rather
than isolated digits. The matrix retains the ordered product used by
the exact residue test. Testing how its predictive power changes
with prefix length would help distinguish a gradual signal from
information supplied mainly by the terminating digits.
That comparison is run in
[Note 61](61_partial-cf-fold-and-terminal-phase.md), with matched composite
controls and an exact rule for the last digit.

## Reproduction

Run `python3 notes/60_code/cf_phase_statistics.py` from the repository root.
[Verification and permutation script](60_code/cf_phase_statistics.py)
