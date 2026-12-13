# Partial CF folds predict the sextic phase near termination

A matched comparison separates the CF contribution from prime norm.
The strongest held-out signal occurs one digit before the word ends,
and it is almost the same for prime and composite norms. At that
position the current column rules out one of the three final phases
exactly. [Note 59](59_cf-frobenius-residue-and-sextic-modes.md) defines
the phase, and [Note 60](60_cf-angular-action-and-phase-statistics.md)
tests isolated digits.

## On the norm-one slice, parity determines the phase

Let `R = Z[ω]` and `u = −ω`. For `N(α) ≡ 1 mod 4`, the class of
`α` modulo four is one of the six units, by Note 59. The reduction
from those units to `(R/2)× = F₄×` identifies the two signs.
Therefore the phase `j₀ mod 3` can be read from `α mod 2` by choosing
`uʲ⁰α ≡ 1 mod 2`. The norm-one condition still tells us whether
the phase exists.

The full CF fold modulo two is a sufficient state for updating the
coefficient pair modulo two. Write its columns as `v,w`. Appending
digit `q` replaces them by `qv+w,v`. The current first column alone
does not determine the next column because the update also uses `w`.

If exactly one digit remains, the final first column can only be `w`
or `v+w` modulo two. The two columns are a basis over `F₂`, so these
are the two nonzero vectors other than `v`. Thus the penultimate
first column tells us a phase the completed word cannot have. With
a uniform three-way baseline, conditioning on this exclusion is
worth `log₂(3/2) ≈ 0.585` bits per word.

## Matched experiment

Each prime is represented by its primary generator in the upper
half-plane. Controls are primitive integer coefficient pairs with
composite norm, the same primary congruence `a ≡ 2, b ≡ 0 mod 3`,
positive `b`, and norm `1 mod 12`. Matches share all of:

- one of 24 equal angular sectors in the upper half-plane
- one of eight logarithmic norm bins per octave
- the first CF digit
- total CF depth

The script matches without replacement with seed 61. It retains 3,123
of 4,472 primes below 200,000 for training and 14,188 of 15,092 in the
disjoint range from 200,000 to 1,000,000 for testing. It fits prime and
composite models separately. Every prefix evaluation uses unfinished
words only. The rows aligned to the end use the known total depth as
part of the retrospective experiment.

The baseline predicts the final phase from the angular bin, first
digit, and depth. A frequency table then adds either the first column
or the full fold modulo two or four. The baseline uses a symmetric
Dirichlet prior of four counts per class, and each fold-state table
shrinks toward that baseline with weight 24. Mod-four states are
identified up to simultaneous sign.

## Held-out results

The table reports mean log-loss improvement over the baseline in bits
per word. Each cell gives prime / composite results.

| Prefix | Held-out pairs | Column mod 2 | Fold mod 2 | Column mod 4 | Fold mod 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| First 2 digits | 14,089 | 0.0177 / 0.0172 | 0.0177 / 0.0172 | 0.0125 / 0.0135 | 0.0125 / 0.0135 |
| First 3 digits | 13,183 | 0.0855 / 0.0846 | 0.0759 / 0.0767 | 0.0571 / 0.0580 | 0.0334 / 0.0348 |
| First 4 digits | 9,406 | 0.1196 / 0.1154 | 0.0864 / 0.0857 | 0.0778 / 0.0741 | 0.0321 / 0.0306 |
| First 5 digits | 4,723 | 0.1130 / 0.1161 | 0.0727 / 0.0722 | 0.0698 / 0.0715 | 0.0257 / 0.0235 |
| First 6 digits | 1,042 | 0.0274 / 0.0341 | 0.0168 / 0.0208 | 0.0118 / 0.0172 | 0.0043 / 0.0053 |
| One digit left | 14,188 | 0.1802 / 0.1776 | 0.1388 / 0.1366 | 0.1139 / 0.1129 | 0.0543 / 0.0528 |
| Two digits left | 14,089 | 0.0339 / 0.0332 | 0.0299 / 0.0313 | 0.0270 / 0.0258 | 0.0184 / 0.0183 |
| Three digits left | 13,183 | 0.0050 / 0.0058 | 0.0052 / 0.0062 | 0.0017 / 0.0056 | 0.0024 / 0.0059 |

At one digit left, the exact exclusion rule held for every matched
test word. Dropping the excluded phase and renormalizing the baseline
gained **0.5646 bits on primes and 0.5615 on composites**.

Under this matching and scoring setup, the near-terminal signal is
shared by both cohorts. The coarse column tables generalize better
than the larger fold tables with this sample and smoothing scheme.
This ranking concerns statistical prediction. The full fold still
contains the information needed for the exact digit-by-digit update.
Fixed-prefix rows also select different sets of unfinished words, so
their scores do not trace a single population as it moves down the tree.
The experiment measures matched predictive gains, with no inference
about equality of the prime and composite distributions.

[Note 62](62_cf-fold-spectrum-and-hecke-moments.md) uses the same
matched cohorts to measure phase memory across several lags and tests
its mixed moments with the sixth angular harmonic.

## Reproduction

Run `python3 notes/61_code/partial_fold_phase.py` from the repository
root. The script checks the parity readout against the mod-four phase
and prints the matched scores and exact-exclusion gains.
[Experiment script](61_code/partial_fold_phase.py)
