"""Compare held-out CF prefix predictions on matched prime and composite norms."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import atan2, gcd, isqrt, log2, pi, sqrt
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from sympy import primerange

from draft import Eis, eisenstein_prime
from draft.eis_canon import address
from draft.eisenstein import UNITS_NEG_W as UNITS

ANGLE_BINS = 24
HEIGHT_BINS_PER_OCTAVE = 8
PRIOR_WEIGHT = 24
SQRT3 = sqrt(3)

PHASE_BY_PARITY = {(u.conj().a % 2, u.conj().b % 2): j
                   for j, u in enumerate(UNITS[:3])}


@dataclass(frozen=True)
class Word:
    sector: int
    first: int
    folds: tuple[tuple[int, int, int, int], ...]
    phase: int
    angle: float

    @property
    def depth(self) -> int:
        return len(self.folds)

    @property
    def baseline_key(self):
        return self.sector, self.first, self.depth


def coarse_bin(a, b, norm):
    angle = coefficient_angle(a, b)
    return int(HEIGHT_BINS_PER_OCTAVE * log2(norm)), int(ANGLE_BINS * angle / pi)


def coefficient_angle(a, b):
    return atan2(SQRT3 * b, 2 * a - b)


def word(a, b, sector):
    digits = address(Eis(a), Eis(b))
    assert digits and all(digit.b == 0 for digit in digits)
    folds = []
    A, B, C, D = 1, 0, 0, 1
    for digit in digits:
        q = digit.a % 4
        A, B, C, D = (A * q + B) % 4, A, (C * q + D) % 4, C
        folds.append((A, B, C, D))
    # Check the parity decoder against the original mod-four phase test.
    alpha = Eis(a, b)
    phase = next(j for j, u in enumerate(UNITS[:3])
                 if (u * alpha).a % 4 in (1, 3) and (u * alpha).b % 4 == 0)
    assert PHASE_BY_PARITY[A % 2, C % 2] == phase
    return Word(sector, digits[0].a, tuple(folds), phase, coefficient_angle(a, b))


def composite_pairs(start, stop, primes, coarse_bins):
    """Primitive, primary coefficient pairs above the real axis."""
    for b in range(3, isqrt(4 * (stop - 1) // 3) + 1, 3):
        radius = isqrt(4 * (stop - 1) - 3 * b * b)
        lower = (b - radius + 1) // 2
        upper = (b + radius) // 2
        for a in range(lower + (2 - lower) % 3, upper + 1, 3):
            norm = a * a - a * b + b * b
            if norm < start or norm % 12 != 1 or norm in primes or gcd(a, b) != 1:
                continue
            coarse = coarse_bin(a, b, norm)
            if coarse in coarse_bins:
                yield coarse, a, b


def matched_sample(start: int, stop: int, rng: Random) -> list[tuple[Word, Word]]:
    primes = {p for p in primerange(start, stop) if p % 12 == 1}
    prime_bins = defaultdict(list)
    control_bins = defaultdict(list)
    coarse_bins = set()
    for p in sorted(primes):
        alpha = eisenstein_prime(p)
        if alpha.b < 0:
            alpha = alpha.conj()
        coarse = coarse_bin(alpha.a, alpha.b, p)
        observation = word(alpha.a, alpha.b, coarse[1])
        prime_bins[coarse, observation.first, observation.depth].append(observation)
        coarse_bins.add(coarse)
    for coarse, a, b in composite_pairs(start, stop, primes, coarse_bins):
        observation = word(a, b, coarse[1])
        key = coarse, observation.first, observation.depth
        if key in prime_bins:
            control_bins[key].append(observation)
    pairs = []
    for key, prime_bin in prime_bins.items():
        control_bin = control_bins[key]
        rng.shuffle(prime_bin)
        rng.shuffle(control_bin)
        pairs.extend(zip(prime_bin, control_bin))
    print(f"{start} <= norm < {stop}: matched {len(pairs)} of {len(primes)} primes")
    return pairs


def features(fold):
    a, b, c, d = fold
    mod_two = tuple(x % 2 for x in fold)
    # The Fourier label is invariant under simultaneous sign.
    col_four = min((a, c), (-a % 4, -c % 4))
    full_four = min(fold, tuple(-x % 4 for x in fold))
    return (a % 2, c % 2), mod_two, col_four, full_four


def count_models(training):
    baseline_counts = defaultdict(Counter)
    fold_counts = [defaultdict(Counter) for _ in range(4)]
    for observation, k in training:
        key = observation.baseline_key
        baseline_counts[key][observation.phase] += 1
        for counts, feature in zip(fold_counts, features(observation.folds[k - 1])):
            counts[key, feature][observation.phase] += 1
    return baseline_counts, fold_counts


def gains(training, testing):
    baseline_counts, fold_counts = count_models(training)
    gains_by_model = [0.0] * 4
    for observation, k in testing:
        key = observation.baseline_key
        phase = observation.phase
        base_counts = baseline_counts[key]
        base_prob = (base_counts[phase] + 4) / (base_counts.total() + 12)
        for i, feature in enumerate(features(observation.folds[k - 1])):
            counts = fold_counts[i][key, feature]
            prob = (counts[phase] + PRIOR_WEIGHT * base_prob) / (counts.total() + PRIOR_WEIGHT)
            gains_by_model[i] += log2(prob / base_prob)
    return [gain / len(testing) for gain in gains_by_model]


def exclusion_gain(training, testing):
    baseline_counts = defaultdict(Counter)
    for observation, _ in training:
        baseline_counts[observation.baseline_key][observation.phase] += 1
    gain = 0.0
    for observation, k in testing:
        assert k == observation.depth - 1
        a, _, c, _ = observation.folds[k - 1]
        excluded = PHASE_BY_PARITY[a % 2, c % 2]
        assert excluded != observation.phase
        counts = baseline_counts[observation.baseline_key]
        remaining_prob = (counts.total() - counts[excluded] + 8) / (counts.total() + 12)
        gain -= log2(remaining_prob)
    return gain / len(testing)


def at_position(pairs, position):
    selected = [], []
    for prime, control in pairs:
        k = position(prime.depth)
        if 0 < k < prime.depth:
            selected[0].append((prime, k))
            selected[1].append((control, k))
    return selected


def compare(training, testing, positions):
    print("position    pairs   prime(col2,fold2,col4,fold4)       composite(col2,fold2,col4,fold4)")
    for name, position in positions:
        train = at_position(training, position)
        test = at_position(testing, position)
        by_cohort = [gains(tr, te) for tr, te in zip(train, test)]
        print(f"{name:>8} {len(test[0]):8}  " +
              "    ".join(" ".join(f"{score:+.4f}" for score in cohort) for cohort in by_cohort))
    penultimate = lambda depth: depth - 1
    by_cohort = [exclusion_gain(tr, te)
                 for tr, te in zip(at_position(training, penultimate), at_position(testing, penultimate))]
    print(f"Last-digit exclusion rule: prime {by_cohort[0]:+.4f}, composite {by_cohort[1]:+.4f} bits")


def main():
    rng = Random(61)
    training = matched_sample(7, 200_000, rng)
    testing = matched_sample(200_000, 1_000_000, rng)
    positions = [(f"k={k}", lambda depth, k=k: k) for k in (2, 3, 4, 5, 6)]
    positions += [(f"last-{r}", lambda depth, r=r: depth - r) for r in (1, 2, 3)]
    compare(training, testing, positions)


if __name__ == "__main__":
    main()
