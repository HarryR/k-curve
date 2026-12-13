"""Exploratory checks of CF digits and angular modes against the mod-four phase."""

from collections import Counter, defaultdict
import cmath
from math import pi, sqrt
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from sympy import primerange

from draft import Eis, Frame, eisenstein_prime
from draft.eisenstein import UNITS_NEG_W as UNITS

OMEGA = complex(-0.5, sqrt(3) / 2)
PHASES = tuple(cmath.exp(2j * pi * k / 3) for k in range(3))


def verify_angular_action():
    """Check the sixth harmonic exactly as (alpha/conjugate(alpha))³."""
    checked = 0
    for a, b in ((-7, 3), (7, 12), (1, 0), (0, 1), (-2, 3)):
        for x in range(-9, 10):
            for y in range(10):
                if not x and not y:
                    continue
                source = Frame.from_vector(None, Eis(x), Eis(y))
                target = Frame.from_vector(None, Eis(a * x - b * y), Eis(b * x + (a - b) * y))
                source_pair, target_pair = source.slope, target.slope
                assert all(v.b == 0 for v in (*source_pair, *target_pair))
                alpha = Eis(source_pair[0].a, source_pair[1].a)
                beta = Eis(target_pair[0].a, target_pair[1].a)
                product = alpha * Eis(a, b)
                assert beta**3 * product.conj()**3 == beta.conj()**3 * product**3
                checked += 1
    print(f"{checked} exact CF angular-action checks passed")


def sample(start, stop):
    blocks = defaultdict(list)
    for p in primerange(start, stop):
        if p % 12 != 1:
            continue
        alpha = eisenstein_prime(p)
        if alpha.b < 0:
            alpha = alpha.conj()
        word = Frame.from_vector(None, Eis(alpha.a), Eis(alpha.b)).address()
        assert all(digit.b == 0 for digit in word)
        if len(word) < 2:
            continue
        phases = [j for j, u in enumerate(UNITS)
                  if (u * alpha).a % 4 in (1, 3) and (u * alpha).b % 4 == 0]
        assert len(phases) == 2 and phases[1] == phases[0] + 3
        angle = cmath.phase(alpha.a + alpha.b * OMEGA)
        blocks[word[0].a].append((phases[0], word[1].a % 4, word[-1].a % 4,
                                  cmath.exp(-6j * angle)))
    return [block for block in blocks.values() if len(block) >= 30]


def digit_score(counts, label_counts, digit_counts, size):
    """Pearson statistic within one first-digit block, using fixed margins."""
    return sum(size * count * count / (label_counts[k] * digit_counts[d])
               for (k, d), count in counts.items()) - size


def scores(blocks, rng=None):
    second_score = last_score = 0.0
    angular_sum = 0j
    size = 0
    for block, labels, label_counts, second_counts, last_counts in blocks:
        if rng is not None:
            rng.shuffle(labels)
        second = Counter()
        last = Counter()
        for k, (_, d2, dn, angle) in zip(labels, block):
            second[k, d2] += 1
            last[k, dn] += 1
            angular_sum += PHASES[k] * angle
        size += len(block)
        second_score += digit_score(second, label_counts, second_counts, len(block))
        last_score += digit_score(last, label_counts, last_counts, len(block))
    return second_score, last_score, abs(angular_sum) / size


def run(start, stop):
    sample_blocks = sample(start, stop)
    blocks = [(block, [row[0] for row in block], Counter(row[0] for row in block),
               Counter(row[1] for row in block), Counter(row[2] for row in block))
              for block in sample_blocks]
    observed = scores(blocks)
    rng = Random(60)
    null = [sorted(values) for values in zip(*(scores(blocks, rng) for _ in range(199)))]
    phase_counts = sum((block[2] for block in blocks), Counter())
    print(f"{start} <= p < {stop}: {sum(phase_counts.values())} primes, "
          f"{len(blocks)} first-digit blocks, phase counts {[phase_counts[k] for k in range(3)]}")
    for name, value, distribution in zip(("second digit", "last digit", "angular mode 6"),
                                         observed, null):
        p_value = (1 + sum(q >= value for q in distribution)) / (1 + len(distribution))
        print(f"{name:>14}: observed={value:.6g}, shuffle 95%={distribution[189]:.6g}, "
              f"permutation tail={p_value:.3f}")


if __name__ == "__main__":
    verify_angular_action()
    run(7, 200_000)
    run(200_000, 1_000_000)
