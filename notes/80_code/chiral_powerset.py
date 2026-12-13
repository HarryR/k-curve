"""Exact reflection tests on the signed CM powerset in the Eisenstein frame."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Eis, Frame, W
from draft.eisenstein import ONE, TAU, ZERO


def powerset_sums(entries, identity, add):
    sums = [identity]
    for entry in entries:
        sums += [add(old, entry) for old in sums]
    return Counter(sums)


def slope(curve, point):
    a, c = Frame.from_xy(curve, point).slope
    if not a.norm() or not c.norm():
        raise ValueError("the angular observable requires a finite nonzero slope")
    return a * c.conj(), c.norm()


@dataclass(frozen=True)
class SixthPhase:
    """a + b omega of unit norm. Its b coefficient is the signed twist."""
    a: Fraction
    b: Fraction


def relative_phase(first, second):
    """Relative sixth harmonic. Positive real denominators cancel."""
    h = second * first.conj()
    num, den = h ** 6, h.norm() ** 3
    return SixthPhase(Fraction(num.a, den), Fraction(num.b, den))


@dataclass(frozen=True)
class ShellFingerprint:
    cubic_fold: SixthPhase
    doubling: SixthPhase


def fingerprint(curve, point):
    """Two independent phases for the three distinguished nonzero shells."""
    if point is None:
        raise ValueError("the identity has no affine slope")
    first = slope(curve, point)[0]
    folded = slope(curve, curve.tau(point))[0]
    doubled = slope(curve, curve.add(point, point))[0]
    return ShellFingerprint(relative_phase(first, folded), relative_phase(first, doubled))


def has_mirror(cloud):
    """Reflection symmetry of a nonempty centered weighted Eisenstein cloud."""
    anchor = next(z for z in cloud if z.norm())
    reflected = anchor.conj()
    scaled = {reflected * z: m for z, m in cloud.items()}
    for image, m in cloud.items():
        if image.norm() == anchor.norm() and m == cloud[anchor]:
            if all(scaled.get(image * z.conj()) == weight for z, weight in cloud.items()):
                return True
    return False


def check(curve):
    def rotate(q):
        x, y = curve.phi(q)
        return x, -y % curve.p

    points = curve.all_points()
    slopes = {q: slope(curve, q) for q in points}
    units = [(-W) ** j for j in range(6)]
    coeffs = powerset_sums(units, ZERO, Eis.__add__)
    expected = Counter({ZERO: 10})
    for base, weight in [(ONE, 6), (TAU, 2), (2 * ONE, 1)]:
        expected.update({u * base: weight for u in units})
    assert coeffs == expected and has_mirror(coeffs)

    seen = set()
    fingerprints = set()
    counts = Counter()
    for q in points:
        if q in seen:
            continue
        orbit = [q]
        for _ in range(5):
            orbit.append(rotate(orbit[-1]))
        seen.update(orbit)
        assert len(set(orbit)) == 6
        for a, b in zip(orbit, orbit[1:] + orbit[:1]):
            za, da = slopes[a]
            zb, db = slopes[b]
            assert zb * da == -W * za * db

        sums = powerset_sums(orbit, None, curve.add)
        assert sums.pop(None) == 10
        shell_points = [q, curve.tau(q), curve.add(q, q)]
        assert shell_points[1] == curve.add(q, curve.mul(-1, curve.phi(q)))
        for start, m in zip(shell_points, (6, 2, 1)):
            current = start
            for _ in units:
                assert sums[current] == m
                current = rotate(current)
        dirs = [slopes[s][0] for s in shell_points]
        twists = [relative_phase(a, b).b for a, b in combinations(dirs, 2)]
        assert [-x for x in twists] == [
            relative_phase(a.conj(), b.conj()).b for a, b in combinations(dirs, 2)]
        result = fingerprint(curve, q)
        fingerprints.add(result)
        assert (result.cubic_fold.b, result.doubling.b) == tuple(twists[:2])
        assert result == fingerprint(curve, orbit[3])
        # Full relative phases compose. Compare phase numerators up to
        # positive scale after two cubic folds, using tau^2 = -3 omega.
        first, folded, _ = dirs
        twice = slopes[curve.tau(shell_points[1])][0]
        triple = slopes[curve.mul(3, q)][0]
        chain = ((folded * first.conj()) * (twice * folded.conj())) ** 6
        direct = (triple * first.conj()) ** 6
        ratio = chain * direct.conj()
        assert ratio.b == 0 and ratio.a > 0
        counts['P,2P'] += bool(twists[1])
        counts['three labeled shells'] += any(twists)

        # Preserve exact slopes in a single global positive scale.
        denom = lcm(*(slopes[s][1] for s in sums))
        cloud = Counter()
        for s, m in sums.items():
            z, d = slopes[s]
            cloud[z * (denom // d)] += m
        counts['multiplicities only'] += not has_mirror(cloud)
        counts['distinct slopes only'] += not has_mirror(dict.fromkeys(cloud, 1))
        counts['orbits'] += 1
    assert 6 * counts['orbits'] == curve.order - 1
    counts['distinct fingerprints'] = len(fingerprints)
    return counts


if __name__ == "__main__":
    for prime in (79, 127, 1051):
        curve = Curve.toy(prime, 3)
        print(f"p={prime} #E={curve.order}", dict(check(curve)))
