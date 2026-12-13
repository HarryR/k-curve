"""Measure phase memory and check exact folds on draft's canonical CF tree.

Use --point-example to trace one Frame, --large-curves for the scaling
checks, --canonical-gaps for the masked-address checks, --point-relationships
for the relationship experiments, or --coupled-construction for the direct
digit solver. The full experiment also estimates the real-slice spectrum
and measures phase memory.
"""

from argparse import ArgumentParser
from cmath import exp
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from math import gcd, isqrt, pi, sqrt
from pathlib import Path
from random import Random
from statistics import median
import sys
from time import perf_counter

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import csr_matrix, kron, spmatrix
from scipy.sparse.linalg import eigs
from sympy import Expr, Poly, Symbol

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "61_code"))

from partial_fold_phase import ANGLE_BINS, PHASE_BY_PARITY, Word, matched_sample
from draft import Curve, Eis, Frame
from draft.base import Point
from draft.eis_canon import IDENTITY_FOLD, Fold, address, child_ok, fold_step, is_canonical
from draft.eisenstein import UNITS_NEG_W
from draft.family import SEEDS, STANDARD

ROOTS = tuple(exp(2j * pi * j / 3) for j in range(3))
LAGS = (1, 2, 3, 4, 5)
MAX_LAST_DIGIT_RADIUS_SQUARED = 16
# The affine maps j -> shift + sign*j on the three phase labels.
DIGIT_ACTIONS = ((2, -1), (1, 1))


def phase_mode(a: int, c: int) -> complex:
    """Read the cube root of unity for a primitive integer column modulo two."""
    return ROOTS[PHASE_BY_PARITY[a % 2, c % 2]]


def real_prefix_folds(digits: Sequence[Eis]) -> Iterator[tuple[Eis, Fold]]:
    """Replay a real word with the same exact step used by Frame.fold()."""
    fold = IDENTITY_FOLD
    for digit in digits:
        if digit.b != 0:
            raise ValueError("the real-slice phase labels require real CF digits")
        fold = fold_step(fold, digit)
        yield digit, fold


def show_point_frame() -> None:
    """Trace the real-slice point example through draft's exact Frame."""
    curve = Curve.toy(2281, 164)
    point = curve.point(8, 26)
    frame = point.frame()
    digits = frame.address()
    scale = frame.s
    assert scale is not None and scale.b == 0

    print(f"Point {point.xy()} over F_{curve.p}, scale {scale.a}")
    print("digit  first column  previous column  mod-2 label  scaled coordinates  on curve")
    for digit, (a, b, c, d) in real_prefix_folds(digits):
        first, previous = (a.a, c.a), (b.a, d.a)
        phase_label = PHASE_BY_PARITY[a.a % 2, c.a % 2]
        coordinates = (curve.ev(scale * a), curve.ev(scale * c))
        print(f"{digit.a:5}  {str(first):12}  {str(previous):15}  {phase_label:11}"
              f"  {str(coordinates):18}  {curve.on_curve(coordinates)}")
    assert frame.xy() == point.xy()


def check_real_branch_rule() -> None:
    """Verify the interval rule against the exact canonical rule off its boundary."""
    for b in range(2, 33):
        for a in range(1, b):
            if gcd(a, b) != 1:
                continue
            frame = Frame.from_vector(None, Eis(a), Eis(b))
            fold = frame.fold()
            a_folded, _, denominator, previous_denominator = fold
            assert a_folded * Eis(b) == denominator * Eis(a) and abs(denominator.a) == b
            for digit in range(-4, 5):
                real_rule = abs(digit * denominator.a + previous_denominator.a) > 2 * b
                assert child_ok(fold, Eis(digit), frame.depth()) == real_rule


def checked_prefix_modes(digits: Sequence[Eis], alpha: Eis) -> list[complex]:
    """Compare the affine phase and angular recursions against the exact fold."""
    shift, sign = 0, 1
    z, previous_z = Eis(1), Eis(0, 1)
    angle_numerator = angle_denominator = Eis(1)
    modes: list[complex] = []
    for digit, (a, _, c, _) in real_prefix_folds(digits):
        step_shift, step_sign = DIGIT_ACTIONS[digit.a % 2]
        shift = (shift + sign * step_shift) % 3
        sign *= step_sign
        mode = phase_mode(a.a, c.a)
        assert ROOTS[shift] == mode
        modes.append(mode)

        # Accumulate conjugate(next_z / z) / (next_z / z) exactly.
        # Its cube gives the sixth angular mode's branch factor.
        next_z = digit * z + previous_z
        assert next_z == Eis(a.a, c.a)
        angle_numerator *= next_z.conj() * z
        angle_denominator *= next_z * z.conj()
        z, previous_z = next_z, z

    assert z in (alpha, -alpha)
    assert angle_numerator * alpha == angle_denominator * alpha.conj()
    return modes


def build_parity_operators(bins: int, cutoff: int) -> tuple[csr_matrix, csr_matrix]:
    """Return the even and odd branch operators on the real remainder grid.

    Entry [i, j] averages the branch Jacobian on the source bin i whose
    image falls in target bin j. Integrating the Jacobian gives the length
    of the overlap with the branch image.
    """
    edges = np.linspace(-0.5, 0.5, bins + 1)
    matrices = np.zeros((2, bins, bins))
    for q in range(-cutoff, cutoff + 1):
        if abs(q) < 2:
            continue
        matrix = matrices[q % 2]
        for i, (left, right) in enumerate(zip(edges[:-1], edges[1:])):
            if q == 2:
                left = max(left, 0)
            elif q == -2:
                right = min(right, 0)
            if left >= right:
                continue
            low, high = 1 / (q + right), 1 / (q + left)
            begin = max(0, int(np.searchsorted(edges, low, side="right")) - 1)
            end = min(bins, int(np.searchsorted(edges, high)))
            for j in range(begin, end):
                overlap = min(high, edges[j + 1]) - max(low, edges[j])
                matrix[i, j] += bins * max(0, overlap)
    # Branch images partition the interval except for the omitted central tail.
    total = matrices.sum(axis=0)
    assert np.max(total.sum(axis=0)) <= 1 + 1e-10
    assert np.isclose(total.sum() / bins, 1 - 2 / (cutoff + 0.5))
    return csr_matrix(matrices[0]), csr_matrix(matrices[1])


def leading_real_eigenvalue(operator: spmatrix) -> float:
    """Find the dominant eigenvalue in magnitude for one finite operator."""
    initial = np.random.default_rng(62).normal(size=operator.shape[0])
    value = complex(eigs(operator, k=1, which="LM", v0=initial, tol=1e-10,
                         return_eigenvectors=False)[0])
    assert abs(value.imag) < 1e-10
    return value.real


def report_grid_spectrum() -> None:
    # Real coordinates for F -> zeta**shift times F or conjugate(F).
    actions: list[NDArray[np.float64]] = []
    for shift, sign in DIGIT_ACTIONS:
        root = ROOTS[shift]
        actions.append(np.array([[root.real, -sign * root.imag],
                                 [root.imag, sign * root.real]]))
    even_phase, odd_phase = actions

    print("bins cutoff     scalar     sign/scalar  standard/scalar")
    for bins, cutoff in ((80, 80), (80, 320), (160, 320), (320, 320), (320, 640)):
        even, odd = build_parity_operators(bins, cutoff)
        scalar_operator = even + odd
        sign_operator = odd - even
        phase_operator = kron(even, even_phase) + kron(odd, odd_phase)
        scalar = leading_real_eigenvalue(scalar_operator)
        sign = leading_real_eigenvalue(sign_operator)
        standard = leading_real_eigenvalue(phase_operator)
        print(f"{bins:4} {cutoff:6}  {scalar:10.6f}  {sign/scalar:12.6f}  {standard/scalar:15.6f}")


def report_rational_control(start: int, stop: int) -> None:
    """Measure terminal phase memory in the bounded-denominator baseline."""
    moments: dict[int, list[complex]] = {lag: [] for lag in LAGS}
    for b in range(start, stop):
        for a in range(-((b - 1) // 2), (b - 1) // 2 + 1):
            if gcd(a, b) != 1:
                continue
            digits = address(Eis(a), Eis(b))
            modes = checked_prefix_modes(digits, Eis(a, b))
            assert modes[-1] == phase_mode(a, b)
            for lag in LAGS:
                if len(modes) > lag:
                    moments[lag].append(modes[-1] * modes[-lag - 1].conjugate())
    print(f"Rational control, {start} <= b < {stop}, |a/b| < 1/2")
    for lag, values in moments.items():
        print(f"lag={lag}  n={len(values):6}  mean={format_complex(complex(np.mean(values)))}")


def matched_moments(observation: Word, lag: int) -> tuple[complex, complex, complex]:
    """Return the residue, its angular moment, and its sector-adjusted moment."""
    residue = ROOTS[observation.phase]
    if lag:
        a, _, c, _ = observation.folds[-lag - 1]
        residue *= phase_mode(a, c).conjugate()
    angle_mode = exp(-6j * observation.angle)
    midpoint = pi * (observation.sector + 0.5) / ANGLE_BINS
    # Remove the angular mode of the common matched sector's midpoint.
    # This is a within-sector angular probe with a fixed reference, not a covariance.
    return residue, residue * angle_mode, residue * (angle_mode - exp(-6j * midpoint))


def format_complex(value: complex) -> str:
    return f"{value.real:+.5f}{value.imag:+.5f}i"


def report_matched_comparison(pairs: Sequence[tuple[Word, Word]]) -> None:
    """Compare terminal moments using Note 61's matched prime/composite pairs."""
    print("lag      n    residue prime / composite        "
          "joint prime / composite          joint delta (SE re/im)   "
          "sector residual delta (SE re/im)")
    for lag in (0, *LAGS):
        # Axes are matched pair, cohort (prime then composite), and moment.
        sample = np.array([[matched_moments(prime, lag), matched_moments(composite, lag)]
                           for prime, composite in pairs if prime.depth > lag])
        means = sample.mean(axis=0)
        delta = sample[:, 0, :] - sample[:, 1, :]
        real_se = delta.real.std(axis=0, ddof=1) / sqrt(len(delta))
        imag_se = delta.imag.std(axis=0, ddof=1) / sqrt(len(delta))
        mean_delta = delta.mean(axis=0)
        residue, joint = (" / ".join(format_complex(complex(value)) for value in means[:, i])
                          for i in (0, 1))
        details = "   ".join(f"{format_complex(complex(mean_delta[i]))} ({real_se[i]:.5f}/{imag_se[i]:.5f})"
                             for i in (1, 2))
        print(f"{lag:3} {len(sample):6}  {residue}   {joint}   {details}")


def sample_base_field_points(curve: Curve, rng: Random, count: int) -> Iterator[tuple[int, int]]:
    """Draw field x-coordinates and keep those with a square right-hand side."""
    assert curve.p % 4 == 3
    for _ in range(count):
        while True:
            x = rng.randrange(curve.p)
            rhs = (x**3 + curve.b) % curve.p
            y = pow(rhs, (curve.p + 1) // 4, curve.p)
            if y * y % curve.p == rhs:
                yield x, y
                break


def mod_two(value: Eis) -> Eis:
    """Use the two coefficients in {0, 1} for an element of R/(2)."""
    return Eis(value.a % 2, value.b % 2)


def fold_mod_two(digits: Sequence[Eis]) -> Fold:
    """Apply draft's fold step with all intermediate entries reduced modulo two."""
    fold = IDENTITY_FOLD
    for digit in digits:
        a, b, c, d = fold_step(fold, mod_two(digit))
        fold = mod_two(a), mod_two(b), mod_two(c), mod_two(d)
    return fold


def report_large_curves() -> None:
    """Check exact point folds at scale and contrast their depths with Frobenius."""
    rng = Random(62)
    points_per_curve = 16
    curves = [(name, Curve.named(name)) for name in ("secp160k1", "secp256k1")]
    curves.extend((name, family.curve(SEEDS[name])) for name, family in STANDARD.items())

    print(f"Large curves: {points_per_curve} sampled points per curve (seed 62)")
    print("curve       field bits  point digits  real point words  Frobenius digits  median round-trip ms")
    for name, curve in curves:
        depths: list[int] = []
        timings: list[float] = []
        real_words = 0
        for x, y in sample_base_field_points(curve, rng, points_per_curve):
            start = perf_counter()
            frame = curve.point(x, y).frame()
            assert frame.xy() == (x, y)
            timings.append((perf_counter() - start) * 1000)

            digits = frame.address()
            depths.append(len(digits))
            real_words += all(digit.b == 0 for digit in digits)
            a, b, c, d = frame.fold()
            assert fold_mod_two(digits) == (mod_two(a), mod_two(b), mod_two(c), mod_two(d))

        frobenius_word = address(Eis(curve.pi.a), Eis(curve.pi.b))
        assert all(digit.b == 0 for digit in frobenius_word)
        depth_range = f"{min(depths)}–{max(depths)}"
        print(f"{name:11} {curve.p.bit_length():10}  {depth_range:>12}  {real_words:16}"
              f"  {len(frobenius_word):17}  {median(timings):20.2f}")

    # The four named examples have p = 3 mod 4. Use a fixed 256-bit
    # prime p = 1 mod 12 to exercise Note 59's active phases at scale.
    curve = Curve.j0(2**255 + 821, 7)
    frobenius = curve.pi
    assert frobenius.norm() == curve.p and curve.p % 12 == 1
    digits = address(Eis(frobenius.a), Eis(frobenius.b))
    a, _, c, _ = fold_mod_two(digits)
    assert a.b == c.b == 0
    phase = PHASE_BY_PARITY[a.a, c.a]
    active = [j for j, unit in enumerate(UNITS_NEG_W)
              if (unit * frobenius).a % 4 in (1, 3) and (unit * frobenius).b % 4 == 0]
    assert active == [phase, phase + 3]
    print(f"Norm-one example: p = 2^255 + 821, Frobenius digits {len(digits)}, active phases {active}")


def report_point_relationships() -> None:
    """Compare operation order and show the limit of reduced frames."""
    curve = Curve.named("secp256k1")
    base = curve.generator().xy()
    p, q = 5, 7
    point_p, point_q = curve.mul(p, base), curve.mul(q, base)

    # U updates the first point by addition, V updates the second.
    summed = curve.add(point_p, point_q)
    u_then_v = summed, curve.add(summed, point_q)
    v_then_u = curve.add(point_p, summed), summed
    u_then_v_scalars, v_then_u_scalars = (p + q, p + 2 * q), (2 * p + q, p + q)
    assert u_then_v == tuple(curve.mul(k, base) for k in u_then_v_scalars)
    assert v_then_u == tuple(curve.mul(k, base) for k in v_then_u_scalars)
    print(f"Point relationships on secp256k1, input scalars p={p}, q={q}")
    print(f"Starting at (P,Q), U then V gives {u_then_v_scalars}, V then U gives {v_then_u_scalars}")

    # Give the reduced state the entire fold, the scale mod two, and the depth.
    # Hold Q fixed and look for an input collision with differing sum residues.
    seen: dict[tuple[Fold, Eis, int], tuple[int, tuple[Eis, Eis]]] = {}
    point = None
    for scalar in range(1, 257):
        point = curve.add(point, base)
        frame = Frame.from_xy(curve, point)
        scale = frame.s
        assert scale is not None
        key = fold_mod_two(frame.address()), mod_two(scale), frame.depth()

        candidate_sum = curve.add(point, point_q)
        summed_frame = Frame.from_xy(curve, candidate_sum)
        x, y = summed_frame.vector
        output = mod_two(x), mod_two(y)
        previous_scalar, previous_output = seen.setdefault(key, (scalar, output))
        if output != previous_output:
            print(f"Same reduced fold, scale and depth {key[2]} for scalars {previous_scalar} and {scalar}")
            print(f"Adding [7]G gives lifted coordinate residues {previous_output} and {output}")
            relation_scalar = (previous_scalar + q) % curve.order
            relation_point = curve.mul(relation_scalar, base)
            previous_point = curve.mul(previous_scalar, base)
            assert curve.add(previous_point, point_q) == relation_point
            assert candidate_sum != relation_point
            print(f"The relation P + Q = [{relation_scalar}]G holds for the first input only")
            return
    raise AssertionError("expected an addition counterexample among the first 256 multiples")


def digit_lift_coefficients(fold: Fold, scale: Eis, suffix_fold: Fold) -> tuple[Eis, Eis, Eis, Eis]:
    """Return the step and constant terms of each exact lifted coordinate."""
    a, b, c, d = fold
    u, _, v, _ = suffix_fold
    return scale * a * u, scale * (a * v + b * u), scale * c * u, scale * (c * v + d * u)


def digit_line(prefix: Frame, fold: Fold, t: Symbol, suffix: Sequence[Eis] = ()) -> tuple[Expr, Expr]:
    """Return the affine field coordinates with value t in one known slot."""
    curve, scale = prefix.curve, prefix.s
    assert curve is not None and scale is not None and curve.ev(scale) != 0
    suffix_fold = IDENTITY_FOLD
    for digit in suffix:
        suffix_fold = fold_step(suffix_fold, digit)
    x_step, x_start, y_step, y_start = digit_lift_coefficients(fold, scale, suffix_fold)
    return curve.ev(x_step) * t + curve.ev(x_start), curve.ev(y_step) * t + curve.ev(y_start)


def matches_digit_slot(prefix: Frame, point: tuple[int, int], digit_value: int | None,
                       suffix: Sequence[Eis]) -> bool:
    """Check the exact scale and visible digits after solving in the field."""
    curve = prefix.curve
    assert curve is not None
    digits = prefix.address()
    child = Frame.from_xy(curve, point)
    child_digits = child.address()
    slot = len(digits)
    if (child.s != prefix.s or len(child_digits) != slot + 1 + len(suffix)
            or child_digits[:slot] != digits or child_digits[slot + 1:] != list(suffix)):
        return False
    if digit_value is not None:
        assert curve.ev(child_digits[slot]) == digit_value % curve.p
    return True


def one_digit_children(prefix: Frame, fold: Fold, suffix: Sequence[Eis] = ()) -> list[tuple[int, int]]:
    """Find curve points completing one digit slot at this scale."""
    curve = prefix.curve
    assert curve is not None
    t = Symbol("t")
    x, y = digit_line(prefix, fold, t, suffix)
    equation = Poly(y**2 - x**3 - curve.b, t, modulus=curve.p)
    if equation.is_zero:
        point = (int(x) % curve.p, int(y) % curve.p)
        return [point] if matches_digit_slot(prefix, point, None, suffix) else []
    children: list[tuple[int, int]] = []
    for root in equation.ground_roots():
        value = int(root)
        point = (int(x.subs(t, value)) % curve.p, int(y.subs(t, value)) % curve.p)
        if matches_digit_slot(prefix, point, value, suffix):
            children.append(point)
    return sorted(children)


@dataclass
class ContinuationCounts:
    height_candidates: int = 0
    canonical_rejections: int = 0
    short_digit_rejections: int = 0
    leaves: int = 0
    line_solves: int = 0
    lattice_digits: int = 0
    lattice_curve_checks: int = 0
    lattice_empty_leaves: int = 0


def digits_in_norm_disk(c: Eis, d: Eis, bound: int) -> Iterator[Eis]:
    """Enumerate q in R with N(q*c + d) <= bound using integer arithmetic."""
    norm = c.norm()
    assert norm > 0
    offset = d * c.conj()
    radius = isqrt(4 * bound * norm // 3)
    # N(q*c + d) = N(norm*q + offset)/norm. Either coordinate of
    # norm*q + offset has square <= 4*N(norm*q + offset)/3.
    def coordinate_range(center: int) -> range:
        first = (-radius - center + norm - 1) // norm
        last = (radius - center) // norm
        return range(first, last + 1)

    for a in coordinate_range(offset.a):
        for b in coordinate_range(offset.b):
            digit = Eis(a, b)
            if (digit * c + d).norm() <= bound:
                yield digit


def last_digit_in_lift_cell(
    prefix: Frame, fold: Fold, suffix: Sequence[Eis], suffix_fold: Fold,
    counts: ContinuationCounts,
) -> list[tuple[int, int]] | None:
    """Check exact digits when the lift bounds give a small disk."""
    curve, scale = prefix.curve, prefix.s
    assert curve is not None and scale is not None
    x_step, x_start, y_step, y_start = digit_lift_coefficients(fold, scale, suffix_fold)
    step, start = max(((x_step, x_start), (y_step, y_start)), key=lambda pair: pair[0].norm())
    bound = curve.p // 3
    # On wider disks leave the work to the degree-at-most-three solver.
    step_norm = step.norm()
    if step_norm == 0 or bound > MAX_LAST_DIGIT_RADIUS_SQUARED * step_norm:
        return None
    points = []
    prior_curve_checks = counts.lattice_curve_checks
    for digit in digits_in_norm_disk(step, start, bound):
        counts.lattice_digits += 1
        x_lift, y_lift = x_step * digit + x_start, y_step * digit + y_start
        if max(x_lift.norm(), y_lift.norm()) > bound:
            continue
        extended = fold
        for index, entry in enumerate((digit, *suffix), start=prefix.depth()):
            if not child_ok(extended, entry, index):
                break
            extended = fold_step(extended, entry)
        else:
            x, y = curve.ev(x_lift), curve.ev(y_lift)
            if (curve.lift(x), curve.lift(y)) == (x_lift, y_lift):
                counts.lattice_curve_checks += 1
                if curve.on_curve((x, y)):
                    points.append((x, y))
    if counts.lattice_curve_checks == prior_curve_checks:
        counts.lattice_empty_leaves += 1
    return points


def bounded_continuations(prefix: Frame, missing: int, counts: ContinuationCounts, *,
                          suffix: Sequence[Eis] = ()) -> list[tuple[int, int]]:
    """Complete a contiguous gap after a nonempty prefix at a known scale."""
    curve, scale = prefix.curve, prefix.s
    assert curve is not None and scale is not None and prefix.depth() > 0 and missing > 0
    # The final y lift lies in the Voronoi cell of pi*R, so its
    # norm is at most p/3. The unscaled denominator is smaller by N(s).
    suffix_fold = IDENTITY_FOLD
    for digit in suffix:
        suffix_fold = fold_step(suffix_fold, digit)
    # At a canonical start the suffix grows the norm by at least
    # 3 per digit and at least 4/9 of its top-left entry's norm.
    nine_times_growth = max(9 * 3**len(suffix), 4 * suffix_fold[0].norm())
    gap_bound = 9 * curve.p // (3 * scale.norm() * nine_times_growth)

    def visit(current: Frame, fold: Fold, remaining: int) -> Iterator[tuple[int, int]]:
        if remaining == 1:
            counts.leaves += 1
            points = last_digit_in_lift_cell(current, fold, suffix, suffix_fold, counts)
            if points is None:
                counts.line_solves += 1
                points = one_digit_children(current, fold, suffix)
            yield from points
            return

        # Every further canonical step at least triples the denominator norm.
        # Reserve that growth before enumerating the next digit.
        _, _, c, d = fold
        next_bound = gap_bound // 3**(remaining - 1)
        for digit in digits_in_norm_disk(c, d, next_bound):
            counts.height_candidates += 1
            if child_ok(fold, digit, current.depth()):
                yield from visit(current.child(digit), fold_step(fold, digit), remaining - 1)
            else:
                counts.canonical_rejections += 1
                if digit.norm() >= 3:
                    counts.short_digit_rejections += 1

    fold = prefix.fold()
    if fold[2].norm() * 3**missing > gap_bound:
        return []
    return sorted(visit(prefix, fold, missing))


def pairs_with_sum(curve: Curve, left: Sequence[tuple[int, int]], right: Sequence[tuple[int, int]],
                   target: Point) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Intersect the left candidates with the translate of the right candidates."""
    right_set = set(right)
    matches = []
    for x, y in left:
        partner = curve.add(target, (x, -y % curve.p))
        if partner in right_set:
            assert partner is not None
            matches.append(((x, y), partner))
    return matches


def construct_coupled_children(
    left: Frame, right: Frame, target: tuple[int, int], *,
    left_suffix: Sequence[Eis] = (), right_suffix: Sequence[Eis] = (),
) -> tuple[int | None, list[tuple[tuple[int, int], tuple[int, int]]]]:
    """Impose the sum as a digit equation before factoring the curve equations."""
    curve = left.curve
    assert curve is not None and right.curve is curve and curve.on_curve(target)
    t, u = Symbol("t"), Symbol("u")
    left_fold, right_fold = left.fold(), right.fold()
    x, y = digit_line(left, left_fold, t, left_suffix)
    right_x, right_y = digit_line(right, right_fold, u, right_suffix)
    tx, ty = target[0], -target[1] % curve.p  # Chords go through -target.

    def through_center(line_x: Expr, line_y: Expr, variable: Symbol) -> bool:
        x0, y0 = line_x.subs(variable, 0), line_y.subs(variable, 0)
        dx, dy = line_x.diff(variable), line_y.diff(variable)
        return int((tx - x0) * dy - (ty - y0) * dx) % curve.p == 0

    if through_center(x, y, t) or through_center(right_x, right_y, u):
        # Projection degenerates if its centre is on either child line.
        return None, pairs_with_sum(curve, one_digit_children(left, left_fold, left_suffix),
                                    one_digit_children(right, right_fold, right_suffix), target)

    chord = (x - tx) * (right_y - ty) - (y - ty) * (right_x - tx)
    constant, denominator = chord.subs(u, 0), chord.diff(u)
    # Collinearity gives u = -constant / denominator. Substitute it
    # into the right curve equation, clearing three denominator factors.
    x_num = right_x.subs(u, 0) * denominator - right_x.diff(u) * constant
    y_num = right_y.subs(u, 0) * denominator - right_y.diff(u) * constant
    left_curve = Poly(y**2 - x**3 - curve.b, t, modulus=curve.p)
    pulled_back = Poly(y_num**2 * denominator - x_num**3 - curve.b * denominator**3,
                       t, modulus=curve.p)
    coupled = left_curve.gcd(pulled_back)
    matches = []
    for root in coupled.ground_roots():
        t_value = int(root)
        divisor = int(denominator.subs(t, t_value)) % curve.p
        if divisor == 0:
            continue
        u_value = -int(constant.subs(t, t_value)) * pow(divisor, -1, curve.p) % curve.p
        p = (int(x.subs(t, t_value)) % curve.p, int(y.subs(t, t_value)) % curve.p)
        q = (int(right_x.subs(u, u_value)) % curve.p, int(right_y.subs(u, u_value)) % curve.p)
        if p == q and curve.add(p, p) != target:
            continue  # At a repeated point the chord must be tangent.
        if matches_digit_slot(left, p, t_value, left_suffix) and matches_digit_slot(right, q, u_value, right_suffix):
            matches.append((p, q))
    return int(coupled.degree()), sorted(matches)


def report_coupled_construction() -> None:
    """Construct endpoints from two fixed prefixes and a supplied sum point."""
    curve = Curve.toy(2281, 164)
    left = Frame(curve, [Eis(5, 2), Eis(-1, 1)], Eis(1))
    right = Frame(curve, [Eis(0, -1)], Eis(0, 1))
    for target, expected in (((368, 1932), [((102, 377), (105, 1097))]), ((368, 349), [])):
        degree, matches = construct_coupled_children(left, right, target)
        assert degree is not None and matches == expected
        assert all(curve.add(p, q) == target for p, q in matches)
        print(f"Coupled construction for sum {target}, gcd degree {degree}, endpoints {matches}")

    p = (102, 377)
    target = curve.add(p, p)
    assert target is not None
    _, matches = construct_coupled_children(left, left, target)
    children = one_digit_children(left, left.fold())
    assert (p, p) in matches and matches == pairs_with_sum(curve, children, children, target)
    # Here the projection centre -target is itself a point on the left digit line.
    target = p[0], -p[1] % curve.p
    degree, matches = construct_coupled_children(left, right, target)
    assert degree is None and matches == pairs_with_sum(curve, children, one_digit_children(right, right.fold()), target)

    p, q = (102, 377), (7, 760)
    left, right = Frame.from_xy(curve, p), Frame.from_xy(curve, q)
    left_word, right_word = left.address(), right.address()
    target = curve.add(p, q)
    assert target is not None and min(len(left_word), len(right_word)) >= 3
    degree, matches = construct_coupled_children(
        Frame(curve, left_word[:1], left.s), Frame(curve, right_word[:2], right.s), target,
        left_suffix=left_word[2:], right_suffix=right_word[3:],
    )
    assert degree is not None and matches == [(p, q)]
    print(f"Coupled construction with two interior gaps, gcd degree {degree}, endpoints {matches}")

    curve = Curve.named("secp256k1")
    base = curve.generator().xy()
    p, q = curve.mul(5, base), curve.mul(7, base)
    target = curve.add(p, q)
    assert p is not None and q is not None and target is not None
    left, right = Frame.from_xy(curve, p).parent(), Frame.from_xy(curve, q).parent()
    degree, matches = construct_coupled_children(left, right, target)
    assert degree is not None and matches == [(p, q)]
    print(f"Coupled construction on secp256k1, gcd degree {degree}, endpoint pairs {len(matches)}")


def report_canonical_gaps() -> None:
    """Compare bounded continuations with a toy scan for several suffix lengths."""
    curve = Curve.toy(2281, 164)
    frames: dict[tuple[int, int], tuple[tuple[Eis, ...], Eis]] = {}
    for point in curve.all_points():
        frame = Frame.from_xy(curve, point)
        digits, scale = frame.address(), frame.s
        assert scale is not None
        frames[point] = tuple(digits), scale
    for missing in (1, 2, 3):
        fixtures = ((102, 377), (105, 1097)) if missing == 1 else ((7, 760), (10, 807))
        for point in fixtures:
            word, scale = frames[point]
            prefix = word[:-missing]
            counts = ContinuationCounts()
            children = bounded_continuations(Frame(curve, list(prefix), scale), missing, counts)
            expected = sorted(candidate for candidate, (digits, candidate_scale) in frames.items()
                              if candidate_scale == scale and len(digits) == len(word)
                              and digits[:-missing] == prefix)
            assert children == expected and point in children
            print(f"Toy terminal gap {missing}, prefix {list(prefix)}, scale {scale}: {counts}")
            print(f"Canonical endpoints: {children}")
    point = (7, 760)
    word, scale = frames[point]
    prefix = Frame(curve, list(word[:1]), scale)
    for missing in (2, 3):
        suffix = word[1 + missing:]
        assert suffix
        counts = ContinuationCounts()
        children = bounded_continuations(prefix, missing, counts, suffix=suffix)
        expected = sorted(candidate for candidate, (digits, candidate_scale) in frames.items()
                          if candidate_scale == scale and len(digits) == len(word)
                          and digits[:1] == word[:1] and digits[1 + missing:] == suffix)
        assert children == expected and point in children
        print(f"Toy interior gap of length {missing}, visible suffix length {len(suffix)}, "
              f"{counts}, endpoints {len(children)}")
    report_gap_positions(frames)
    report_digit_swaps(curve, frames)


def report_gap_positions(frames: dict[tuple[int, int], tuple[tuple[Eis, ...], Eis]]) -> None:
    """Catalogue exact matches for masked addresses."""
    common_cohort = {point for point, (digits, _) in frames.items() if len(digits) >= 5}
    print("Toy mask study: ambiguity by point")
    print("gap  position  scale    points  ambiguous  common cohort  max")
    for missing in range(4):
        positions = ("none",) if missing == 0 else ("first", "middle", "last")
        for position in positions:
            for keep_scale in (True, False):
                groups: dict[tuple[tuple[Eis, ...], tuple[Eis, ...], Eis | None], list[tuple[int, int]]] = {}
                for point, (digits, scale) in frames.items():
                    # Keep the same points at all three positions for each gap length.
                    if missing and len(digits) < missing + 2:
                        continue
                    remaining = len(digits) - missing
                    start = {"none": 0, "first": 0, "middle": remaining // 2, "last": remaining}[position]
                    key = digits[:start], digits[start + missing:], scale if keep_scale else None
                    groups.setdefault(key, []).append(point)

                size = sum(map(len, groups.values()))
                biggest = max(map(len, groups.values()))
                if missing == 0 or (missing == 1 and keep_scale):
                    assert biggest <= 3
                ambiguous = [point for bucket in groups.values() if len(bucket) > 1 for point in bucket]
                common_ambiguity = sum(point in common_cohort for point in ambiguous)
                scale_column = "known" if keep_scale else "hidden"
                print(f"{missing:3}  {position:8}  {scale_column:6}  {size:6}  {len(ambiguous):9}"
                      f"  {common_ambiguity:7}/{len(common_cohort):<5}  {biggest:3}")


def report_digit_swaps(curve: Curve, frames: dict[tuple[int, int], tuple[tuple[Eis, ...], Eis]]) -> None:
    """Count where an adjacent unequal-digit swap acts on exact point frames."""
    print("Adjacent swaps at fixed scale: slot  eligible  canonical  exact lift  on curve")
    for slot in range(max(len(word) for word, _ in frames.values()) - 1):
        eligible = canonical = exact_lifts = 0
        swaps: dict[tuple[int, int], tuple[int, int]] = {}
        for point, (word, scale) in frames.items():
            if slot + 1 >= len(word) or word[slot] == word[slot + 1]:
                continue
            eligible += 1
            left, right = word[slot:slot + 2]
            prefix, suffix = word[:slot], word[slot + 2:]
            swapped_word = (*prefix, right, left, *suffix)
            if not is_canonical(list(swapped_word)):
                continue
            canonical += 1
            x, y = Frame(curve, list(swapped_word), scale).vector
            partner = curve.ev(x), curve.ev(y)
            if (curve.lift(partner[0]), curve.lift(partner[1])) != (x, y):
                continue
            exact_lifts += 1
            if curve.on_curve(partner):
                assert frames[partner] == (swapped_word, scale) and partner != point
                a, b, c, d = Frame(curve, list(prefix), scale).fold()
                u, _, v, _ = Frame(curve, list(suffix), scale).fold()
                delta = scale * (right - left)
                assert x - curve.lift(point[0]) == delta * (a * v - b * u)
                assert y - curve.lift(point[1]) == delta * (c * v - d * u)
                swaps[point] = partner
        assert all(swaps[partner] == point for point, partner in swaps.items())
        print(f"{slot + 1:4}  {eligible:8}  {canonical:9}  {exact_lifts:10}  {len(swaps):8}")
        for point, partner in swaps.items():
            if point < partner:
                print(f"  {point} {frames[point][0]} <-> {partner} {frames[partner][0]}, scale {frames[point][1]}")

    # Construct the toy pair with visible prefix [0], scale -2, and
    # prescribed difference b-a. Folding gives x=-2b and y=-2(ab+1).
    difference = Eis(2, 4)
    a_value = Symbol("a")
    b_value = a_value + curve.ev(difference)
    x, swapped_x = -2 * b_value, -2 * a_value
    y = -2 * (a_value * b_value + 1)
    equation = Poly(y**2 - x**3 - curve.b, a_value, modulus=curve.p)
    shared = equation.gcd(Poly(x**3 - swapped_x**3, a_value, modulus=curve.p))
    constructed = []
    for root in shared.ground_roots():
        point, partner = [(int(horizontal.subs(a_value, root)) % curve.p,
                           int(y.subs(a_value, root)) % curve.p) for horizontal in (x, swapped_x)]
        word, scale = frames[point]
        if (len(word) == 3 and word[0] == Eis(0) and scale == Eis(-2)
                and word[2] - word[1] == difference and frames[partner] == ((word[0], word[2], word[1]), scale)):
            constructed.append((point, partner))
    assert constructed == [((375, 2271), (1910, 2271))]
    print(f"Prescribed digit difference {difference}, gcd degree {shared.degree()}, pair {constructed[0]}")


def report_large_prefix_fixture() -> None:
    """Exercise the same bounded search on two late secp256k1 prefixes."""
    curve = Curve.named("secp256k1")
    base = curve.generator().xy()
    point_p, point_q = curve.mul(5, base), curve.mul(7, base)
    assert point_p is not None and point_q is not None
    missing = 2
    left = Frame.from_xy(curve, point_p).parent().parent()
    right = Frame.from_xy(curve, point_q).parent().parent()
    left_counts, right_counts = ContinuationCounts(), ContinuationCounts()
    left_children = bounded_continuations(left, missing, left_counts)
    right_children = bounded_continuations(right, missing, right_counts)
    assert left_children == [point_p] and right_children == [point_q]
    print(f"secp256k1, two missing digits at prefix depths {left.depth()} and {right.depth()}")
    print(f"Continuation search: {left_counts} and {right_counts}")


def main() -> None:
    parser = ArgumentParser(description="Measure phase memory and check exact canonical CF folds.")
    section = parser.add_mutually_exclusive_group()
    section.add_argument("--point-example", action="store_true",
                         help="trace an exact draft.Frame and exit")
    section.add_argument("--large-curves", action="store_true",
                         help="run the large-curve round-trip, residue, and Frobenius checks and exit")
    section.add_argument("--point-relationships", action="store_true",
                         help="check point relationships and constrained CF continuations and exit")
    section.add_argument("--canonical-gaps", action="store_true",
                         help="check the CF gap solver against toy and large-curve fixtures and exit")
    section.add_argument("--coupled-construction", action="store_true",
                         help="construct coupled digit completions for specified sums and exit")
    args = parser.parse_args()
    if args.point_example:
        show_point_frame()
        return
    if args.large_curves:
        report_large_curves()
        return
    if args.coupled_construction:
        report_coupled_construction()
        return
    if args.canonical_gaps:
        report_canonical_gaps()
        report_large_prefix_fixture()
        return
    if args.point_relationships:
        report_point_relationships()
        report_coupled_construction()
        report_canonical_gaps()
        report_large_prefix_fixture()
        return

    check_real_branch_rule()
    report_grid_spectrum()
    report_rational_control(2, 100)
    report_rational_control(100, 300)
    rng = Random(61)
    for start, stop in ((7, 200_000), (200_000, 1_000_000)):
        pairs = matched_sample(start, stop, rng)
        report_matched_comparison(pairs)
    print()
    report_large_curves()
    print()
    report_point_relationships()
    report_coupled_construction()
    report_canonical_gaps()
    report_large_prefix_fixture()


if __name__ == "__main__":
    main()
