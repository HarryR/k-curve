"""Note 55: aligned addition on the CM-orbit trace quotient -- the consumer for the
nontrivial Fourier modes A_1, A_2 (note 34's Pi_j), resolving the notes 37/38 alignment
gap. New API: CMTrace.modes / CMTrace.trace_of_sum.

With sigma(t)=t^{p^{k/3}} and the unnormalized modes A_j(t)=sum_r eta^{-jr} sigma^r(t)
(A_0 = S, the XTR trace), finite-Fourier inversion gives

    3 S(tu) = S(t)S(u) + A_1(t)A_2(u) + A_2(t)A_1(u)

(all cross terms vanish by character orthogonality except the three with the SAME
conjugate index). With t=e(P,Q), u=e(R,Q) and e(P+R,Q)=tu, this computes S(P+R) from the
ORIENTED modes of P and R -- no new pairing. It is the binary-addition counterpart of
trace_ladder (powering): the ladder needs only S, addition needs the relative alignment
that the nontrivial modes carry. Orientation is never recovered FROM the trace.

Run:  python3 notes/55_code/aligned_trace.py
"""
import sys
from functools import cache
from pathlib import Path
from statistics import median
from time import perf_counter

from sympy import divisors

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Frame                               # noqa: E402
from draft.cmtrace import CMTrace                            # noqa: E402
from draft.eis_canon import IDENTITY_FOLD, fold_step          # noqa: E402
from draft.extension import Fq, Fqe, FqPoint                 # noqa: E402
from draft.subfield import FixedSubfield                   # noqa: E402
from draft.symplectic import TorsionNavigator                # noqa: E402
from partial_phase import cone_residuals, orbit_abscissae      # noqa: E402


def check_subfield_models(ambient: Fq) -> None:
    """Exercise the conversion for all subfield degrees of the test model."""
    degrees = [int(degree) for degree in divisors(ambient.n)]
    for degree in degrees:
        model = FixedSubfield(ambient, degree, (ambient.one(),))
        value = model.field([1] * degree)
        assert model.restrict(model.expand(value)) == value
        assert model.expand(value * value) == model.expand(value) ** 2
    print(f"Fixed-field coordinate models checked at degrees {degrees}")


def fold_state(left: tuple[Fqe, Fqe, Fqe], right: tuple[Fqe, Fqe, Fqe],
               wrap: Fqe, inv3: Fqe) -> tuple[Fqe, Fqe, Fqe]:
    s, b, c = left
    t, d, e = right
    return (inv3 * (s * t + wrap * (b * e + c * d)),
            inv3 * (s * d + b * t + wrap * c * e),
            inv3 * (s * e + b * d + c * t))


def check_native_xtr(cm: CMTrace, trace: Fqe) -> None:
    """Verify the public trace object and time the same ladder in both models."""
    compact = cm.to_native_trace(trace)
    model = cm._fixed_subfield()
    assert tuple(map(model.expand, cm.orbit_cubic(compact))) == cm.orbit_cubic(trace)
    for scalar in range(cm.ell):
        assert (compact ** scalar).to_ambient() == cm.trace_ladder(trace, scalar)

    def ladder_time(value: Fqe) -> float:
        start = perf_counter()
        for _ in range(64):
            for scalar in range(cm.ell):
                cm._trace_power(value, scalar)
        return perf_counter() - start

    native_times, ambient_times = [], []
    for _ in range(5):
        native_times.append(ladder_time(compact.value))
        ambient_times.append(ladder_time(trace))
    print(f"Existing XTR ladder, {64 * cm.ell} calls per repeat, median ms: "
          f"native {1000 * median(native_times):.2f}, ambient {1000 * median(ambient_times):.2f}")


def check_shared_anchor(
    cm: CMTrace, phase: Fqe, modes: dict[FqPoint, tuple[Fqe, Fqe, Fqe]], traces: dict[FqPoint, Fqe],
) -> None:
    """Build a shared chart from labelled trace relations and fold it on held-out sums."""
    EC = cm.EC
    model = cm._fixed_subfield(next(iter(traces.values())))
    F, restrict, expand = model.field, model.restrict, model.expand
    phase = restrict(phase)
    three, inv3 = F.embed(3), F.embed(pow(3, -1, F.p))
    phase_inverse = phase ** 2
    interpolate = (phase - phase_inverse).inv()
    points = list(modes)
    small_traces = {point: restrict(value) for point, value in traces.items()}

    # Use one calibrated anchor. Each other input is given just its own
    # trace and two labelled relations with that anchor.
    anchor = points[0]
    _, gamma, a2_anchor = modes[anchor]
    s_anchor = small_traces[anchor]
    full_wrap = gamma ** 3
    wrap = restrict(full_wrap)
    anchor_product = s_anchor ** 2 - three * s_anchor ** cm.q
    assert expand(anchor_product) == gamma * a2_anchor
    inv_anchor_product, inv_wrap = anchor_product.inv(), wrap.inv()

    compact = {}
    for point in points:
        s = small_traces[point]
        d0 = three * small_traces[EC.add(anchor, point)] - s_anchor * s
        d1 = three * small_traces[EC.add(anchor, cm.psi(point))] - s_anchor * s
        b = (d1 - phase_inverse * d0) * interpolate
        compact[point] = s, b * inv_anchor_product

    # On this fixture all nonidentity first modes are nonzero, so
    # A1*A2 from the trace supplies the third coordinate when needed.
    normalized = {None: (three, F.zero(), F.zero())}
    for point, (s, b) in compact.items():
        c = (s ** 2 - three * s ** cm.q) * inv_wrap * b.inv()
        normalized[point] = s, b, c
        assert (expand(s), gamma * expand(b), gamma ** 2 * expand(c)) == modes[point]

    # Check all pairs, tracking separately the pairs without an anchor
    # input. The reference triple outputs use no supplied triple traces.
    uncalibrated_pairs = triple_checks = 0
    for P in points:
        s, b, c = normalized[P]
        assert (s, phase * b, phase_inverse * c) == normalized[cm.psi(P)]
        for Q in points:
            pair = EC.add(P, Q)
            pair_value = fold_state(normalized[P], normalized[Q], wrap, inv3)
            assert pair_value == normalized[pair]
            uncalibrated_pairs += P != anchor and Q != anchor
            for R in points:
                assert fold_state(pair_value, normalized[R], wrap, inv3) == normalized[EC.add(pair, R)]
                triple_checks += 1
    print(f"Shared anchor: {len(compact)} two-coordinate seeds, "
          f"{uncalibrated_pairs} non-anchor pair folds and {triple_checks} triple folds "
          f"in F_{F.p}^{F.n}")

    def benchmark_fold(left: tuple[Fqe, Fqe, Fqe], right: tuple[Fqe, Fqe, Fqe],
                       constant: Fqe, inverse: Fqe) -> tuple[tuple[Fqe, Fqe, Fqe], float]:
        start = perf_counter()
        for _ in range(1024):
            left = fold_state(left, right, constant, inverse)
        return left, perf_counter() - start

    native_times, ambient_times, direct_times = [], [], []
    left, right = (normalized[point] for point in points[:2])
    full_left, full_right = (tuple(map(expand, state)) for state in (left, right))
    direct_left, direct_right = (cm.pairing_from_modes(modes[point]) for point in points[:2])
    for _ in range(5):
        small_result, small_time = benchmark_fold(left, right, wrap, inv3)
        full_result, full_time = benchmark_fold(full_left, full_right, full_wrap, cm._inv3)
        start = perf_counter()
        pairing = direct_left
        for _ in range(1024):
            pairing = pairing * direct_right
        direct_trace = pairing + pairing ** cm._e1 + pairing ** cm._e2
        direct_times.append(perf_counter() - start)
        assert tuple(map(expand, small_result)) == full_result
        assert full_result[0] == direct_trace
        native_times.append(small_time)
        ambient_times.append(full_time)
    print("Median over five 1024-step chains, excluding setup, in ms: "
          f"native {1000 * median(native_times):.2f}, ambient {1000 * median(ambient_times):.2f}, "
          f"pairing multiplication plus one trace {1000 * median(direct_times):.2f}")
    check_native_xtr(cm, traces[anchor])


def check_relation_triangle(curve: Curve, cm: CMTrace) -> None:
    """Check the compressed cubic of relative alignments and its CF phase."""
    F, EC = cm.F, cm.EC
    three = F.embed(3)
    points = [EC.embed(point) for point in curve.all_points()]
    modes = {point: cm.modes(point) for point in points}
    traces = {point: value[0] for point, value in modes.items()}
    traces[None] = three

    def frame_abscissa(point: FqPoint) -> Fqe:
        frame = Frame.from_xy(curve, EC.to_base(point))
        assert frame.s is not None
        return F.embed(curve.ev(frame.s * frame.fold()[0]))

    abscissae = {point: frame_abscissa(point) for point in points}
    first = points[0]
    geometric_phase = abscissae[cm.psi(first)] * abscissae[first].inv()
    line = Frame.line_frame(curve, cm.ell, 1)
    eigenvalue = line.line_eigenvalue()
    if geometric_phase != F.embed(curve.beta):
        eigenvalue = eigenvalue ** 2 % cm.ell
    frobenius_exponent = next(i for i in (1, 2) if pow(cm._e1, i, cm.ell) == eigenvalue)
    phase = cm._eta ** frobenius_exponent
    exponent = next(i for i in (1, 2) if geometric_phase ** i == phase)

    counts = {1: 0, 2: 0}
    for P in points:
        for Q in points:
            s, t = traces[P], traces[Q]
            R = EC.add(P, Q)
            u0 = three * traces[R] - s * t
            product = (s * s - three * s ** cm.q) * (t * t - three * t ** cm.q)
            b_plus = modes[P][2] * modes[Q][1]
            b_minus = modes[P][1] * modes[Q][2]
            constant = u0 ** 3 - three * product * u0
            assert product == b_plus * b_minus
            assert constant == b_plus ** 3 + b_minus ** 3

            values = []
            rotated = Q
            for i in range(3):
                value = three * traces[EC.add(P, rotated)] - s * t
                assert value == b_plus * phase ** i + b_minus * phase ** (-i)
                assert value ** 3 - three * product * value == constant
                ratio = abscissae[rotated] * abscissae[Q].inv()
                assert ratio ** exponent == phase ** i
                values.append(value)
                rotated = cm.psi(rotated)
            a, b, c = values
            assert (a + b + c).is_zero()
            assert a * b + a * c + b * c == -three * product
            assert a * b * c == constant
            assert (len(set(values)) == 2) == (s == t)
            assert P is not None and Q is not None
            assert (s == t) == (P[1] == Q[1])
            counts[values.count(u0)] += 1
    print(f"Relation triangle on F_{curve.p}: {counts[1]} unique observed alignments, "
          f"{counts[2]} double alignments, all {sum(counts.values())} cubics checked")
    check_shared_anchor(cm, phase, modes, traces)


def check_prefix_calibration() -> None:
    """Use a first-digit label to select the phase of a native anchor observation."""
    curve = Curve.toy(103, 5)
    nav = TorsionNavigator(curve)
    cm = CMTrace(nav)
    EC = cm.EC
    anchor = nav.G
    anchor_trace, gamma, second_mode = cm.modes(anchor)
    model = cm._fixed_subfield(anchor_trace)
    K, restrict, expand = model.field, model.restrict, model.expand

    @cache
    def trace(point: FqPoint) -> Fqe:
        return restrict(cm.trace(point))

    three, inv3 = K.embed(3), K.embed(pow(3, -1, K.p))
    eigenvalue = Frame.line_frame(curve, cm.ell, 1).line_eigenvalue()
    exponent = next(i for i in (1, 2) if pow(cm._e1, i, cm.ell) == eigenvalue)
    phase = restrict(cm._eta) ** exponent
    wrap = restrict(gamma ** 3)
    inverse_product = restrict(gamma * second_mode).inv()
    calibrated = {}
    for x, y in curve.all_points():
        word = Frame.from_xy(curve, (x, y)).address()
        if x == 0 or y == 0 or len(word) < 2:
            continue
        orbit = orbit_abscissae(curve, x)
        first_fold = fold_step(IDENTITY_FOLD, word[0])
        ordinate = curve.lift(y)
        residuals = cone_residuals(first_fold, [curve.lift(a) for a in orbit], ordinate)
        labels = [i for i, norm in enumerate(residuals) if norm <= 3 * ordinate.norm()]
        if len(labels) != 1:
            continue
        label = labels[0]
        assert orbit[label] == x
        if label == 0:
            continue  # This observation duplicates the reference edge.
        reference = EC.embed((orbit[0], y))
        point = EC.embed((x, y))
        s = trace(reference)
        offset = restrict(anchor_trace) * s
        u0 = three * trace(EC.add(anchor, reference)) - offset
        ui = three * trace(EC.add(anchor, point)) - offset
        step = phase ** label
        b = (ui - step.inv() * u0) * (step - step.inv()).inv() * inverse_product * step
        c = (s * s - three * s ** cm.q) * (wrap * b).inv()
        assert (expand(s), gamma * expand(b), gamma ** 2 * expand(c)) == cm.modes(point)
        calibrated[point] = s, b, c
        if len(calibrated) == 4:
            break
    assert len(calibrated) == 4
    for P, left in calibrated.items():
        for Q, right in calibrated.items():
            assert fold_state(left, right, wrap, inv3)[0] == trace(EC.add(P, Q))
    typed = {point: cm.native_modes(point) for point in calibrated}
    for P, left in typed.items():
        for Q, right in typed.items():
            assert (left * right).trace.value == trace(EC.add(P, Q))
    print(f"Prefix-to-native calibration over F_{curve.p}: {len(calibrated)} first-digit "
          f"nonreference labels, {len(calibrated)**2} pair traces checked")


def check_worked_example(cm: CMTrace, zeta: Fqe) -> None:
    """Follow one small relation through the two source lines and the target."""
    nav, EC = cm.nav, cm.EC
    G, Q, n = nav.G, cm.Q, cm.ell
    P = EC.mul(2, G)
    assert Q is not None and EC.frobenius(Q) == EC.mul(cm.p, Q)
    assert nav.weil(P, Q) == nav.weil(G, EC.mul(2, Q)) == zeta**2
    assert nav.weil(P, EC.mul(3, Q)) == zeta**6
    assert cm.psi(G) == EC.mul(3, G) and cm.psi(Q) == EC.mul(9, Q)
    assert nav.weil(cm.psi(G), Q) == zeta**3
    assert nav.weil(G, cm.psi(Q)) == zeta**9
    assert nav.weil(cm.psi(G), cm.psi(Q)) == zeta
    assert nav.weil(G, G) == nav.weil(Q, Q) == cm.F.one()

    t, u = cm.native_modes(G), cm.native_modes(P)
    assert t.trace**2 == u.trace == cm.native_trace(EC.mul(5, G))
    assert u.trace.pairing_orbit() == {zeta**i for i in (2, 5, 6)}
    assert (t * u).to_pairing() == nav.weil(EC.add(G, P), Q) == zeta**3
    step = cm._e1 % n
    for a, expected_count in ((2, 3), (1, 2)):
        exponents = [(1 + a * pow(step, i, n)) % n for i in range(3)]
        values = [cm.native_modes_from_pairing(zeta**j).trace for j in exponents]
        assert len(set(values)) == expected_count
        print(f"Worked example: t * sigma^i(t^{a}) has exponents {exponents}, "
              f"{expected_count} distinct traces")


def check_recursive_six_fold(cm: CMTrace, values: list[Fqe]) -> None:
    """Check a cubic FFT followed by a parity FFT and the resulting product."""
    ambient, eta = cm.F, cm._eta
    # On L, tau generates the degree-six action. Its cube is inversion on G_T.
    q = cm.q
    inversion = q**3
    cubic = cm._fixed_subfield()
    alpha = cubic.field([0, 1])
    delta = cubic.expand(alpha - alpha**q)
    assert not delta.is_zero() and delta**inversion == -delta
    generator = cm._mode_basis().generator
    gamma = generator + generator**inversion
    if gamma.is_zero():
        gamma = generator * delta
    assert gamma**cm._e1 == eta * gamma and gamma**inversion == gamma

    model = FixedSubfield(ambient, cm.k // 6)
    D, E = model.restrict(gamma**3), model.restrict(delta**2)
    labels = [(j, parity) for j in range(3) for parity in range(2)]
    basis = {(j, parity): gamma**j * delta**parity for j, parity in labels}
    inverse = {label: value.inv() for label, value in basis.items()}
    inv6 = ambient.embed(pow(6, -1, cm.p))
    zeta = -(eta**2)
    states = {}
    for value in values:
        assert value**inversion == value.inv()
        cubic_modes = cm.modes_from_pairing(value)
        state = {}
        for j, parity in labels:
            mode = cubic_modes[j]
            signed = mode**inversion
            split = inv6 * (mode + (signed if parity == 0 else -signed))
            index = next(a for a in range(6) if a % 3 == j and a % 2 == parity)
            direct = inv6 * sum((zeta**((-index * r) % 6) * value**(q**r)
                                 for r in range(6)), ambient.zero())
            assert split == direct
            state[j, parity] = model.restrict(split * inverse[j, parity])
        assert sum((model.expand(state[key]) * basis[key] for key in labels), ambient.zero()) == value
        assert model.expand(state[0, 0]) + delta * model.expand(state[0, 1]) == cm._inv3 * cubic_modes[0]
        if value != ambient.one():
            assert not state[0, 1].is_zero()
        states[value] = state

    for left, a in states.items():
        for right, b in states.items():
            product = dict.fromkeys(labels, model.field.zero())
            for j, parity in labels:
                for i, other_parity in labels:
                    weight, sign = j + i, parity + other_parity
                    factor = a[j, parity] * b[i, other_parity]
                    if weight >= 3:
                        factor = factor * D
                    if sign >= 2:
                        factor = factor * E
                    label = weight % 3, sign % 2
                    product[label] = product[label] + factor
            assert product == states[left * right]
    print("Recursive cubic/parity FFT agrees with direct six-way FFT, inversion, and target products")


def main() -> None:
    E = Curve.toy(7, 3)                                      # #E = ell = 13, k = 12
    nav = TorsionNavigator(E)
    cm = CMTrace(nav)
    F, ell, e1, e2 = cm.F, cm.ell, cm._e1, cm._e2
    check_subfield_models(F)
    g1, Q = nav.G, cm.Q

    # (1) the identity directly on the order-ell target mu_ell = {zeta^a} (all 169 pairs)
    zeta = nav.weil(g1, Q)
    mu = [zeta ** a for a in range(ell)]

    def modes_of(t):
        orb = [t, t ** e1, t ** e2]
        return tuple(sum((cm._eta ** ((-j * r) % 3) * orb[r] for r in range(3)), F.zero())
                     for j in range(3))

    pairs = 0
    for t in mu:
        for u in mu:
            tu = t * u
            Stu = tu + tu ** e1 + tu ** e2
            At, Au = modes_of(t), modes_of(u)
            assert Stu == cm._inv3 * (At[0] * Au[0] + At[1] * Au[2] + At[2] * Au[1])
            pairs += 1

    # (2) the shipped API: trace_of_sum(modes(P), modes(R)) == trace(P+R), no new pairing
    checks = 0
    for a in range(1, ell):
        for b in range(1, ell):
            P, R = nav.EC.mul(a, g1), nav.EC.mul(b, g1)
            assert cm.trace_of_sum(cm.modes(P), cm.modes(R)) == cm.trace(nav.EC.add(P, R))
            checks += 1

    # (3) A_0 is the trace; and rotating BOTH inputs by psi leaves S(P+R) fixed,
    # rotating ONE changes it (the alignment is relative).
    assert cm.modes(g1)[0] == cm.trace(g1)
    P, R = g1, nav.EC.mul(2, g1)
    base = cm.trace_of_sum(cm.modes(P), cm.modes(R))
    assert cm.trace_of_sum(cm.modes(cm.psi(P)), cm.modes(cm.psi(R))) == base      # both: fixed
    assert cm.trace_of_sum(cm.modes(cm.psi(P)), cm.modes(R)) != base              # one: changes

    print(f"aligned-product identity verified on all {pairs} target pairs")
    print(f"CMTrace.trace_of_sum == trace(P+R) on {checks} point pairs (no new pairing)")
    print("both-rotate fixed, one-rotate changes: alignment is relative; orientation not "
          "recoverable from the trace")
    check_worked_example(cm, zeta)
    check_recursive_six_fold(cm, mu)
    check_relation_triangle(E, cm)
    check_prefix_calibration()


if __name__ == "__main__":
    main()
