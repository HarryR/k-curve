"""Check sextic alignment collisions and overlapping relations on toy curves."""

import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from sympy import isprime

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import CMTrace, Curve, Eis, Frame, TorsionNavigator, XTRTrace
from draft.eis_canon import IDENTITY_FOLD, fold_step
from draft.eisenstein import UNITS
from draft.extension import Fqe, FqPoint
from draft.symplectic import embedding_degree
from partial_phase import sextic_prefix_mask


PhaseMasks = dict[tuple[int, int], tuple[int, ...]]


def solutions(size: int, masks: PhaseMasks) -> list[tuple[int, ...]]:
    """Find joint labels on a small kernel, fixing the common rotation."""
    choices = [(0,)] + [masks.get((0, j), tuple(range(6))) for j in range(1, size)]
    return [labels for labels in product(*choices)
            if all((labels[j] - labels[i]) % 6 in mask for (i, j), mask in masks.items())]


def quartet_branches(masks: PhaseMasks) -> dict[int, tuple[set[int], set[int], set[int]]]:
    """Project each branch for B onto the possible C–D phase differences."""
    all_phases = tuple(range(6))

    def mask(i: int, j: int) -> tuple[int, ...]:
        return masks.get((i, j), all_phases)

    branches = {}
    for b in mask(0, 1):
        c_labels = set(mask(0, 2)) & {(b + offset) % 6 for offset in mask(1, 2)}
        d_labels = set(mask(0, 3)) & {(b + offset) % 6 for offset in mask(1, 3)}
        differences = {(d - c) % 6 for c, d in product(c_labels, d_labels)}
        branches[b] = c_labels, d_labels, differences & set(mask(2, 3))
    return branches


def relation_masks(vertices: tuple[int, ...], allowed: list[tuple[int, ...]], ell: int) -> PhaseMasks:
    return {(i, j): allowed[vertices[j] * pow(vertices[i], -1, ell) % ell]
            for i, j in combinations(range(len(vertices)), 2)}


def check_prefix_branch(curve: Curve, point: tuple[int, int], masks: PhaseMasks) -> None:
    """Replace the C–D observation by one marked prefix digit at D."""
    word = Frame.from_xy(curve, point).address()
    assert len(word) > 1
    fold = fold_step(IDENTITY_FOLD, word[0])
    remaining = {edge: mask for edge, mask in masks.items() if edge != (2, 3)}
    assert solutions(4, remaining) == [(0, 0, 0, 0), (0, 1, 0, 1)]
    assert sextic_prefix_mask(curve, fold, point) == (0, 5)

    x, y = point
    for shift in range(6):
        reference = x * pow(curve.beta, shift, curve.p) % curve.p, (-1)**shift * y % curve.p
        # Changing only D's reference shifts the incoming relative labels.
        inputs = {edge: tuple(sorted((phase - shift) % 6 for phase in mask)) if edge[1] == 3 else mask
                  for edge, mask in remaining.items()}
        permitted = set(sextic_prefix_mask(curve, fold, reference))
        assert permitted == {(-shift) % 6, (5 - shift) % 6}
        inputs[0, 3] = tuple(sorted(permitted.intersection(inputs[0, 3])))
        assert {b for b, (_, _, survives) in quartet_branches(inputs).items() if survives} == {0}
        assert solutions(4, inputs) == [(0, 0, 0, (-shift) % 6)]

    # Check the necessary inequality against every actual prefix on this curve.
    for candidate in curve.all_points():
        current = IDENTITY_FOLD
        for digit in Frame.from_xy(curve, candidate).address():
            current = fold_step(current, digit)
            assert 0 in sextic_prefix_mask(curve, current, candidate)
    print("  One nonterminal CF digit at D replaces the withheld C–D observation for this witness")
    print("  Cone {0,5} excludes D=1; exact projection retains B=0 under all six D markings")


def check_catalogue(curve: Curve) -> None:
    """Compare all nonzero ratios with the short Eisenstein collision locus."""
    ell = curve.order
    assert ell > 3 and isprime(ell)
    k = embedding_degree(curve.p, ell)
    assert k % 6 == 0
    tau = pow(curve.p, k // 6, ell)
    units = [pow(tau, i, ell) for i in range(6)]
    assert len(set(units)) == 6
    orbit = [min(unit * a % ell for unit in units) for a in range(ell)]
    delta = (1 - curve.glv_lambda()) % ell
    short = (1, delta, 2)
    expected = {u * a * pow(b, -1, ell) % ell for u in units for a, b in product(short, repeat=2)}
    collisions = set()
    allowed: list[tuple[int, ...]] = [()]
    for ratio in range(1, ell):
        labels = [orbit[(1 + unit * ratio) % ell] for unit in units]
        if len(set(labels)) < 6:
            collisions.add(ratio)
        allowed.append(tuple(i for i, label in enumerate(labels) if label == labels[0]))
    assert collisions == expected

    ambiguous = [a for a in range(2, ell) if len(allowed[a]) > 1]
    print(f"F_{curve.p}, order {ell}: collision locus agrees for all {ell - 1} nonzero ratios "
          f"({len(collisions)} ratios with a collision, {sum(len(m) > 1 for m in allowed)} "
          "with ambiguity at the observed alignment)")
    for size in (3, 4):
        counts: Counter[tuple[bool, bool]] = Counter()
        # If all edges are ambiguous, every vertex must first be ambiguous against the anchor.
        for rest in combinations(ambiguous, size - 1):
            vertices = (1, *rest)
            masks = relation_masks(vertices, allowed, ell)
            if any(len(mask) == 1 for mask in masks.values()):
                continue
            distinct = len({orbit[a] for a in vertices}) == size
            counts[distinct, len(solutions(size, masks)) == 1] += 1
        total = counts.total()
        unique = counts[False, True] + counts[True, True]
        distinct_total = counts[True, False] + counts[True, True]
        distinct = (f"{counts[True, True]}/{distinct_total} with all input orbits distinct"
                    if distinct_total else "no eligible sets with distinct input orbits")
        print(f"  {size} inputs, every edge ambiguous: {unique}/{total} jointly unique, "
              f"{distinct}")


def check_target_witness() -> None:
    """Check a four-input relation using actual points and pairing traces."""
    curve = Curve.toy(103, 5)
    nav = TorsionNavigator(curve)
    cm = CMTrace(nav)
    EC = cm.EC
    ell = cm.ell
    lam = curve.glv_lambda()
    delta = 1 - lam
    # With A the anchor, define 2B=[omega^2(1-omega)]A,
    # C=[2omega]A, and [1-omega]D=-[2]A.
    A = nav.G
    B = EC.mul(lam**2 * delta * pow(2, -1, ell) % ell, A)
    C = EC.mul(2 * lam % ell, A)
    D = EC.mul(-2 * pow(delta, -1, ell) % ell, A)
    points = (A, B, C, D)
    assert pow(cm.p, cm.k // 6, ell) == -lam % ell

    def rotate(point: FqPoint) -> FqPoint:
        base = curve.phi(EC.to_base(point))
        assert base is not None
        a = (base[0], -base[1] % curve.p)
        return EC.embed(a)

    def sextic_label(trace: XTRTrace) -> tuple[Fqe, Fqe]:
        s = trace.value
        inverse_trace = s**cm.q
        half = s.F.embed(pow(2, -1, s.F.p))
        return half * (s + inverse_trace), (half * (s - inverse_trace))**2

    def source_label(point: FqPoint) -> int | None:
        base = EC.to_base(point)
        return None if base is None else pow(base[0], 3, curve.p)

    input_traces = [cm.native_trace(point) for point in points]
    assert len({sextic_label(trace) for trace in input_traces}) == len(points)
    observations = {}
    masks: PhaseMasks = {}
    for i, j in combinations(range(len(points)), 2):
        target = EC.add(points[i], points[j])
        expected = sextic_label(cm.native_trace(target))
        expected_source = source_label(target)
        observations[i, j] = expected
        other = points[j]
        matches = []
        for phase in range(6):
            candidate = EC.add(points[i], other)
            target_matches = sextic_label(cm.native_trace(candidate)) == expected
            assert target_matches == (source_label(candidate) == expected_source)
            if target_matches:
                matches.append(phase)
            other = rotate(other)
        assert other == points[j]
        masks[i, j] = tuple(matches)
    assert all(len(mask) == 2 for mask in masks.values())
    for subset in combinations(range(len(points)), 3):
        face = {(i, j): masks[subset[i], subset[j]] for i, j in combinations(range(3), 2)}
        assert len(solutions(3, face)) == 2
    assert solutions(4, masks) == [(0, 0, 0, 0)]
    assert quartet_branches(masks) == {0: ({0}, {0}, {0}), 1: ({0}, {1}, set())}
    check_prefix_branch(curve, EC.to_base(D), masks)

    # Clear the shared denominator and distinguish exact CM identities
    # from relations that appear only after lowering to this eigenline.
    omega = Eis(0, 1)
    difference = Eis(1) - omega
    unit = -omega
    lifts = (2 * difference, omega**2 * difference**2, 4 * omega * difference, Eis(-4))
    ideal = curve.pi - Eis(1)
    finite_only = []
    for (i, j), (_, phase) in masks.items():
        a, b = lifts[i], lifts[j]
        residuals = [a + unit**phase * b - unit**r * (a + b) for r in range(6)]
        reduced_matches = [residual for residual in residuals if ideal.divides(residual)]
        assert len(reduced_matches) == 1
        if reduced_matches[0].norm():
            finite_only.append((i, j))
    assert finite_only == [(1, 2), (1, 3)]

    # Solve again using arbitrarily marked target representatives recovered
    # from the folded input orbits, without the original point orientations.
    representatives = []
    for trace in input_traces:
        cubic = trace.pairing_orbit()
        representatives.append(min(cubic | {value.inv() for value in cubic}, key=lambda value: value.c))
    exponent = cm.q
    arbitrary_masks: PhaseMasks = {}
    for (i, j), observed in observations.items():
        other = representatives[j]
        matches = []
        for phase in range(6):
            value = representatives[i] * other
            trace = cm.to_native_trace(value + value**cm._e1 + value**cm._e2)
            if sextic_label(trace) == observed:
                matches.append(phase)
            other = other**exponent
        arbitrary_masks[i, j] = tuple(matches)
    (relative_labels,) = solutions(4, arbitrary_masks)
    for observations in (masks, arbitrary_masks):
        edges = tuple(observations)
        for size in range(len(edges) + 1):
            for included in combinations(edges, size):
                subset = {edge: observations[edge] for edge in included}
                assert {b for b, (_, _, matches) in quartet_branches(subset).items() if matches} == {
                    labels[1] for labels in solutions(4, subset)
                }
    actual = [nav.weil(point, cm.Q) for point in points]
    common_shift = next(i for i in range(6) if actual[0] ** (exponent**i) == representatives[0])
    assert [value ** (exponent**label) for value, label in zip(representatives, relative_labels)] == [
        value ** (exponent**common_shift) for value in actual
    ]
    print("Pairing witness: every edge and triangle ambiguous, all four aligned uniquely")
    print("  Exact B branch split: B=0 retains C–D phase difference 0; B=1 has no completion")
    print("  Branch projection agrees with enumeration for every subset of observed edges in both markings")
    print("  B–C and B–D acquire their alternative alignments only modulo the eigenline ideal")
    print("  The same relative alignment was recovered from arbitrarily marked target orbits")
    print("  Source abscissa cubes give the same relation masks without pairing")


def check_quotient_parent() -> None:
    """Check the representative rule for a direction tree modulo slope units."""
    def representative(frame: Frame) -> Frame:
        x, y = frame.slope
        shortest = min((Frame.from_vector(None, u * x, y) for u in UNITS),
                       key=lambda f: (f.depth(), tuple((a.a, a.b) for a in f.address())))
        return Frame(None, shortest.address(), Eis(1))

    curve = Curve.toy(79, 3)
    for point in curve.all_points():
        frame = Frame.from_xy(curve, point)
        current = representative(frame)
        assert current == representative(frame.negate()) == representative(frame.glv())
        while current.depth():
            parent = representative(current.parent())
            assert parent.depth() < current.depth()
            current = parent

    # Negation takes the direction to the same orbit, but the two
    # parents have slopes zero and a nonzero unit.
    witness = Frame.from_vector(None, Eis(1), Eis(2))
    assert representative(witness) == representative(witness.negate())
    assert representative(witness.parent()) != representative(witness.negate().parent())
    print("A sextic direction tree follows the shortest-word rule; the raw CF parent fails to descend")


def main() -> None:
    for p, b in ((7, 3), (103, 5), (373, 6)):
        check_catalogue(Curve.toy(p, b))
    check_target_witness()
    check_quotient_parent()


if __name__ == "__main__":
    main()
