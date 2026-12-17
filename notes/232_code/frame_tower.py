"""Verify the ternary tower on coefficient lifts and its three toy projections."""
from collections import defaultdict
from importlib import import_module
from itertools import product
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Eis, SeededWalk
from draft.eisenstein import ONE, TAU, W, ZERO

trial = import_module("notes.77_code.two_level_trial")
rotation = import_module("notes.228_code.rotation")
TURNS = (ONE, W, W**2)
ALPHABET = tuple((u - ONE) / TAU for u in TURNS)


def act(turn, z):
    return TURNS[turn] * (ONE + TAU * z)


def split(z):
    """Read the outer turn when the previous coefficient is 1 modulo tau."""
    a, b = z.to_tau()
    assert a % 3 == 1
    turn = (1 - b) % 3
    parent = (TURNS[-turn] * z - ONE) / TAU
    assert TAU.divides(parent - ONE)
    assert act(turn, parent) == z
    return turn, parent


def check_prefixes():
    # residue -> (outermost-first word, intercept, linear coefficient)
    states = {ONE % TAU: ((), ZERO, ONE)}
    precision = TAU
    for depth in range(1, 9):
        precision *= TAU
        extended = {}
        for previous, (word, offset, linear) in states.items():
            for a, u in enumerate(TURNS):
                new_offset = act(a, offset)
                new_linear = u * TAU * linear
                residue = act(a, previous) % precision
                assert residue not in extended
                assert ((residue - new_offset - new_linear) % precision) == ZERO
                observed, parent = split(residue)
                assert observed == a and parent % (precision / TAU) == previous
                extended[residue] = ((a, *word), new_offset, new_linear)
        states = extended
        assert len(states) == 3**depth
        # Every block split gives the same affine map as the whole word.
        for word, offset, linear in states.values():
            for i in range(depth + 1):
                left, right = compose(word[:i]), compose(word[i:])
                assert (left[0] + left[1]*right[0], left[1]*right[1]) == (offset, linear)
    print("Verified all lifted words through depth", depth)


def compose(word):
    offset, linear = ZERO, ONE
    for a in word:
        offset += linear * TURNS[a]
        linear *= TURNS[a] * TAU
    return offset, linear


def check_oriented_rows():
    """Carry the AUTOS graph and a synchronized displacement on the 79/97 pair."""
    cover = SeededWalk(3).cover
    pair = cover.pair
    curves = pair.curve, pair.companion

    def graph(point):
        return point, pair.act(-W, point)

    def turn(rows):
        columns = [rotation.source(curve, column)
                   for curve, column in zip(curves, zip(*rows))]
        return tuple(zip(*columns))

    def difference(left, right):
        return pair.add(left, pair.act(-ONE, right))

    def children(rows):
        folded = tuple(pair.add(g, difference(x, y))
                       for g, x, y in zip(graph(cover.marks), rows, turn(rows)))
        return folded, turn(folded), turn(turn(folded))

    # The row operations act independently on each column. Exercise every
    # component, including both identities, without enumerating the product.
    for k in range(max(curve.order for curve in curves)):
        point = cover.points(Eis(k))
        assert turn(graph(point)) == graph(pair.act(W, point))
        assert children(graph(point)) == tuple(graph(cover.points(act(a, Eis(k))))
                                               for a in range(3))

    # These two starts differ by the mark. Apply the same word to each.
    for depth in range(1, 5):
        readings = defaultdict(set)
        for word in product(range(3), repeat=depth):
            left, right = graph(cover.points(Eis(14))), graph(cover.points(Eis(15)))
            for a in reversed(word):
                left, right = children(left)[a], children(right)[a]
            delta = difference(right[0], left[0])
            assert delta == cover.points(TAU**depth * TURNS[sum(word) % 3])
            readings[delta].add(word)
        assert len(readings) == 3
        assert all(len(words) == 3**(depth-1) for words in readings.values())
    print("Verified AUTOS graph transport and synchronized displacement through four turns")


def expand(seeds):
    return {act(a, z) for z in seeds for a in range(3)}


def check_disks():
    # |a+bw|^2 >= 3a^2/4 and likewise for b.
    for radius_squared in range(1, 101):
        side = isqrt(4*radius_squared//3)
        disk = {Eis(a, b) for a in range(-side, side+1) for b in range(-side, side+1)
                if 0 < Eis(a, b).norm() <= radius_squared}
        first = expand(disk)
        assert first <= expand(first)
        for z in first:
            _, parent = split(z)
            assert parent in first
    print("Nested first and second supports for nonzero disks through squared radius 100")


def orbit_choices(curve, bases):
    """Each orbit gets the subset of its members that actually occur as bases."""
    choices = defaultdict(set)
    for q in bases:
        orbit = frozenset((q, curve.phi(q), curve.phi(curve.phi(q))))
        choices[orbit].add(q)
    return choices


def conflicts(layers):
    shared = incompatible = 0
    for orbit in set().union(*layers):
        masks = [layer[orbit] for layer in layers if orbit in layer]
        if len(masks) >= 2:
            shared += 1
            incompatible += not set.intersection(*masks)
    return incompatible, shared


def verify_nested(layers):
    # On a repeated orbit keep the earliest available base. Check that this
    # single representative works on the entire finite line at every level.
    selected = {}
    previous = set()
    for layer in layers:
        assert previous <= layer.keys()
        for orbit, allowed in layer.items():
            if orbit not in selected:
                selected[orbit] = min(allowed) if None not in orbit else None
        previous = layer.keys()
    for layer in layers:
        bases = set().union(*layer.values())
        assert {orbit for orbit, base in selected.items() if base in bases} == layer.keys()
    return len(selected)


def experiment(p):
    curve = Curve.j0(p, 3)
    n = curve.order
    points = [None]
    for _ in range(n - 1):
        points.append(curve.add(points[-1], trial.G))
    assert len(set(points)) == n and curve.add(points[-1], trial.G) is None
    for compact in (True, False):
        reps = trial.seed_orbits(curve, max(1, (isqrt(n)+3)//6), compact)
        seeds = {u*z for z in reps for u in trial.POWERS}
        active = seeds
        public = {points[curve.scalar_ev(z)] for z in seeds}
        assert len(public) == len(seeds)
        layers = []
        depth = 0
        while len(seeds) * 3**depth < n:
            depth += 1
            bases = {curve.add(trial.G, curve.tau(q)) for q in public}
            choices = orbit_choices(curve, bases)
            layers.append(choices)
            public = set().union(*choices)
            old = active
            active = expand(old)
            if depth == 1:
                first = {z+d for z in seeds for d in ALPHABET}
                assert active == {ONE + TAU*z for z in first}
            else:
                assert len(active) == 3 * len(old)
                assert {split(z) for z in active} == {(a, z) for a in range(3) for z in old}
                if compact:
                    assert old <= active
            labels = defaultdict(set)
            for z in active:
                labels[points[curve.scalar_ev(z)]].add(z % (TAU**2))
            assert labels.keys() == public
            ambiguous = sum(len(v) > 1 for v in labels.values())
            print(n, "compact" if compact else "spread", "depth", depth,
                  "lifted", len(active), "covered", len(public),
                  "multiple second trits", ambiguous)
        print("incompatible / repeated orbits above first layer", conflicts(layers[1:]),
              "including first layer", conflicts(layers))
        if compact:
            total = sum(map(len, layers[1:]))
            print("shared entries / separate entries", verify_nested(layers[1:]), total)


if __name__ == "__main__":
    assert ALPHABET == (ZERO, -ONE, W**2)
    check_oriented_rows()
    check_prefixes()
    check_disks()
    for prime in (127, 1051, 10099):
        experiment(prime)
