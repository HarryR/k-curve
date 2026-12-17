"""Forward checks on the marked 79/97 rectangle from AUTOS."""
from collections import defaultdict
from importlib import import_module
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import SeededWalk, ToyPairing
from draft.eisenstein import TAU, W

rotation = import_module("notes.228_code.rotation")
tower = import_module("notes.232_code.frame_tower")


def check_column(cover, index):
    curve = (cover.pair.curve, cover.pair.companion)[index]
    mark = cover.marks[index]

    def phi(point, power=1):
        for _ in range((power * (index + 1)) % 3):
            point = curve.phi(point)
        return point

    def sub(x, y):
        return curve.add(x, curve.mul(-1, y))

    def graph(point):
        return point, curve.mul(-1, phi(point))

    def fold(rows, a):
        turned = rotation.source(curve, rows)
        result = tuple(curve.add(g, sub(x, y)) for g, x, y in zip(graph(mark), rows, turned))
        for _ in range(a):
            result = rotation.source(curve, result)
        return result

    def translation(rows):
        c, d = rows
        # -D - Phi^2 C = (Phi - Phi^2) B. The square of this factor is -3.
        scaled = sub(curve.mul(-1, d), phi(c, 2))
        return curve.mul(pow(-3, -1, curve.order), sub(phi(scaled), phi(scaled, 2)))

    def replay(rows, word):
        for a in reversed(word):
            rows = fold(rows, a)
        return rows

    turns = {phi(mark, a): a for a in range(3)}
    assert len(turns) == 3
    for k in range(curve.order):
        point = curve.mul(k, mark)
        for a in range(3):
            plain = fold(graph(point), a)
            swapped = fold(graph(point)[::-1], a)
            x = translation(swapped)
            y = sub(swapped[0], x)
            assert turns[x] == a
            assert y == phi(sub(point, phi(point)), 2*a)
            assert graph(curve.add(x, phi(y, -turns[x]))) == plain
            assert translation(plain[::-1]) is None

    # Two synchronized starts, with a single swap at the block boundary.
    starts = [graph(curve.mul(k, mark)) for k in (14, 15)]
    two_turns = {}
    for depth in range(2, 6):
        for cut in range(1, depth):
            displacements = defaultdict(set)
            for word in product(range(3), repeat=depth):
                outer, inner = word[:cut], word[cut:]
                mid = [replay(rows, inner) for rows in starts]
                outputs = [replay(rows[::-1], outer) for rows in mid]
                offset, _ = tower.compose(outer)
                expected = cover.points(offset)[index]
                assert all(translation(rows) == expected for rows in outputs)
                for rows, start in zip(outputs, starts):
                    y = sub(rows[0], expected)
                    corrected = phi(y, cut - 1 - sum(outer))
                    if (cut-1) % 2:
                        corrected = curve.mul(-1, corrected)
                    assert graph(curve.add(expected, corrected)) == replay(start, word)
                delta = sub(outputs[1][0], outputs[0][0])
                sign = (sum(inner) - sum(outer)) % 3
                factor = -W * TAU.conj()**cut * TAU**len(inner)
                assert delta == cover.points(factor * W**sign)[index]
                displacements[delta].add(sign)
                if depth == 2:
                    if index == 0:
                        c, d = (replay(start, word)[0] for start in starts)
                        delta = sub(d, c)
                        assert delta == cover.points(TAU**2 * W**(sum(word) % 3))[index]
                    two_turns[word] = delta
            assert len(displacements) == 3
            assert all(len(signs) == 1 for signs in displacements.values())

    # Verify the two-turn split after projection into the actual toy pairing.
    pairing = ToyPairing(curve, curve.order)

    def image(point):
        return pairing.pair(pairing.EC.embed(point), pairing.G2)

    marks = tuple(map(image, graph(mark)))

    def target_fold(values, a):
        result = tuple(g*x*y.inv() for g, x, y in zip(marks, values, rotation.target(values)))
        for _ in range(a):
            result = rotation.target(result)
        return result

    start = starts[0]
    projected = tuple(map(image, start))
    eigenvalue = cover.pair.multipliers(W)[index]
    for a, b in product(range(3), repeat=2):
        rows = fold(fold(start, b)[::-1], a)
        x, y = target_fold(target_fold(projected, b)[::-1], a)
        assert (x, y) == tuple(map(image, rows))
        scaled = (y * x**(eigenvalue**2)).inv()
        assert scaled == marks[0]**(((eigenvalue-eigenvalue**2)*eigenvalue**a) % curve.order)
        assert scaled != pairing.EC.F.one()
    plain, flagged = set(), set()
    for word in COLLISION:
        before = replay(start, word[1:])
        plain.add(fold(before, word[0]))
        flagged.add(translation(fold(before[::-1], word[0])))
    assert len(plain) == 1 and len(flagged) == 2
    print("Verified order", curve.order, "all one-step inputs, block cuts through five,",
          "all nine paired two-turn words and the depth-nine collision")
    return two_turns


COLLISION = ((0,)*9, (2, 1, 2, 0, 2, 0, 0, 1, 1))


def check_collisions(cover):
    for depth in range(1, 10):
        actions = defaultdict(set)
        for word in product(range(3), repeat=depth):
            offset, _ = tower.compose(word)
            actions[cover.labels(offset), sum(word) % 3].add(word[0])
        offsets = {pair for pair, _ in actions}
        if depth > 1:
            assert len(actions) == 3 * previous
        previous = len(offsets)
        ambiguous = sum(len(turns) > 1 for turns in actions.values())
        print("depth", depth, "words", 3**depth, "offsets A, B, joint",
              len({a for a, b in offsets}), len({b for a, b in offsets}), len(offsets),
              "joint actions", len(actions), "ambiguous outer turns", ambiguous)

    first, second = COLLISION
    b, linear = tower.compose(first)
    c, other = tower.compose(second)
    assert linear == other and b != c and cover.period.divides(c-b)
    assert cover.points(b) == cover.points(c)
    assert cover.points(W**first[0]) != cover.points(W**second[0])
    print("Difference of lifted offsets / common period", (c-b)/cover.period)


if __name__ == "__main__":
    toy = SeededWalk(3).cover
    check_collisions(toy)
    a, b = (check_column(toy, column) for column in (0, 1))
    assert len(set(a.values())) == len(set(b.values())) == 3
    assert len({(a[word], b[word]) for word in a}) == 9
