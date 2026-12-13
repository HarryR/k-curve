"""Geometric comparison of doubling cycles. Run python3 -Werror -m notes.105_code.orbits."""
import argparse
from collections import Counter, defaultdict
from importlib import import_module
from math import gcd

from sympy import isprime, n_order, primerange, primitive_root

from draft import Curve, Frame
from draft.point_relations import neg

tangent = import_module("notes.101_code.tangent")
motion = import_module("notes.103_code.associative")
volume = motion.volume


def psi(E, P):
    return E.add(E.phi(E.phi(P)), neg(E, E.phi(P)))


def half_step(E, P):
    """3(1-phi^2). Its square is doubling only on the marked rational group."""
    return E.mul(3, E.add(P, neg(E, E.phi(E.phi(P)))))


def double(E, c):
    return tangent.transport(E, c, "double")[0]


def across(E, c):
    # psi = -phi*tau and the unit disappears on the c quotient.
    return tangent.transport(E, c, "tau")[0]


def orbit(E, c):
    """One doubling cycle of (c(P), c(psi(P))). Assumes a valid affine fiber."""
    row = []
    current = c
    for _ in range((E.order-1)//6):
        row.append((current, across(E, current)))
        current = double(E, current)
        if current == c:
            return row
    raise ValueError("no return on the affine quotient")


def area(p, row):
    """Signed shoelace sum in F_p, with no division by two."""
    return sum(x*v-y*u for (x, y), (u, v) in zip(row, row[1:]+row[:1])) % p


def example(E, P):
    H = half_step(E, P)
    R = psi(E, P)
    assert R == (50, 5) and half_step(E, H) == E.add(P, P)
    print("P, H(P), 2P, psi(P)", P, H, E.add(P, P), R)
    for point in (P, R):
        c = tangent.encode(E, point)[0]
        row = orbit(E, c)
        print("from", point, "vertices", row, "area", area(E.p, row))
    X = P
    for i in range(17):
        if i in (0, 1, 2, 8, 16):
            print("H power", i, X, "tangent", tangent.encode(E, X))
        X = half_step(E, X)


def geometry(E, A):
    """One point, a doubling edge and the square of commuting operations."""
    B, D = E.add(A, A), psi(E, A)
    C = E.add(D, D)
    assert C == psi(E, B)
    path = [motion.lift(E, T) for T in (A, B, C, D)]
    q = path[0]
    frame = Frame.from_xy(E, A)
    metric = q.metrics()
    c, d = tangent.encode(E, A)
    edge = tuple(motion.pair(q, path[1]))
    x = volume.coords(path)
    vol = int(volume.volume(volume.signature(x)))
    assert vol == -volume.det(*x)
    return {
        "energy": metric.energy, "oriented pair": (metric.minus, metric.plus),
        "shell pair": (frame.shell(), frame.norm_y()),
        "CF depth": frame.depth(), "CF word": tuple(frame.word),
        "d": d, "c": c, "edge": edge, "volume sign": (vol > 0)-(vol < 0),
        "volume": vol, "orbit area": area(E.p, orbit(E, c)),
    }


def mixed_counts(rows):
    """Count points sharing their reading with at least one point of the other cycle."""
    counts = {}
    for name in rows[0][1]:
        values = defaultdict(set)
        for label, row in rows:
            values[row[name]].add(label)
        counts[name] = sum(len(values[row[name]]) > 1 for _, row in rows)
    return counts


def check_marked(E, P):
    # Label by point doubling alone. Compare the H and psi actions independently.
    classes = {}
    for label, first in enumerate((P, psi(E, P))):
        X = first
        for _ in range(48):
            assert X not in classes
            classes[X] = label
            X = E.add(X, X)
        assert X == first
    assert set(classes) == set(E.all_points())
    assert E.glv_lambda() == 35
    X = P
    visited = set()
    for i in range(96):
        assert X not in visited
        visited.add(X)
        assert classes[X] == i % 2
        assert X == E.mul(pow(14, i, E.order), P)
        X = half_step(E, X)
    assert X == P and visited == set(classes)
    for X, label in classes.items():
        H, Y = half_step(E, X), psi(E, X)
        assert H == neg(E, E.phi(psi(E, psi(E, Y))))
        assert half_step(E, H) == E.add(X, X)
        assert E.mul(4, half_step(E, Y)) == X  # H^5 psi = 1
        assert psi(E, Y) == E.mul(-3, X)
        assert classes[H] == classes[Y] == 1-label
        assert E.mul(256, X) == neg(E, E.phi(X))
        c, d = tangent.encode(E, X)
        C, scale, _, _ = tangent.compose(E, c, ["tau", "phi", "neg"])
        assert (C, scale*d % E.p) == tangent.encode(E, Y)
        assert across(E, across(E, c)) == tangent.compose(E, c, ["double"]*3)[0]
        assert across(E, across(E, across(E, c))) == tangent.encode(E, H)[0]
        assert area(E.p, orbit(E, c)) == (69, 10)[label]
    return classes


def rescale(E, classes):
    """All sixth-power changes of model, including the six frame choices per model."""
    controls = {}
    original = {P: geometry(E, P) for P in classes}
    changes = Counter()
    for s in range(1, E.p):
        b = E.b*pow(s, 6, E.p) % E.p
        model = Curve.j0(E.p, b)
        rows = []
        for P, label in classes.items():
            R = motion.scale(E.p, s, P)
            row = geometry(model, R)
            assert row["c"] == original[P]["c"]
            assert row["d"]*s % E.p == original[P]["d"]
            assert row["orbit area"] == original[P]["orbit area"]
            assert psi(model, R) == motion.scale(E.p, s, psi(E, P))
            if b == E.b:
                assert row["volume"] == original[P]["volume"]
            for name, value in row.items():
                changes[name] += value != original[P][name]
            rows.append((label, row))
        counts = mixed_counts(rows)
        assert controls.setdefault(b, counts) == counts
    assert len(controls) == 13
    assert all(row["orbit area"] == 0 for row in controls.values())
    print("distinct original readings", {k: len({r[k] for r in original.values()})
                                         for k in controls[E.b]})
    print("reading / mixed on original / separating models / changed readings")
    for name, count in controls[E.b].items():
        print(name, count, sum(r[name] == 0 for r in controls.values()), changes[name])


def projected_points(E):
    """One c per six affine points, using a toy field scan for the controls."""
    p = E.p
    squares = {y*y % p for y in range(1, p)}
    cubes = {(x**3+E.b) % p for x in range(p)}
    points = {(1-3*E.b*pow(y2, -1, p)) % p for y2 in squares & cubes}
    assert len(points)*6 == E.order-1
    return points


def control(E):
    n, p = E.order, E.p
    order = int(n_order(2, n))
    points = projected_points(E)
    cycles = {}
    while points:
        row = orbit(E, min(points))
        key = min(c for c, _ in row)
        for c, y in row:
            points.remove(c)
            assert double(E, y) == across(E, double(E, c))
        cycles[key] = row
    assert len(cycles) == (n-1)*gcd(order, 6)//(6*order)
    totals = [area(p, row) for row in cycles.values()]
    category = None
    if 2*order == n-1:
        if len(cycles) == 1:
            category = "merged"
        else:
            first, second = cycles.values()
            switched = first[0][1] in {c for c, _ in second}
            lam = E.glv_lambda()
            assert switched == (pow(lam*lam-lam, order, n) != 1)
            category = "exchanged" if switched else "fixed"
            if switched:
                print("exchanged", p, E.b, n, len(first), totals)
                assert totals[0] and sum(totals) % p == 0
            else:
                print("fixed", p, E.b, n, len(first), totals)
    return category, sum(totals) % p


def sweep():
    regimes, cancellation = Counter(), Counter()
    for p in primerange(7, 2000):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.j0(p, pow(root, i, p))
            if E.order < 7 or E.order == p or not isprime(E.order):
                continue
            category, total = control(E)
            regimes[category] += 1
            cancellation[(p % 12, E.order % 12, total == 0)] += 1
    assert regimes == {None: 83, "exchanged": 8, "fixed": 1, "merged": 26}
    print("two doubling cycles and controls", regimes)
    print("total cancellation by p, N mod 12", cancellation)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="only the marked cycles")
    args = parser.parse_args()
    curve, point = Curve.j0(79, 3), (39, 25)
    example(curve, point)
    if not args.example:
        rescale(curve, check_marked(curve, point))
        sweep()
