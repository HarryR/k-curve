"""Exact partitions for the six-seed tree on three fully enumerated toy lines."""
from collections import Counter, defaultdict
from functools import lru_cache
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft.eisenstein import ONE, TAU, UNITS, W

trial = import_module("notes.231_code.recursive_support")
compact = import_module("notes.235_code.compact_history")
slope = import_module("notes.80_code.chiral_powerset").slope
G = (1, 2)


def branches(curve, parents):
    zero = {curve.add(G, curve.tau(p)) for p in parents}
    one = {curve.phi(p) for p in zero}
    return zero, one, {curve.phi(p) for p in one}


def labelled_partition(curve, line):
    """The trits here use the independent enumeration index of every point."""
    n = curve.order
    rho = curve.annihilator()
    assert rho.norm() == n
    inverse = rho.conj()*pow(n, -1, 3)
    centers = [(-(ONE+(1-a)*TAU)*inverse).a % 3 for a in range(3)]
    assert sorted(centers) == [0, 1, 2]
    scale = rho.conj().a*pow(3, -1, n) % n
    assert scale
    trits = {p: 3*(scale*k % n)//n for k, p in enumerate(line)}
    selected = {}
    for p in line[1:]:
        turns = (p, curve.phi(p), curve.phi(curve.phi(p)))
        excluded = {(centers.index((trits[q]+2) % 3)-j) % 3
                    for j, q in enumerate(turns)}
        assert len(excluded) == 2
        selected[p], = set(range(3)) - excluded
    assert all(selected[curve.phi(p)] == (a+1) % 3 for p, a in selected.items())
    return trits, selected


def control(curve, anchors, targets):
    """Give each observed bucket the full support of turns in the forward oracle."""
    axis = slope(curve, G)[0]

    @lru_cache(None)
    def phase(p):
        if p is None:
            return None
        r = slope(curve, p)[0]*axis.conj()
        turns = [r*W**j for j in range(3)]
        return max(range(3), key=lambda j: (turns[j].trace(), turns[j].b))

    weights = Counter()
    for divisor in (1, 3):
        mult = pow(divisor, -1, curve.order)
        cells = [defaultdict(set) for _ in range(2)]
        for a, points in enumerate(targets):
            for p in points:
                q = curve.mul(mult, p)
                cells[0][phase(q)].add(a)
                key = tuple(phase(curve.add(q, s)) for s in anchors)
                cells[1][key].add(a)
                weights[divisor, key] += 1
        print("divisor", divisor, "turns per bucket, angular / shifted",
              [dict(Counter(map(len, c.values()))) for c in cells])
        unresolved = sum(weights[divisor, key] for key, turns in cells[1].items() if len(turns) == 3)
        print("no exclusion on", unresolved, "of", sum(map(len, targets)), "points")


def experiment(prime, depth):
    curve, line, _ = trial.fixture(prime)
    n = curve.order
    seeds = tuple(curve.mul(curve.scalar_ev(u), G) for u in UNITS)
    assert len(set(seeds)) == 6
    trits, selected = labelled_partition(curve, line)
    first = set.union(*branches(curve, seeds))
    assert len(first) == 12
    # Forward reconstruction of the set accepted by repeated routing.
    # Each point has a unique predecessor for the selected turn, as T is invertible.
    accepted = support = first
    assert 4*compact.radius_squared(1, depth) < 3*n
    print("n", n, "depth", depth)
    # Independent check of every input, misses included. Form all possible
    # parents by forward moves rather than deriving an unknown point label.
    step = {}
    for parent in line:
        for a, image in enumerate(branches(curve, (parent,))):
            child, = image
            if selected.get(child) == a:
                assert child not in step
                step[child] = parent
    assert len(step) == n-1
    for h in range(2, depth+2):
        actual = branches(curve, support)
        support = set.union(*actual)
        loss = sum(selected.get(p) != a for a, group in enumerate(actual) for p in group)
        if h > depth:
            print("extra fold", "union", len(support), "lost incidences", loss,
                  "of", sum(map(len, actual)))
            break
        assert len(support) == 12*3**(h-1) and not loss
        # Each trit really does leave two alternatives on the audited root.
        if h == depth:
            permitted = [{a for a, group in enumerate(actual)
                          if any(trits[p] == j for p in group)} for j in range(3)]
            assert all(len(options) == 2 for options in permitted)
            print("one trit", permitted, "branch", len(actual[0]),
                  "covered", len(support), "misses", n-len(support))
            control(curve, seeds, actual)
        accepted = {p for p, parent in step.items() if parent in accepted}
        assert accepted == support
    actual = branches(curve, support)
    assert len(set.union(*actual)) == n
    print("depth", depth+2, "all three turns", len(set.intersection(*actual)), "of", n)


if __name__ == "__main__":
    for fixture in ((127, 2), (1051, 4), (10099, 6)):
        experiment(*fixture)
