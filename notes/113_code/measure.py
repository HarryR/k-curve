"""Compare point measurements and seven-valued defects on the note 112 toys.
Run python3 -Werror -m notes.113_code.measure [--example].
"""
from argparse import ArgumentParser
from collections import Counter
from importlib import import_module
from itertools import combinations_with_replacement

import numpy as np

from draft import Curve, Eis, Hurwitz
from draft.eisenstein import UNITS, ZERO

volume = import_module("notes.93_code.volume")
chord = import_module("notes.97_code.telescope")
kernel = import_module("notes.98_code.residuals").kernel
encode = import_module("notes.101_code.tangent").encode


def instance(E, R):
    """Point addition and six point permutations, independent of scalar labels."""
    pts = [None, R] + [P for P in E.all_points() if P != R]
    ix = {P: i for i, P in enumerate(pts)}
    neg = np.array([ix[E.mul(-1, P)] for P in pts])
    phi = np.array([ix[E.phi(P)] for P in pts])
    positive = np.stack([np.arange(len(pts)), phi, phi[phi]])
    actions = np.vstack([positive, neg[positive]])
    sums = np.array([[ix[E.add(P, Q)] for Q in pts] for P in pts])
    return pts, actions, sums


def candidates(E, pts, sums):
    """Fixed functions of P and the common mark R. No scalar indices enter."""
    p, R = E.p, pts[1]

    def inv(x):
        return pow(x, -1, p) if x % p else 0

    field = []
    for P in pts:
        x, y = P or (0, 0)
        slope = chord.slope(E, P, R)
        field.append([encode(E, P)[1], x*y, x*inv(y), inv(chord.zeta(E, P)),
                      slope, inv(slope), chord.edge(E, R, P),
                      chord.combined_potential(E, R, P)])
    names = ["tangent d", "xy", "x/y", "1/zeta", "chord slope", "1/slope",
             "chord edge", "combined primitive"]
    q = [Hurwitz.from_eis_coords(u, v) for u, v in volume.area.samples(E, pts)]
    path = [np.arange(len(pts))]
    for _ in range(3):
        path.append(sums[path[-1], 1])
    window = volume.coords(q)[np.stack(path, axis=1)]
    sig = volume.signature(window)
    vol = volume.volume(sig)
    assert np.array_equal(vol, -volume.det(*window.transpose(1, 0, 2)))
    area = [h.metrics().area for h in q]
    names += ["metric area", "A1", "A2", "A3", "D1", "D2", "D3", "volume"]
    return names, np.column_stack([field, area, sig, vol]) % p


def project(E, actions, raw):
    """Project onto the sign and CM character of the transfer in note 112."""
    p = E.p
    weights = np.array([pow(E.ev(u), -1, p) for u in UNITS])
    out = (np.einsum("i,ijk->jk", weights, raw[actions]) % p)*pow(6, -1, p) % p
    assert all(np.array_equal(out[perm], E.ev(u)*out % p) for u, perm in zip(UNITS, actions))
    return out


def admissible(E, actions, sums):
    """Exhaust all normalized equivariant functions satisfying the seven-value test.

    Each variable is the value at one orbit representative. Use only triples
    P+Q+T=O. Once all but one variable in a triple are known, the last variable
    has at most seven possibilities. This is an exhaustive small-group check.
    """
    p, n = E.p, E.order
    units = [E.ev(u) for u in UNITS]
    allowed = [0, *units]
    owner = {0: (0, 0)}
    reps = []
    while len(owner) < n:
        # Start at the mark, then pick an orbit reached from previous sums.
        if not reps:
            i = 1
        else:
            i = next(int(sums[a, b]) for a in owner for b in owner if sums[a, b] not in owner)
        for j, u in zip(actions[:, i], units):
            owner[j] = (len(reps), u)
        reps.append(i)

    constraints = [set() for _ in reps]
    neg = actions[3]
    for i, j in combinations_with_replacement(range(1, n), 2):
        k = neg[sums[i, j]]
        if not k:
            continue
        row = Counter()
        for v in (i, j, k):
            a, b = owner[v]
            row[a] += b
        terms = sorted((a, b % p) for a, b in row.items() if b % p)
        if not terms:
            continue
        last, coef = terms.pop()
        inv = pow(coef, -1, p)
        linear = tuple((a, -b*inv % p) for a, b in terms)
        offsets = tuple(sorted(u*inv % p for u in allowed))
        constraints[last].add((linear, offsets))

    values = []
    solutions = []

    def visit():
        i = len(values)
        if i == len(reps):
            solutions.append([values[owner[j][0]]*owner[j][1] % p for j in range(n)])
            return
        choices = {1} if not i else set(range(p))
        for terms, offsets in constraints[i]:
            s = sum(values[a]*b for a, b in terms)
            choices.intersection_update((s+u) % p for u in offsets)
            if not choices:
                return
        for value in sorted(choices):
            values.append(value)
            visit()
            values.pop()

    visit()
    return np.array(solutions, dtype=np.int64)


def reference(E, pts):
    """The scalar-indexed table is used only to score the experiment."""
    labels = {P: E.ev(Eis(k) % E.annihilator())
              for k, P in enumerate(volume.area.cycle(E, pts[1]))}
    return np.array([labels[P] for P in pts])


def defects(values, sums, p):
    return (values[..., sums] - values[..., :, None] - values[..., None, :]) % p


def crossing_counts(E, functions, sums):
    """Check each solution on the full group and verify the exact energy identity."""
    n, p = E.order, E.p
    rho = E.annihilator()
    units = (ZERO, *UNITS)
    allowed = [E.ev(u) for u in units]
    # Coefficients of rho*q for the unique lift q of each allowed residue.
    limbs = np.zeros((p, 2), dtype=np.int64)
    for u in units:
        t = rho*u
        limbs[E.ev(u)] = (t.a, t.b)
    counts = []
    for start in range(0, len(functions), 32):
        batch = functions[start:start+32]
        d = defects(batch, sums, p)
        assert np.isin(d, allowed).all()
        costs = np.count_nonzero(d, axis=(1, 2))
        totals = limbs[d].sum(axis=2)
        assert not (totals % n).any()
        a, b = (totals // n).transpose(2, 0, 1)
        assert np.array_equal((a + E.beta*b) % p, batch)
        assert np.array_equal(3*(a*a-a*b+b*b).sum(axis=1), costs)
        counts.extend(costs.tolist())
    return np.array(counts)


def census(E, pts, actions, sums, expected):
    functions = admissible(E, actions, sums)
    assert len(functions) == expected
    assert (functions[:, 0] == 0).all() and (functions[:, 1] == 1).all()
    assert all(np.array_equal(functions[:, perm], E.ev(u)*functions % E.p)
               for u, perm in zip(UNITS, actions))
    costs = crossing_counts(E, functions, sums)
    winner = np.flatnonzero(costs == min(costs))
    assert len(winner) == 1
    best = functions[winner[0]]
    assert np.array_equal(best, reference(E, pts))
    minimum = 3*sum((Eis(k) % E.annihilator()).norm() for k in range(E.order))
    assert costs.min() == minimum
    print(f"order {E.order} over {E.p}: {len(functions)} admissible, "
          f"lowest costs {sorted(costs.tolist())[:3]}, unique winner matches transfer")
    return functions, best


def in_span(M, functions, p):
    """Membership of every candidate in the column space over F_p."""
    left = kernel(M.T, p)
    return len(M)-left.shape[1], (functions @ left % p == 0).all(axis=1)


def measurements(E, pts, actions, sums, functions, best, show=False):
    names, raw = candidates(E, pts, sums)
    X = project(E, actions, raw)
    allowed = [E.ev(u) for u in (ZERO, *UNITS)]
    target = defects(best, sums, E.p)
    if show:
        print("reading              image  defects  allowed  exact  exact nonzero  doubling allowed  labels")
    for name, col in zip(names, X.T):
        # Display only individual candidates that can be normalized at this mark.
        # Zero-at-mark columns are still used in the span test below.
        if not col[1]:
            if show:
                print(f"{name:20} zero at mark")
            continue
        f = col*pow(int(col[1]), -1, E.p) % E.p
        d = defects(f, sums, E.p)
        ok = np.isin(d, allowed)
        if E.order == 97:
            assert len(np.unique(d)) == E.p
        if show:
            print(f"{name:20} {len(set(f)):5} {len(np.unique(d)):7} {ok.sum():8} "
                  f"{(d==target).sum():6} {((d==target)&(target!=0)).sum():11} "
                  f"{ok.trace():12} {(f==best).sum():9}")
    rank, hits = in_span(X, functions, E.p)
    passing = functions[hits]
    match = (passing == best).all(axis=1).any()
    print(f"  rank {rank}/{(E.order-1)//6}, passing {len(passing)}, contains transfer {match}")
    if E.order == 97:
        assert all(X[1])
        # Separating points with a doubled observation is also too weak here.
        assert all(len(set(zip(f, f[sums.diagonal()]))) == 97 for f in functions)
        for group in (X[:, :8], X[:, 8:]):
            r, fits = in_span(group, functions, E.p)
            assert r == 8 and not fits.any()
        assert rank == 16 and hits.all()
        # Independent columns imply one coefficient vector for each fit.
        basis = kernel(np.column_stack([X, -passing.T]), E.p)
        assert np.array_equal(basis[16:], np.eye(len(passing), dtype=int))
        weights = basis[:16].T
        assert np.array_equal(weights @ X.T % E.p, passing)
        sizes = np.count_nonzero(weights, axis=1)
        assert Counter(sizes) == {14: 4, 15: 25, 16: 149}
        exact = (passing == best).all(axis=1)
        assert sizes[exact].item() == 16
        print("  minimum terms for any pass: 14, for the exact transfer: 16")
        coeff = weights[exact][0]
        if show:
            print("  minimum-crossing coefficients", coeff.tolist())
        # Hold the coefficients fixed, move the mark to 2R and recalibrate only the scale.
        points2, rotations2, sums2 = instance(E, E.add(pts[1], pts[1]))
        _, raw2 = candidates(E, points2, sums2)
        changed = project(E, rotations2, raw2) @ coeff % E.p
        changed = changed*pow(int(changed[1]), -1, E.p) % E.p
        assert (changed == reference(E, points2)).sum() == 7
        assert len(np.unique(defects(changed, sums2, E.p))) == 79
        print("  same coefficients at 2R after rescaling: 7/97 labels, 79 defect values")
    if E.order == 103:
        assert rank == 16 and len(passing) == 2 and not match
        costs = crossing_counts(E, passing, sums)
        assert sorted(costs.tolist()) == [5256, 6210]
        i = pts.index((2, 42))
        assert best[i] == 92 and (passing[:, i] == 56).all()
        for f, count in zip(passing, costs):
            coef = kernel(np.column_stack([X, -f]), E.p)[:-1, 0]
            assert np.array_equal(X @ coef % E.p, f)
            assert (f == best).sum() == 79
            print(f"  false positive with {count} crossings, 79/103 labels correct")
            if show:
                print("  coefficients", coef.tolist())
    if E.order in (127, 163):
        assert rank == 16 and not hits.any()


def run(show):
    for p, b, R, size in [(79, 3, (50, 5), 178), (97, 5, (1, 43), 78),
                          (67, 2, (2, 12), 53), (31, 3, (1, 2), 15),
                          (97, 10, (1, 37), 234), (109, 11, (1, 11), 658),
                          (139, 2, (3, 53), 3273)]:
        E = Curve.toy(p, b)
        pts, actions, sums = instance(E, R)
        functions, best = census(E, pts, actions, sums, size)
        if E.order >= 97:
            measurements(E, pts, actions, sums, functions, best, show and E.order in (97, 103))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    run(parser.parse_args().example)
