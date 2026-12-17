"""Exact collision counts for the small fields of note 238. No per-query decoder."""
from collections import Counter, defaultdict

from draft import Curve, Eis, EisensteinCover, StarProfile
from draft.eisenstein import UNITS
from .affine_check import covers
from .affine_locus import collision_pairs


def roots(p, exponent):
    out = defaultdict(list)
    for x in range(1, p):
        out[pow(x, exponent, p)].append(x)
    return out


def candidate_pairs(E, squares, cubes, lifts):
    """One affine pair per norm-preserving ratio, up to simultaneous signed CM."""
    p, b = E.p, E.b
    for a in range(2, p):
        if a >= pow(a, -1, p):
            continue
        s = b*(1+a)*pow(a, -2, p) % p
        if s not in cubes or (s+b) % p not in squares:
            continue
        x, y = cubes[s][0], squares[(s+b) % p][0]
        X, Y = a*x % p, a*y % p
        u, v, U, V = (lifts[t] for t in (x, y, X, Y))
        if u.norm() == U.norm() and u*V == U*v:
            yield a, (x, y), (X, Y)


def audit(base):
    E = base.pair.curve
    p, q = E.p, E.order
    squares, cubes = roots(p, 2), roots(p, 3)
    lifts = [E.lift(i) for i in range(p)]
    for unit in UNITS:
        assert all(lifts[i*E.ev(unit) % p] == unit*lifts[i] for i in range(p))
    h = [(2*(Eis(i) % base.rho)).round_div(base.pi) for i in range(q)]
    assert set(h) <= set(UNITS) | {Eis(0)}
    for unit in UNITS:
        assert all(h[i*E.scalar_ev(unit) % q] == unit*h[i] for i in range(q))
    results = Counter()
    models = sorted({E.b*pow(t, 6, p) % p for t in range(1, p)})
    assert len(models) == (p-1)//6
    assert set(models) == {b for b in range(1, p) if Curve.toy(p, b).order == q}
    for b in models:
        cover = EisensteinCover.from_pi(base.pi, constants=(b, base.pair.companion.b))
        curve, A = cover.pair.curve, cover.marks[0]
        predicted = collision_pairs(p, b)
        pairs = list(candidate_pairs(curve, squares, cubes, lifts))
        # Independent verification from all actual profiles and known toy labels.
        groups = defaultdict(list)
        labels = {}
        for i in range(1, q):
            point = curve.mul(i, A)
            labels[point] = i
            groups[StarProfile.point(curve, point)].append(i)
        assert len(labels) == q-1 and max(map(len, groups.values())) <= 2
        shared = [ids for ids in groups.values() if len(ids) == 2]
        predicted_ids = {frozenset((labels[P], labels[Q])) for P, Q in predicted}
        assert predicted_ids == {frozenset(ids) for ids in shared}
        # Every pair can disagree under at least one source mark.
        for i, j in shared:
            assert any(h[u*i % q] != h[u*j % q] for u in range(1, q))
        assert len(groups) == q-1-6*len(pairs)
        unit_count = sum(pow(a, 6, p) == 1 for a, _, _ in pairs)
        assert unit_count == int((-3*b*b) % p in cubes and (-2*b) % p in squares)
        representatives = [(labels[P], labels[Q]) for _, P, Q in pairs]
        expanded = {frozenset((i*t % q, j*t % q)) for i, j in representatives
                    for t in map(curve.scalar_ev, UNITS)}
        assert len(set().union(*expanded)) == 12*len(pairs)
        assert expanded == {frozenset(ids) for ids in shared}
        # u is the inverse multiplier of the new mark relative to A.
        def conflicts(u):
            return 6*sum(h[u*i % q] != h[u*j % q] for i, j in representatives)

        for u in range(1, q):
            assert conflicts(u) == sum(h[u*i % q] != h[u*j % q] for i, j in shared)
        results[len(groups), conflicts(1)] += 1
        if b == E.b or len(pairs) > 1:
            print(' default' if b == E.b else ' extra', p, q, b, A,
                  'ratios', [a for a, _, _ in pairs], 'mark histogram',
                  dict(sorted(Counter(conflicts(u) for u in range(1, q)).items())))
            for i, j in representatives:
                agree = Counter(h[u*i % q] for u in range(1, q) if h[u*i % q] == h[u*j % q])
                assert len({agree[t] for t in UNITS}) == 1
                print('  labels', i, j, 'zero agrees', agree[Eis(0)],
                      'per unit', agree[Eis(1)])
    print('p,q', p, q, '(profiles, ambiguous): model count', dict(sorted(results.items())))
    return results


if __name__ == '__main__':
    total = Counter()
    for fixture in covers():
        total.update(audit(fixture))
    print(sum(total.values()), 'models checked')
