"""Exercise the paired relation corpus. Run with python3 -m notes.feature_extractors.relation_demo."""
from collections import Counter
from itertools import combinations

from draft import Curve
from . import columns, matrix
from .relations import Construction, cross_edges, expand, family, family_row, observe_edges, phase_agreement

FORWARD = ('tau(P)', 'rho(P)')
NEXT = ('rho(P)', 'sig(P)')
FRAME = ('relative_frames',)


def check_translated_edges(curve):
    g = (1, 2)
    steps = [Construction(f'{op}(P)', op, ('P',)) for op in ('tau', 'rho', 'sig')]
    counts = Counter()
    point_prefixes, scalar_prefixes = Counter(), Counter()
    for k in range(1, curve.order):
        p = curve.mul(k, g)
        f = family(curve, g, {'P': (p, k)}, steps)
        points = observe_edges(f, 'point', edges=[FORWARD, NEXT], views=FRAME)
        scalars = observe_edges(f, 'scalar', edges=[FORWARD, NEXT], views=FRAME)
        assert points.displacements[FORWARD] == points.displacements[NEXT] == p
        assert scalars.displacements[FORWARD] == scalars.displacements[NEXT] == k
        a, b, row = next(cross_edges(points, scalars, pairs=[(FORWARD, NEXT)],
                                     comparisons={'phase': phase_agreement}))
        assert (a, b) == (FORWARD, NEXT)
        agreement = row.values['joint.phase']
        counts['compared'] += agreement is not None
        counts['same phase'] += agreement == 1
        counts['same prefix length'] += bool(row.values['equal.relative_frames.shared_prefix'])
        point_prefixes[row.values['left.relative_frames.shared_prefix']] += 1
        scalar_prefixes[row.values['right.relative_frames.shared_prefix']] += 1
    # All different-seed assignments preserve both edge names and both marginals.
    counts['different-seed prefix matches'] = (
        sum(n * scalar_prefixes[j] for j, n in point_prefixes.items()) - counts['same prefix length'])
    counts['different-seed pairs'] = (curve.order - 1) * (curve.order - 2)
    return counts


def check_composition():
    curve = Curve.toy(7, 3)
    g = (1, 2)
    # Distinct labels for equal outputs must survive. tau(P) + phi(P) = P.
    steps = [*expand('P', 'Q'), *expand('Q'),
             Construction('rejoined', 'add', ('tau(P)', 'phi(P)')),
             Construction('zero', 'sub', ('P', 'rejoined'))]
    f = family(curve, g, {'P': (g, 1), 'Q': (curve.mul(2, g), 2)}, steps)
    assert f.vertices['rejoined'].point == f.vertices['P'].point
    assert f.vertices['rejoined'].construction.parents == ('tau(P)', 'phi(P)')
    assert f.vertices['zero'].point is None and f.vertices['zero'].scalar == 0
    pts = observe_edges(f, 'point', views=FRAME)
    sc = observe_edges(f, 'scalar', views=FRAME)
    assert pts.rows.keys() == sc.rows.keys() == set(combinations(f.vertices, 2))
    # Check the full Cartesian product on a small selection, including a reversed edge.
    edges = [FORWARD, NEXT, NEXT[::-1], ('P','zero')]
    p4 = observe_edges(f, 'point', edges=edges, views=FRAME)
    s4 = observe_edges(f, 'scalar', edges=edges, views=FRAME)
    joined = list(cross_edges(p4, s4, comparisons={'phase': phase_agreement}))
    assert len({(a,b) for a,b,_ in joined}) == len(edges)**2
    assert joined[-1][2].values['joint.phase'] is None
    import xgboost as xgb
    rows = [entry[2] for entry in joined]
    schema = columns(rows)
    dataset = xgb.DMatrix(matrix(rows,schema),feature_names=schema,nthread=1)
    assert dataset.num_row() == len(edges)**2
    wide = family_row(p4, s4, comparisons={'phase': phase_agreement})
    wide_schema = columns([wide])
    assert sum(k.startswith('cross.') and k.endswith('.joint.phase') for k in wide_schema) == len(edges)**2
    assert xgb.DMatrix(matrix([wide],wide_schema),feature_names=wide_schema,nthread=1).num_row() == 1
    print('named vertices',len(f.vertices),'directed edges in declared order per side',len(pts.rows))


if __name__ == '__main__':
    check_composition()
    for p in (79, 127):
        curve = Curve.toy(p, 3)
        print('group order', curve.order, dict(check_translated_edges(curve)))
