"""Affine tangent readings versus nearest transfer on small marked covers.

Run python3 -Werror -m notes.144_code.tangent_map from the repository root.
"""
from collections import defaultdict
from unittest.mock import patch

from draft import Eis, EisensteinCover, SeededWalk


def readings(pair, P, G):
    """Tangent values at P, 2P, (1-phi)P, all divided by d(G)."""
    t, doubled = pair.tangent_labels(P, G)
    third, _ = pair.tangent_labels(pair.curve.tau(P), G)
    return t, doubled, third


def unpack(E, triple):
    """Recover the two invariant ratios and c. The identity is handled separately."""
    t, doubled, third = triple
    p = E.p
    inv = pow(t, -1, p)
    m = doubled*inv % p
    h = 3*third*inv*pow(1-E.beta, -1, p) % p
    denominator = 24*(h*m+h+3*m+1) % p
    c = 16*(2*h*m+2*h+3*m)*pow(denominator, -1, p) % p
    return m, h, c


def transfer(pair, P, G, correction):
    """Use only the affine point, marks and the calibrated toy table."""
    if P is None:
        return None
    triple = readings(pair, P, G)
    _, _, c = unpack(pair.curve, triple)
    a = triple[0]*correction[c] % pair.curve.p
    return pair.companion.mul(a, pair.generator)


def check(cover, *, same_ratio=None, squares=None):
    E, F = cover.pair.curve, cover.pair.companion
    G, S = cover.marks
    N, p = E.order, E.p
    # Ground truth is constructed from labeled addresses, never inferred
    # from a bare point. One full walk here is toy-scale calibration.
    labels = [cover.pair.transfer_label(k) for k in range(N)]
    assert labels[0] == 0 and labels[1] == 1
    calibration = {}
    by_t, by_pair, by_m = (defaultdict(set) for _ in range(3))
    records = {}
    P = None
    for k, a in enumerate(labels):
        if k:
            triple = readings(cover.pair, P, G)
            t, doubled, _ = triple
            m, h, c = unpack(E, triple)
            x, y = P
            assert c == (1-3*E.b*pow(y, -2, p)) % p
            assert m == 2*(4-3*c*c)*pow(3*c-2, -2, p) % p
            assert h == (3*c-2)*(c+2)*pow(2-c, -2, p) % p
            scale = a*pow(t, -1, p) % p
            by_t[t].add(a)
            by_pair[t, doubled].add(a)
            by_m[m].add(scale)
            assert calibration.setdefault(c, scale) == scale
            records[k] = triple, m, h, c, scale
        P = E.add(P, G)
    assert P is None and len(calibration) == (N-1)//6
    # Each horizontal row of the centered source cell contributes exactly
    # one nonzero +G correction, at its right endpoint.
    rows = len({(Eis(k) % cover.rho).b for k in range(N)})
    assert rows == sum(labels[(k+1) % N] != (a+1) % p for k, a in enumerate(labels))
    # Independent geometric rounding supplies expected outputs for testing only.
    expected = []
    for k in range(N):
        site, _ = cover.pair.project_address(Eis(k))
        assert labels[k] == E.ev(site)
        expected.append(F.mul(E.ev(site), S))
    # Test affine queries with the calibrated orbit table as the only lookup.
    P = None
    with patch.object(E, 'mul', side_effect=AssertionError('outer multiplication')), \
         patch.object(E, 'scalar_ev', side_effect=AssertionError('outer label')), \
         patch.object(cover.pair, 'transfer_label', side_effect=AssertionError('label lookup')), \
         patch.object(E, 'all_points', side_effect=AssertionError('point scan')):
        for target in expected:
            assert transfer(cover.pair, P, G, calibration) == target
            P = E.add(P, G)

    print(f'{N} -> {p}: {N} transfers, {len(calibration)} corrections, {N-rows} unit increments')
    for key, groups in [('t', by_t), ('(t,t2)', by_pair), ('m', by_m)]:
        print(f'  {key}: {len(groups)} readings, {sum(len(v)>1 for v in groups.values())} ambiguous')

    if same_ratio:
        i, j = same_ratio
        assert records[i][1] == records[j][1] and records[i][2] != records[j][2]
        ratio = records[j][-1]*pow(records[i][-1], -1, p) % p
        assert pow(ratio, (p-1)//6, p) != 1
        print('  same doubling ratio', same_ratio, 'correction ratio', ratio)
    if squares:
        triple = records[squares][0]
        ref = records[1][0]
        values = tuple(u*pow(v, -1, p) % p for u, v in zip(triple, ref))
        assert all(pow(v, (p-1)//2, p) == 1 for v in values)
        assert pow(labels[squares], (p-1)//2, p) == p-1
        print('  squares', values, 'nonsquare target', labels[squares])
    if N == 97:
        assert records[5][3:] == records[14][3:] == (75, 16)
        assert records[14][0][0] == 22 and labels[14] == 36
        assert transfer(cover.pair, (25, 67), G, calibration) == (82, 92)
    if N == 43:
        assert records[2][0][:2] == records[5][0][:2] == (20, 6)
        assert (labels[2], labels[5]) == (2, 4)


if __name__ == '__main__':
    check(SeededWalk(3).cover, same_ratio=(1, 7), squares=13)
    check(EisensteinCover.from_primes(1483, 1447), same_ratio=(2, 47), squares=3)
    check(EisensteinCover.from_pi(Eis(9, 29)), squares=27)
    check(EisensteinCover.from_primes(31, 43))
