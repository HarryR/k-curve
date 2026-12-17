"""Exhaustive small-field audit. Run python3 -Werror -m notes.238_code.affine_check."""
from collections import defaultdict

from sympy import isprime, primerange

from draft import Curve, Eis, EisensteinCover, StarProfile
from draft.cm_transfer import CMTransfer
from draft.eisenstein import UNITS
from .landscape import readings


def covers():
    """One default model and mark per ordered pair of field size and prime order."""
    for p in primerange(129, 256):
        if p % 3 != 1:
            continue
        orders = {Curve.toy(p, b).order for b in range(1, p)}
        for q in sorted(orders):
            if q != p and q % 6 == 1 and isprime(q):
                cover = EisensteinCover.from_primes(p, q)
                E, F = cover.pair.curve, cover.pair.companion
                assert Curve.toy(p, E.b).order == q and Curve.toy(q, F.b).order == p
                yield cover


def affine_only(pair, point):
    """Apply the two default affine encoders independently, without tags."""
    E, F = pair.curve, pair.companion
    target, _ = CMTransfer(pair).encode(point)
    returned, _ = CMTransfer(pair, reverse=True).encode(F.add(target, target))
    return E.add(E.add(point, point), E.mul(-1, returned))


def degree(values, p):
    """Divided differences for a degree test only. No predictor is exported."""
    xs, ds = list(values), list(values.values())
    result = 0
    for j in range(1, len(xs)):
        ds = [(b-a)*pow(xs[i+j]-xs[i], -1, p) % p
              for i, (a, b) in enumerate(zip(ds, ds[1:]))]
        if ds[0]:
            result = j
    return result


def verify(cover):
    E, F = cover.pair.curve, cover.pair.companion
    p, q = E.p, E.order
    A, _ = cover.marks
    delta = next(d for d in range(2, p) if pow(d, (p-1)//2, p) == p-1)
    order = next(d for d in range(3, p+2, 2) if (p+1) % d == 0)
    # Each measurement sees only affine inputs. Indices below are verifier-only.
    points = [E.mul(i, A) for i in range(1, q)]
    assert None not in points and len(set(points)) == q-1
    profiles = [StarProfile.point(E, P) for P in points]
    markers = [tuple(readings(P, p, extension=(delta, order))) for P in points]
    deltas = [affine_only(cover.pair, P) for P in points]
    values = {}
    classes = defaultdict(list)
    h = [Eis(0)]
    matches = 0
    for i, P in enumerate(points, 1):
        incoming = cover.to_inner(Eis(i))
        returned = cover.to_outer(2*incoming.address)
        assert cover.points(returned.address)[1] == F.add(incoming.point, incoming.point)
        carry = (2*incoming.address-returned.address)/cover.pi
        assert carry.norm() in (0, 1) and E.lift(E.ev(carry)) == carry
        expected = E.mul(E.scalar_ev(carry), A)
        assert E.add(returned.point, expected) == E.add(P, P)
        h.append(carry)
        matches += deltas[i-1] == expected
        x, y = P
        ratio = E.ev(carry)*pow(x*y, -1, p) % p
        assert values.setdefault(y*y % p, ratio) == ratio
        classes[profiles[i-1]].append(i)
    assert len(values) == (q-1)//6

    def ambiguous(keys):
        groups = defaultdict(set)
        for key, carry in zip(keys, h[1:]):
            groups[key].add(carry)
        return sum(len(v) > 1 for v in groups.values())

    shared = [ids for ids in classes.values() if len(ids) > 1]
    # Test whether a common unit rotation of both affine lifts explains each tie.
    for ids in shared:
        assert len(ids) == 2
        left, right = (points[i-1] for i in ids)
        assert any(all(E.lift(x)*u == E.lift(y) for x, y in zip(left, right))
                   for u in UNITS)
    conflicts = [ids for ids in shared if len({h[i] for i in ids}) > 1]
    assert len(conflicts) == ambiguous(profiles)
    # If the source mark changes to [v]A, the same point's label becomes i/v.
    # Enumerate inverse multipliers, counting marks with no conflicting profile.
    clean = sum(all(len({h[i*u % q] for i in ids}) == 1 for ids in shared)
                for u in range(1, q))
    print(p, q, E.b, A, q-1, len(classes), len(shared), len(conflicts),
          clean, matches, ambiguous(deltas), (delta, order), ambiguous(markers),
          f'{degree(values, p)}/{len(values)-1}')
    if conflicts:
        ids = conflicts[0]
        print('  witness', profiles[ids[0]-1], [(points[i-1], h[i]) for i in ids])


if __name__ == '__main__':
    print('p q b mark finite profiles shared conflicts clean_marks CM_matches '
          'CM_conflicts (nonsquare,order) marker_conflicts degree/max')
    for fixture in covers():
        verify(fixture)
