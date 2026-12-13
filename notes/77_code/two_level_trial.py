"""Two-digit branch-label experiment on three fixed, fully enumerated toy curves."""
from collections import Counter, defaultdict
from itertools import product
from math import comb, isqrt
from random import Random
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import Curve, Eis
from draft.eisenstein import TAU, W, ZERO

DIGITS = (0, 1, -1)
WORDS = frozenset(product(DIGITS, repeat=2))
HEAD = {(d,e): d + TAU*e for d,e in WORDS}
ANCHORS = (ZERO, W, -W)
UNIT = -W
POWERS = tuple(UNIT**k for k in range(6))
G = (1,2)


def signed(x):
    return (x+1)%3-1


def digits(z):
    return tuple(signed(v) for v in z.to_tau())


def transport(mark, phase, anchor):
    a,b = mark
    sign = (-1)**phase
    h,k = digits(anchor)
    return signed(h+sign*a), signed(k+sign*(b-phase*a))


def neg(E,p):
    return (p[0],-p[1]%E.p) if p else None


def orbit(E,p):
    if p is None:
        return None,0
    values = [p]
    for _ in range(5):
        values.append(neg(E,E.phi(values[-1])))
    canonical = min(values)
    return canonical, (-values.index(canonical))%6


def seed_orbits(E, count, compact):
    if compact:
        # The first complete nonzero CM orbits in increasing norm.
        bound = isqrt(E.order)+1
        pool = sorted((Eis(a,b) for a,b in product(range(-bound,bound+1),repeat=2)
                       if a or b), key=lambda z:(z.norm(),z.a,z.b))
    else:
        scalars = list(range(1,E.order))
        Random(7700+E.order).shuffle(scalars)
        pool = (Eis(*E.glv_reduce(k)) for k in scalars)
    used = set()
    result = []
    for z in pool:
        labels = {E.scalar_ev(v*z) for v in POWERS}
        if len(labels)!=6 or labels & used:
            continue
        used.update(labels)
        result.append(z)
        if len(result)==count:
            return result
    raise AssertionError("fixture exhausted")


def squared_difference_bound_scaled(reps):
    # Every possible difference (endpoint minus matched shifted reference)
    # has absolute value <= 4 sqrt(M) + sqrt(7) + 1. Round upwards.
    scale = 1024
    def upper(k):
        return isqrt(k*scale**2-1)+1
    cap = 4*upper(max(z.norm() for z in reps)) + upper(7) + scale
    return cap**2


def observations(E,reps):
    register = {}
    points = set()
    for z in reps:
        p = E.mul(E.scalar_ev(z),G)
        key,phase = orbit(E,p)
        ref = POWERS[-phase%6]*z
        assert transport(digits(ref),phase,ZERO)==digits(z)
        register[key] = ref
        for _ in range(6):
            points.add(p)
            p = neg(E,E.phi(p))
    return register, points


def prediction(E,q,register,shifts):
    for probe,(anchor,negative) in enumerate(shifts,1):
        r = E.add(q,negative) if negative else q
        key,phase = orbit(E,r)
        if key in register:
            reference = register[key]
            mark = digits(reference)
            same_sign = {transport(mark,j,anchor) for j in range(phase%2,6,2)}
            return transport(mark,phase,anchor),same_sign,probe,anchor+POWERS[phase]*reference
    return None,WORDS,len(shifts),None


def wrap_candidates(E,reps):
    # Any two lifts of the same toy point differ by a multiple of the
    # annihilator. Restrict enumeration to points already matched to a known
    # shifted sample. This comparator requires the reference's full coefficient.
    limit = squared_difference_bound_scaled(reps)//(1024**2*E.order)
    radius = isqrt(4*limit//3)
    return [E.annihilator()*Eis(a,b)
            for a,b in product(range(-radius,radius+1),repeat=2)
            if Eis(a,b).norm()<=limit]


def disk_mask(gamma,wraps,max_norm):
    if gamma is None:
        return WORDS
    kept = set()
    for wrap in wraps:
        lift = gamma+wrap
        word = digits(lift)
        tail = (lift-HEAD[word])/(TAU**2)
        if tail.norm()<=max_norm:
            kept.add(word)
    return kept


def benchmark(p,compact):
    E = Curve.j0(p,3)
    n = E.order
    reps = seed_orbits(E,max(1,(isqrt(n)+3)//6),compact)
    register,seeds = observations(E,reps)
    m = len(seeds)
    wraps = wrap_candidates(E,reps)
    approved = wraps == [ZERO]
    max_norm = max(z.norm() for z in reps)
    shifts = [(h,neg(E,E.mul(E.scalar_ev(h),G))) for h in ANCHORS]
    centers = {w:E.mul(E.scalar_ev(z),G) for w,z in HEAD.items()}
    tails = {E.tau(E.tau(q)) for q in seeds}

    # Predict from signed targets before producing any endpoint labels.
    reports = {}
    q = None
    for _ in range(n):
        reports[q] = prediction(E,q,register,shifts)
        q = E.add(q,G)
    assert len(reports) == n

    # Independent forward oracle and comparison tables.
    truth = defaultdict(set)
    for w,center in centers.items():
        for tail in tails:
            truth[E.add(center,tail)].add(w)

    # Same marks and reach as the online orbit test, materialized directly.
    explicit = {}
    for h,_ in reversed(shifts):
        for z in reps:
            for v in POWERS:
                lift = h+v*z
                q = E.mul(E.scalar_ev(lift),G)
                explicit[q] = digits(lift)

    # Group-invariant shared suffix baseline: one suffix table, three probes.
    tG = E.tau(G)
    suffix = defaultdict(set)
    for e in DIGITS:
        off = E.mul(e,tG)
        for tail in tails:
            suffix[E.add(off,tail)].add(e)
    stats = Counter()
    for q,(predicted,parity,probes,gamma) in reports.items():
        expected = truth.get(q,set())
        disk = disk_mask(gamma,wraps,max_norm)
        assert expected <= disk
        stats["disk_checks"] += len(disk)
        stats["disk_probes"] += probes
        stats["disk_single"] += bool(expected) and len(disk)==1
        stats["disk_split"] += bool(expected) and len({a for a,b in disk})<3
        assert predicted == explicit.get(q)
        stats['multilabel'] += len(expected)>1
        matches = predicted is not None
        if matches:
            stats['raw_wrong'] += bool(expected-{predicted})
            if expected:
                stats['covered_matches'] += 1
                stats['off_seed_matches'] += q not in seeds
                stats['parity_leaf'] += len(parity)==1
                assert len({a for a,b in parity})==1 and predicted in parity
        if approved and matches:
            surviving = (predicted,)
            assert not (expected-{predicted})
        else:
            surviving = WORDS
        stats['frame_probes'] += probes if approved else 0
        stats['checks'] += len(surviving)
        verified = {w for w in surviving if E.add(q,neg(E,centers[w])) in tails}
        assert verified == expected
        baseline = {(d,e) for d in DIGITS
                    for e in suffix.get(E.add(q,neg(E,centers[d,0])),())}
        assert baseline==expected

    scalars = {E.scalar_ev(v*z) for z in reps for v in POWERS}
    diff = Counter((a-b)%n for a in scalars for b in scalars if a!=b)
    delta = E.scalar_ev(TAU**2)
    actual_overlap = diff[pow(delta,-1,n)]
    pair = [set(q for q,ws in truth.items() if (d,0) in ws) for d in (0,1)]
    assert len(set.intersection(*pair))==actual_overlap
    prob0 = (comb(n-m,m)+comb(n-m-1,m-1))/comb(n,m)
    print(f'n={n} {"compact" if compact else "spread"} m={m} certified={approved}'
          f' covered={len(truth)} multi={stats["multilabel"]} orbit_holdout={len(truth.keys()-seeds)}'
          f' raw_routed={stats["covered_matches"]} raw_off_seed={stats["off_seed_matches"]}'
          f' raw_wrong={stats["raw_wrong"]} parity_single={stats["parity_leaf"]}')
    print(f'  matched support={len(explicit)} orbit_entries={len(register)} suffix_entries={len(suffix)}'
          f' mean probes orbit={stats["frame_probes"]/n:.3f} verify={stats["checks"]/n:.3f}'
          f' leaf_pair_overlap={actual_overlap} P0_uniform={prob0:.3f} P0_shape={1-len(diff)/(n-1):.3f}')
    print(f'  compatible-lift control lifts_per_hit={len(wraps)} covered_root_split={stats["disk_split"]}'
          f' covered_single={stats["disk_single"]} mean orbit+checks='
          f'{stats["disk_probes"]/n:.3f}+{stats["disk_checks"]/n:.3f}')
    return stats


if __name__ == '__main__':
    for prime in (127,1051,10099):
        for compact in (True,False):
            benchmark(prime,compact)
