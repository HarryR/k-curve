"""Run python3 -Werror -m notes.230_code.scale. All inputs locally generated."""
from collections import defaultdict
from random import Random
from sympy import sqrt_mod
from draft import BN254, BLS12_381, Curve, StarProfile, ToyPairing
from draft.family import SEEDS
from draft.parameters import CURVES


def trace(T, point):
    z = T.pair(T.EC.embed(point), T.G2)
    total = z.F.zero()
    for _ in range(T.k):
        total += z
        z = z**T.EC.base.p
    assert not any(total.c[1:])
    return total.c[0]


def exhaustive(label, T):
    E = T.EC.base
    G = T.EC.to_base(T.G1)
    first, collisions = {}, defaultdict(list)
    P = G
    for _ in range(1,T.r):
        h = StarProfile.point(E,P)
        if h in first:
            collisions[h].append(P)
        else:
            first[h] = P
        P = E.add(P,G)
    assert P is None
    unresolved = 0
    for h, others in collisions.items():
        group = [first[h], *others]
        assert set(group) <= set(h.points(E))
        unresolved += len(group) - len({trace(T,P) for P in group})
    print(label,E.p,T.r-1,len(first),len(collisions),unresolved,flush=True)


def subgroup_mark(E,r):
    h, rem = divmod(E.order,r)
    assert not rem
    for x in range(E.p):
        y = sqrt_mod(x**3+E.b,E.p)
        if y is not None:
            P = E.mul(h,(x,int(y)))
            if P is not None:
                return P


def sample(name,E,r,G,n=128):
    assert E.on_curve(G) and G is not None and E.mul(r,G) is None
    rng = Random(230)
    seen = {1}
    counts = defaultdict(int)
    while len(seen)<n:
        seen.add(rng.randrange(1,r))
    for a in sorted(seen):
        P = E.mul(a,G)
        profile = StarProfile.point(E,P)
        matches = profile.points(E)
        assert P in matches
        counts[len(matches)] += 1
    print(name,n,dict(counts),flush=True)


def main():
    for b in (3,15):
        exhaustive(f'control b={b}', ToyPairing(Curve.toy(199,b),211))
    for f in (BN254,BLS12_381):
        for u in ToyPairing.seeds(f,7):
            if f.subgroup_order(u) > 241:
                exhaustive(f'{f.name} {u}',ToyPairing.from_family(f,u))
    for name, params in CURVES.items():
        E = Curve.named(name)
        sample(name,E,E.order,E.generator().xy())
        c = params['companion']
        other = Curve.j0(E.order,c['b'])
        assert other.order == E.p
        sample(name+' companion',other,E.p,(c['Gx'],c['Gy']))
    for f in (BN254,BLS12_381):
        u = SEEDS[f.name]
        E,r = f.curve(u),f.subgroup_order(u)
        sample(f.name,E,r,subgroup_mark(E,r))


if __name__ == '__main__':
    main()
