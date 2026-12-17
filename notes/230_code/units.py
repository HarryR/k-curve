"""Check the unit-scaling locus of the four Hurwitz readings."""
from collections import defaultdict
from sympy import sqrt_mod
from sympy.polys.domains import ZZ
from sympy.polys.galoistools import gf_factor

from draft import BN254, BLS12_381, Curve, StarProfile, eis_gcd
from draft.family import SEEDS
from draft.parameters import CURVES


def check(label, E, r):
    p,b = E.p,E.b
    groups = defaultdict(list)
    # Roots of X^6 + 3b^2. Use the same polynomial backend as StarProfile.
    _, factors = gf_factor([1,0,0,0,0,0,3*b*b % p],p,ZZ)
    for f,_ in factors:
        if len(f) != 2:
            continue
        x = -int(f[1]) % p
        for y in sqrt_mod(x**3+b,p,all_roots=True):
            P = x,int(y)
            assert E.on_curve(P)
            groups[StarProfile.point(E,P)].append(P)
    points = [P for group in groups.values() for P in group]
    exists = pow(-3*b*b,(p-1)//3,p)==1 and pow(-2*b,(p-1)//2,p)==1
    assert len(points) == 12*int(exists)
    primitive = sum(eis_gcd(E.lift(x),E.lift(y)).norm()==1 for x,y in points)
    pairs = [g for g in groups.values() if len(g)==2]
    for g in pairs:
        assert set(g) <= set(StarProfile.point(E,g[0]).points(E))
    inside = sum(all(E.mul(r,P) is None for P in g) for g in pairs)
    print(label, 'affine',len(points),'primitive',primitive,'pairs',len(pairs),'subgroup pairs',inside)
    return pairs


if __name__ == '__main__':
    for p,b in [(7,3),(79,3),(199,3),(199,15)]:
        E = Curve.toy(p,b)
        check((p,b), E,E.order)
    for name,c in CURVES.items():
        check(name,Curve.named(name),c['n'])
        check(name+' companion',Curve.j0(c['n'],c['companion']['b']),c['p'])
    for f in (BN254,BLS12_381):
        u = SEEDS[f.name]
        check(f.name,f.curve(u),f.subgroup_order(u))
