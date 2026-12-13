"""Test two oriented local frame digits against independent finite quartet edges."""
from itertools import combinations, product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
for folder in (ROOT, ROOT/"notes/55_code", ROOT/"notes/75_code"):
    sys.path.insert(0, str(folder))

from draft import Curve, Eis, Frame
from draft.eis_canon import IDENTITY_FOLD, fold_step
from draft.eisenstein import ONE, TAU, W, ZERO
from partial_phase import sextic_prefix_mask
from sextic_relations import solutions
from translated_fold import difference_order, fold, reduce_point
from denominator_orders import valuation
from e3_lift import add, neg, raw_add

G = (ONE, Eis(2), ONE)


def residue(a, b):
    assert b != ZERO
    while TAU.divides(b):
        assert TAU.divides(a)
        a,b = a/TAU,b/TAU
    return (a.a+a.b)*pow((b.a+b.b)%3,-1,3)%3


def tangent(seed):
    a,d,c = seed
    return residue(-a*c,d)


def ordinate(point):
    _,d,c = point
    return residue(d,c**3)


def rotate_lift(q, k):
    a,d,c = q
    return W**(k%3)*a, (-1)**k*d, c


def multiple(k):
    q = None
    for _ in range(abs(k)):
        q = add(q,G)
    return neg(q) if k < 0 else q


def cm_point(a,b):
    u,v,c = multiple(b)
    return add(multiple(a),(W*u,v,c))


def local_check(seeds):
    offsets = (G,add(G,G),neg(add(G,G)))
    cases = 0
    for seed in seeds:
        for phase in range(6):
            s = rotate_lift(seed,phase)
            q = s
            for i in range(1,4):
                q = fold(*q,3)
                a,d,c = q
                assert residue(-a*c,TAU**i*d) == tangent(s)
                for h in offsets:
                    u,_,f = h
                    endpoint = raw_add(h,q)
                    ex,_,ec = endpoint
                    actual = residue(ex*f**2-u*ec**2,TAU**i*ec**2*f**2)
                    assert ordinate(endpoint) == ordinate(h)
                    assert actual == 2*ordinate(h)*tangent(s)%3 == tangent(h)*tangent(s)%3
                    cases += 1
    return cases


def rotate(curve,q,k):
    for _ in range(k%6):
        x,y = curve.phi(q)
        q = x,-y%curve.p
    return q


def orbit(curve,q):
    return frozenset(rotate(curve,q,k) for k in range(6)) if q else frozenset({None})


def masks_from_edges(curve,refs,observations):
    masks = {}
    for (i,j),label in observations.items():
        masks[i,j] = tuple(k for k in range(6)
                           if orbit(curve,curve.add(refs[i],rotate(curve,refs[j],k))) == label)
    return masks


def relative_sign(labels):
    return (-1)**((labels[1]-labels[0])%2)


def check_prefix_windows():
    # First differing digit controls the group difference even with unequal tails.
    words = list(product((-1,0,1), repeat=3))
    digit = {-1:neg(G), 0:None, 1:G}
    points = {}
    for i,word in enumerate(words):
        q = G if i%2 == 0 else raw_add(G,G)
        for d in reversed(word):
            folded = fold(*q,3) if q else None
            q = raw_add(digit[d],folded)
        points[word] = q
    for left,right in combinations(words,2):
        expected = next(j for j in range(len(left)) if left[j]!=right[j])
        a,d,c = raw_add(points[left],neg(points[right]))
        depth = valuation(a*c,TAU)-valuation(d,TAU)
        assert expected == depth
    print("first-differing-digit checks",len(words)*(len(words)-1)//2)


def check():
    curve = Curve.toy(79,3)
    seed, alias = cm_point(-2,-5), cm_point(1,6)
    h,s = reduce_point(curve,G), reduce_point(curve,seed)
    assert s == reduce_point(curve,alias) and tangent(seed) == -tangent(alias)%3
    # Conjugate CM marking of the Note 55 quartet. A=H and B=S.
    ell = curve.order
    w = curve.glv_lambda()**2 % ell
    refs = (h,s,curve.mul(2*w%ell,h),curve.mul(-2*pow(1-w,-1,ell)%ell,h))
    assert curve.mul(2,s) == curve.mul(w**2*(1-w)%ell,h)
    observations = {edge:orbit(curve,curve.add(refs[edge[0]],refs[edge[1]]))
                    for edge in combinations(range(4),2)}
    masks = masks_from_edges(curve,refs,observations)
    full = solutions(4,masks)
    partial = {e:m for e,m in masks.items() if e != (2,3)}
    five = solutions(4,partial)
    assert full == [(0,0,0,0)] and five == [*full,(0,5,0,5)]

    parity_masks = {e:{k%2 for k in m} for e,m in masks.items()}
    coarse = [(0,*v) for v in product(range(2),repeat=3)]
    coarse = [v for v in coarse if all((v[j]-v[i])%2 in m for (i,j),m in parity_masks.items())]
    assert {relative_sign(v) for v in coarse} == {-1,1}

    word = Frame.from_xy(curve,refs[3]).address()
    assert len(word)>1
    prefix = fold_step(IDENTITY_FOLD,word[0])
    cone = sextic_prefix_mask(curve,prefix,refs[3])
    assert set(cone) == {0,1} and [v for v in five if v[3] in cone] == full
    free = [tuple((a+k)%6 for a in v) for v in five for k in range(6)]
    assert {relative_sign(v) for v in free if v[3] in cone} == {-1,1}

    # Re-mark both registered orbit references independently. Every inferred
    # physical displacement must survive a change of representative and gauge.
    digit = 2*ordinate(G)*tangent(seed)%3
    for hshift,sshift in product(range(6),repeat=2):
        changed = (rotate(curve,h,hshift),rotate(curve,s,sshift),*refs[2:])
        sols = solutions(4,masks_from_edges(curve,changed,observations))
        base = 2*ordinate(rotate_lift(G,hshift))*tangent(rotate_lift(seed,sshift))
        assert {base*relative_sign(v)%3 for v in sols} == {digit}

    # Hide each of the six possible seed phases against the SAME references.
    # Only the six observed edge orbits change. No endpoint participates.
    for hidden in range(6):
        planted = (h,rotate(curve,s,hidden),*refs[2:])
        data = {e:orbit(curve,curve.add(planted[e[0]],planted[e[1]])) for e in observations}
        inferred = solutions(4,masks_from_edges(curve,refs,data))
        assert {digit*relative_sign(v)%3 for v in inferred} == {digit*(-1)**hidden%3}

    # A competing center with the SAME first orientation as G. At the
    # boundary, the projected digit predicts exactly which shell rejects.
    competitor = neg(add(G,G))
    assert ordinate(competitor) == ordinate(G) != ordinate(add(G,G))
    u,_,f = competitor
    gap_digit = residue(u-f**2,TAU**2*f**2)
    v = (W**2*G[0],G[1],G[2])
    same_center = v
    for _ in range(2):
        same_center = fold(*same_center,3)
    a,d,c = add(G,same_center)
    assert a*competitor[2]**2 == competitor[0]*c**2
    assert d*competitor[2]**3 == competitor[1]*c**3
    for candidate in (seed,alias,neg(seed)):
        q = candidate
        for _ in range(2):
            q = fold(*q,3)
        ex,_,ec = raw_add(G,q)
        excludes = difference_order(ex,ec**2,competitor) > 2
        assert excludes == (2*ordinate(G)*tangent(candidate)%3 == gap_digit)
        assert excludes == (tangent(candidate) == tangent(v))
        print("seed digit, displacement, competitor digit, excludes",
              tangent(candidate),2*ordinate(G)*tangent(candidate)%3,gap_digit,excludes)
    print("six-edge solutions",full,"five-edge solutions",five,"D cone",cone)
    print("parity projected before solving",sorted({relative_sign(v) for v in coarse}))
    print("exact signed endpoint checks",local_check((G,add(G,G),seed,alias)))


if __name__ == '__main__':
    check()
    check_prefix_windows()
