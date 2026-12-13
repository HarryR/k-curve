"""Compare branch image and observable fibers on the same two-digit toy tree."""
from collections import Counter
from math import isqrt
from random import Random
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT / "notes/77_code"))
from two_level_trial import G, Curve, DIGITS, seed_orbits, POWERS
from draft import Frame


def refine(initial, moves):
    labels = list(initial)
    counts = [len(set(labels))]
    while True:
        classes = {}
        updated = []
        for i, label in enumerate(labels):
            key = (label, *(labels[move[i]] for move in moves))
            updated.append(classes.setdefault(key, len(classes)))
        if len(classes) == counts[-1]:
            return counts
        counts.append(len(classes))
        labels = updated


def check(p, compact):
    curve = Curve.toy(p,3)
    n = curve.order
    # Scalar indices here only enumerate the entire toy oracle. CF input is the signed point.
    points = [None]
    for _ in range(1,n):
        points.append(curve.add(points[-1], G))
    assert len(set(points)) == n and curve.add(points[-1],G) is None
    t = (1-curve.glv_lambda())%n
    units = [curve.scalar_ev(v) for v in POWERS]
    cf = [tuple(Frame.from_xy(curve,q).address()[:1]) if q else None for q in points]
    cm = [min(u*i%n for u in units) for i in range(n)]
    sign = [min(i, -i%n) for i in range(n)]
    if compact:
        moves = [[(t*i+d)%n for i in range(n)] for d in (0,1)]
        for name, labels in (("CF",cf),("sextic",cm)):
            sizes = refine(labels,moves)
            assert sizes[-1] == n
            print("refinement",n,name,sizes)
    reps = seed_orbits(curve,max(1,(isqrt(n)+3)//6),compact)
    tails = {curve.scalar_ev(v*z)*t*t % n for v in POWERS for z in reps}
    score(n,compact,t,units,tails,cf,cm,sign)
    if not compact:
        random_tails = set(Random(7800+n).sample(range(n),len(tails)))
        score(n,None,t,units,random_tails,cf,cm,sign)


def score(n,compact,t,units,tails,cf,cm,sign):
    suffix = {(q+t*d)%n for q in tails for d in DIGITS}
    for level, shape, centers in (("parent",suffix,list(DIGITS)),
                                  ("leaf",tails,[(d+t*e)%n for d in DIGITS for e in DIGITS])):
        stabs = [k for k,u in enumerate(units) if {u*a%n for a in shape}==shape]
        total = len(shape)*len(centers)
        scores = []
        for name,labels,centered in (("CF1",cf,False),("CF1 about H",cf,True),
                                     ("sextic",cm,False),("sextic about H",cm,True),
                                     ("sign about H",sign,True)):
            count = Counter(labels)
            compatible = 0
            for h in centers:
                observed = {labels[(q+(0 if centered else h))%n] for q in shape}
                compatible += sum(count[label] for label in observed)
            assert compatible >= total
            if centered and name.startswith(("sign","sextic")):
                orbit_stabilizes = (3 in stabs if name.startswith("sign") else len(stabs)==6)
                assert (compatible == total) == orbit_stabilizes
            scores.append((name,round(compatible/total,3)))
        print(n,{True:"compact",False:"spread",None:"random tails"}[compact],level,"stabilizer",stabs,
              "truth assignments",total,"compatible/true",scores)


if __name__=="__main__":
    for p in (127,1051):
        for compact in (True,False):
            check(p,compact)
