"""Run python3 -Werror -m notes.190_code.tours from the repository root."""
from math import gcd

from draft import (Curve, Eis, EisensteinCover, Motion, SeededWalk,
                   SexticQuotient, SexticTour, W)
from draft.k1_phase import FACTORS

TAU,H = 1-W,Eis(6,3)


def check(E,G,factors=None):
    Q = SexticQuotient(E)
    n = E.order
    rows = []
    for command,update in ((2,Q.double),(TAU,Q.tau),(H,Q.H)):
        T = SexticTour.for_step(E,command,factors)
        rows.append((T.cycles,T.laps,T.handoff))
        s = Q.start(G)
        P = G
        for _ in range(5):
            s = update(s)
            P = E.mul(T.multiplier,P)
            assert Q.read(s) == Q.read(Q.start(P))
        for steps in (-T.period-1,-1,0,1,T.period,T.period*T.laps+3):
            assert T.at(G,steps) == E.mul(pow(T.multiplier,steps,n),G)
        assert T.at(G,T.period*T.laps) == G
        if factors is None:
            pts = [E.mul(i,G) for i in range(1,n)]
            labels = {P:Q.read(Q.start(P)) for P in pts}
            assert len(set(labels.values())) == (n-1)//6
            edges = {}
            for P in pts:
                nxt = E.mul(T.multiplier,P)
                dest = Q.read(update(Q.start(P)))
                assert labels[nxt] == dest == edges.setdefault(labels[P],dest)
            remaining = set(edges)
            count = 0
            while remaining:
                r = start = next(iter(remaining))
                for _ in range(T.period):
                    remaining.remove(r)
                    r = edges[r]
                assert r == start
                count += 1
            assert count == T.cycles
            lap = [T.at(G,i) for i in range(T.period)]
            assert len(set(map(labels.get,lap))) == T.period
            P = G
            seen = set()
            for i in range(T.period*T.laps):
                j,k = T.split(i)
                assert P == Motion(E,(-W)**k)(lap[j])
                seen.add(P)
                P = E.mul(T.multiplier,P)
            assert P == G and len(seen) == T.period*T.laps
    t = SexticTour.for_step(E,TAU,factors)
    h = SexticTour.for_step(E,H,factors)
    assert h.period == t.period//gcd(3,t.period)
    return rows


if __name__ == '__main__':
    assert H == W*TAU**3
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            print(E.order,check(E,G))
            for a in range(1,E.order):
                T = SexticTour.for_step(E,a)
                P = G
                for i in range(1,E.order):
                    P = E.mul(a,P)
                    if P == G:
                        break
                assert i == T.period*T.laps
    for name,(outer,inner) in FACTORS.items():
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        print(name,'outer',check(C.pair.curve,C.marks[0],outer))
        print(name,'inner (native CM)',check(C.pair.companion,C.marks[1],inner))
