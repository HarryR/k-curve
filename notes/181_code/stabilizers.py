"""Run python3 -Werror -m notes.181_code.stabilizers from the project root."""
from collections import Counter
from draft import (AffineJet, CoordinateResponse, Curve, EisensteinCover,
                   Motion, SeededWalk)
from draft.eisenstein import UNITS, ONE
from draft.k1_phase import FACTORS

groups = {"x": (ONE,-ONE), "y": tuple(UNITS[:3]), "x3": tuple(UNITS)}


def project(P, name, n):
    if P is None:
        return None
    x,y = P
    return {"x": x, "y": y, "x3": x**3}[name] % n


def exhaustive(E,G):
    p,N = E.p,E.order
    points = [E.mul(k,G) for k in range(N)]
    for name,units in list(groups.items())+[("reduced",groups["x"])]:
        values = [project(P,name,p) if name != "reduced" else
                  (P[0] % N if P else None) for P in points]
        sizes = Counter(Counter(values[1:]).values())
        if name != "reduced":
            assert sizes == {len(units):(N-1)//len(units)}
        else:
            print(p,N,'reduced x fibre histogram',dict(sizes))
        preserving,descending = set(),set()
        for a in range(1,N):
            for b in range(N):
                # A singleton infinity fibre must stay singleton under a
                # permutation of the quotient. All other fibres have size >=2.
                if values[b] is not None:
                    continue
                out = [values[(a*k+b)%N] for k in range(N)]
                if out == values:
                    preserving.add((a,b))
                if len(set(zip(values,out))) == len(set(values)):
                    descending.add((a,b))
        assert preserving == {(E.scalar_ev(u),0) for u in units}
        if name != "reduced":
            assert descending == {(a,0) for a in range(1,N)}
    for P in points[1:]:
        for name in groups:
            assert CoordinateResponse.at(E,P,name).endpoint(E) == P


def lifted(E,G):
    for h in (1,2):
        J = AffineJet(E,level=h)
        X = J.join(G,1)
        for name,units in groups.items():
            values,derivatives = set(),set()
            for u in units:
                P = Motion(E,u)(G)
                r = CoordinateResponse.at(E,P,name)
                assert r.endpoint(E) == P
                base = J.join(P)
                Z = J.shift(base,1)
                v = project(Z,name,J.modulus)
                values.add(v)
                derivatives.add(r.derivative)
                assert (v-project(base,name,J.modulus)) % (E.p**2) == E.p*r.derivative
                transported = J.act(u,X)
                assert J.lower(transported) == P
                assert project(transported,name,J.modulus) == project(X,name,J.modulus)
                assert r.derivative*E.ev(u) % E.p == CoordinateResponse.at(E,G,name).derivative
            assert len(values) == len(derivatives) == len(units)


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            exhaustive(E,G)
            lifted(E,G)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            lifted(E,G)
        E = C.pair.curve
        assert 4*max(0,E.p-E.order) < E.order-1
        print(name,'paired lifts passed')
