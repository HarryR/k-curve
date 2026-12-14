"""Run python3 -Werror -m notes.192_code.line from the repository root."""
from fractions import Fraction
from math import lcm
import random

from draft import PhaseLine, SeededWalk, TorsionNavigator


class ToyPairing(TorsionNavigator):
    DLOG_CAP = 0


def geometry(L):
    p,q = L.p,L.q
    m = p*q
    for tick in range(m):
        x,y = L.tick(tick)
        assert (x,y) == (Fraction(tick%q,q),Fraction(tick%p,p))
        assert L.coordinates(x,y) == (Fraction(tick,m),0)
        assert L.square_unit(tick)*L.square_unit(17)%(m*m) == L.square_unit(tick+17)
    for i in range(31):
        x,y = Fraction(i,31),Fraction(1,17)
        assert L.turns(*L.coordinates(x,y)) == (x,y)
    print('dual',L.dual,'ticks',m,'unit group exponent',lcm(q-1,p-1))


def pairing(E,G,ticks):
    nav = ToyPairing(E)
    assert nav._dlog is None
    EC = nav.EC
    R = nav.R
    A = EC.embed(G)
    # The toolkit's alternating pairing and its reduced Tate implementation.
    for kind,fn in [('alternating',nav.weil),('Tate',lambda X,Y:EC.tate_pairing(X,Y,E.order))]:
        root = fn(A,R)
        assert root != nav.one and root**E.order == nav.one
        other = EC.mul(5,R)
        assert fn(A,other) == root**5
        values = []
        for t in ticks:
            X = EC.embed(E.mul(t,G))
            value = fn(X,R)
            assert value == root**t
            assert fn(X,other) == value**5
            values.append(value)
        assert (values[0] == values[1]) == ((ticks[1]-ticks[0])%E.order==0)
        assert values[2]*values[0] == values[3]
        print(E.p, E.order, 'degree',nav.k,kind,'first two visits equal',values[0]==values[1])


if __name__ == '__main__':
    random.seed(192)
    C = SeededWalk(3).cover
    L = PhaseLine(C.pair.curve.order,C.pair.curve.p)
    geometry(L)
    ticks = (1,1+L.q,13,14)
    for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
        pairing(E,G,ticks)
