"""Run python3 -Werror -m notes.178_code.response from the project root."""
from draft import AffineJet, ChordChart, ChordResponse, Eis, EisensteinCover, SeededWalk, Curve, W
from draft.eisenstein import ONE
from draft.k1_phase import FACTORS


def coordinate(J, P, Q, reciprocal):
    x,y = P
    u,v = Q
    n = J.modulus
    if reciprocal:
        return (x-u)*pow(y-v,-1,n) % n
    if (x-u) % J.curve.p:
        return (y-v)*pow(x-u,-1,n) % n
    return (x*x+x*u+u*u)*pow(y+v,-1,n) % n


def check(J, X, Y):
    E, p, n = J.curve, J.curve.p, J.modulus
    P,Q = J.lower(X),J.lower(Y)
    r = ChordResponse.at(E,P,Q)
    assert r.endpoint(E,Q) == P
    R = J.multiple(-1,J.add(X,Y))
    m = coordinate(J,X,Y,r.reciprocal)
    assert m % p == r.value
    if r.reciprocal:
        assert R is None  # torsion inputs
        d = 1
    else:
        d = X[0]-R[0]
        assert d % p == r.linear
        other = ChordResponse.at(E,J.lower(R),Q)
        assert other.value == r.value and (other.linear+r.linear) % p == 0
        assert other.quadratic == r.quadratic
    for t in (-1,1):
        Z = J.shift(X,t)
        z = p*t
        assert coordinate(J,Z,Y,r.reciprocal) == (m+d*z+r.quadratic*z*z) % n
        assert J.multiple(-1,J.add(Z,Y)) == J.shift(R,-t)
        assert J.add(Z,J.shift(Y,2)) == J.shift(J.add(X,Y),t+2)
    return r.linear == 0


def run(E,G,full):
    chart = ChordChart.at(E,G)
    center = E.mul(-1,chart.H)
    for level in (1,2):
        J = AffineJet(E,level=level)
        points = ([E.mul(k,G) for k in range(1,E.order)] if full else
                  [G,E.mul(-1,G),center,E.mul(2,G),E.mul(7,G)])
        lifts = {P:J.join(P) for P in points}
        Y = lifts[G]
        assert {P for P,X in lifts.items() if check(J,X,Y)} == {center}
        for alpha in (W,Eis(2),Eis(6,3),E.pi,ONE+E.order):
            a = alpha.a+alpha.b*J.teich(E.beta)
            assert J.act(alpha,J.shift(Y,1)) == J.shift(J.act(alpha,Y),a)
        assert J.multiple(1+E.order,Y) == Y
        assert J.multiple(1+E.order,J.shift(Y,1)) != J.shift(Y,1)
    print(E.p.bit_length(), 'field bits,', len(lifts), 'starts per level')


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,G,True)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,G,False)
