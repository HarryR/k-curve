"""Run python3 -Werror -m notes.179_code.product from the project root."""
from draft import (AffineJet, Curve, Eis, EisensteinCover, SeededWalk, W,
                   chord_power, chord_scale, chord_transport)
from draft.eisenstein import ONE
from draft.k1_phase import FACTORS


def reading(J, X, Y):
    """Read the selected chart directly modulo p², including near infinity."""
    p, n = J.curve.p, J.modulus
    u,v = Y
    if J.lower(X) is None:
        # With z=-x/y and w=-1/y the line coordinate is (z+u*w)/(1+v*w).
        # Here w starts in degree three.
        return 0 if X is None else -p*X.t % n
    x,y = X
    R = J.multiple(-1,J.add(X,Y))
    if J.lower(R) is None:
        return (x-u)*pow(y-v,-1,n) % n
    if (x-R[0]) % p == 0:
        return (x-R[0]) % n
    if (x-u) % p:
        return (y-v)*pow(x-u,-1,n) % n
    return (x*x+x*u+u*u)*pow(y+v,-1,n) % n


def trace(E,Q,P,a,B,count):
    J = AffineJet(E)
    Y,T = J.join(Q),J.join(B)
    X = J.join(P)
    Z = J.shift(X,1)
    def delta(X,Z):
        return (reading(J,Z,Y)-reading(J,X,Y)) % J.modulus // E.p
    first = delta(X,Z)
    assert first == chord_scale(E,P,Q)
    product = raw = 1
    for _ in range(count):
        before = J.lower(X)
        X = J.add(J.act(a,X),T)
        Z = J.add(J.act(a,Z),T)
        after = J.lower(X)
        raw = raw*chord_transport(E,Q,before,after) % E.p
        product = product*chord_transport(E,Q,before,after,E.ev(a)) % E.p
        assert delta(X,Z) == product*first % E.p
    assert raw == chord_transport(E,Q,P,J.lower(X))
    assert chord_power(E,Q,P,a,B,count) == (J.lower(X),product)
    return raw, product


def run(E,Q,full):
    if full:
        assert trace(E,Q,Q,ONE,Q,E.order) == (1,1)
        for k in range(E.order):
            P = E.mul(k,Q)
            for a in (W,Eis(2),E.pi):
                trace(E,Q,P,a,None,1)
    for a,B in ((W,Q),(Eis(2),Q),(Eis(6,3),None),(ONE,Q)):
        trace(E,Q,Q,a,B,7)
    assert chord_power(E,Q,Q,2,steps=0) == (Q,1)
    assert chord_power(E,Q,Q,1,Q,E.order) == (Q,1)
    print(E.p.bit_length(), 'field bits passed')


def paired_loops(C):
    curves = (C.pair.curve,C.pair.companion)
    for loops in (0,1,2,79,97,1234,7662,7663,7664):
        recovered = []
        for E,Q,c in zip(curves,C.marks,(73,31)):
            p = E.p
            J = AffineJet(E,level=2)
            # Reduce the known test command by the group exponent.
            k = pow(2,624*loops,E.order*p*p)
            start = J.join(Q,7)
            end = J.multiple(k,start)
            assert J.truncate(end) == J.truncate(start)
            P,t = J.split(end)
            assert P == Q
            ratio = t*pow(7,-1,p*p) % (p*p)
            assert ratio == (1+p*c*loops) % (p*p)
            recovered.append((ratio-1)//p*pow(c,-1,p) % p)
        a,b = recovered
        assert a+79*((b-a)*pow(79,-1,97) % 97) == loops % 7663
    print('paired 624-step loop counts passed')


def example(C):
    E,Q = C.pair.curve,C.marks[0]
    A,B,D = [E.mul(i,Q) for i in (47,48,49)]
    assert [chord_scale(E,P,Q) for P in (A,B,D)] == [22,45,57]
    assert trace(E,Q,A,ONE,Q,2) == (78,78)
    assert trace(E,Q,Q,Eis(2),None,48) == (1,38)
    assert chord_power(E,Q,Q,2,steps=624) == (Q,1)
    for h,period in ((1,13),(2,1027)):
        J = AffineJet(E,level=h)
        Z = J.join(Q,1)
        out = J.multiple(2**48,Z)
        assert J.split(out) == (Q,pow(2,48,79**h))
        assert pow(2,48*period,79**h) == 1
        for factor in (13,79):
            if period % factor == 0:
                assert pow(2,48*(period//factor),79**h) != 1
        print('level',h,'loop multiplier',J.split(out)[1],'order',period)


if __name__ == '__main__':
    example(SeededWalk(3).cover)
    paired_loops(SeededWalk(3).cover)
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,Q in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,Q,True)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,Q in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,Q,False)
