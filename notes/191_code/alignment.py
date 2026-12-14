"""Run python3 -Werror -m notes.191_code.alignment from the repository root."""
from draft import AffineJet, Curve, EisensteinCover, JetAlignment, SeededWalk, SexticTour
from draft.eisenstein import ONE
from draft.k1_phase import FACTORS


def check(E,G,factors,full):
    T = SexticTour.for_step(E,2,factors)
    p,n = E.p,E.order
    for h in (1,2):
        for model in ((0,1) if full else (0,)):
            J = AffineJet(E,model,h)
            A = JetAlignment.from_tour(J,T)
            B = JetAlignment.from_order(J)
            assert A.survivors == B.survivors == 1
            m = J.kernel_order
            # Deliberately weak and vacuous controls.
            weak = JetAlignment(J,1+n*p,ONE)
            assert weak.survivors == p
            assert JetAlignment(J,1,ONE).survivors == m
            try:
                weak.align(J.lift(G))
            except ValueError:
                pass
            else:
                raise AssertionError("ambiguous alignment accepted")
            if full and model == 0:
                base = J.lift(G)
                assert sum(A.discrepancy(J.shift(base,t))==0 for t in range(m))==1
            P,Q = E.mul(2,G),E.mul(5,G)
            X,Y = J.lift(P),J.lift(Q)
            if p==79 and h==1 and model==0:
                print('example',T.period,A.gap,A.align(X),A.align(Y),A.relative(X,Y))
                assert A.relative(X,Y) == ((870,2293),29)
            for i in (range(n) if full else (0,1,2,17,n-1)):
                point = E.mul(i,G)
                Z = J.shift(J.lift(point),i*i+11)
                expected = J.split(Z)
                assert A.discrepancy(Z) == expected[1]*A.gap % m
                assert A.align(Z) == B.align(Z) == (J.join(point),expected[1])
            for a,b in ((0,0),(3,-7),(p,1+p)):
                U,V = J.shift(X,a),J.shift(Y,b)
                D,t = A.relative(U,V)
                assert D == J.join(E.mul(3,G))
                assert t == (J.split(V)[1]-J.split(U)[1]) % m
                assert J.add(A.align(U)[0],D) == A.align(V)[0]
                assert A.relative(V,U) == (J.multiple(-1,D),-t%m)
    print(p.bit_length(),'field bits passed')


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            check(E,G,None,True)
    for name,factors in FACTORS.items():
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G,f in zip((C.pair.curve,C.pair.companion),C.marks,factors):
            check(E,G,f,False)
