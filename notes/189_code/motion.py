"""Run python3 -Werror -m notes.189_code.motion from the repository root."""
from draft import ConicFrame, ConicMotion, Curve, EisensteinCover, SeededWalk
from draft.k1_phase import FACTORS


def check(E,G,full):
    p,n = E.p,E.order
    F = ConicFrame(E,G)
    M = ConicMotion(F)
    points = [E.mul(i,G) for i in (range(n) if full else (0,1,2,3,7,31,n-1))]
    for P in points:
        X = M.start(P)
        assert M.point(X) == P
        assert M.pack(X) == F.encode(P)
        assert M.point(M.unpack(F.encode(P))) == P
        for Y,Q in ((M.double(X),E.add(P,P)),(M.tau(X),E.tau(P)),
                    (M.rotate(X),E.phi(P)),(M.rotate(X,-1,True),E.mul(-1,E.phi(E.phi(P)))),
                    (M.translate(X),E.add(P,G))):
            assert M.point(Y) == Q and M.pack(Y) == F.encode(Q)
        assert M.readings(M.double(M.tau(X))) == M.readings(M.tau(M.double(X)))
        assert M.point(M.tau(M.tau(X))) == E.mul(-3,E.phi(P))
    for Q in points[1:]:
        move = ConicMotion(ConicFrame(E,Q))
        for P in points:
            X = M.start(P)
            if X is not None:
                X = tuple(7*x%p for x in X) if p != 7 else tuple(3*x%p for x in X)
            assert move.point(move.translate(X)) == E.add(P,Q)
    # One projected path and one orientation factor describe all six starts.
    X = M.start(G)
    start = [M.rotate(X,i,j) for i in range(3) for j in (False,True)]
    paths = start[:]
    factor = 1
    for step in (M.double,M.tau,M.rotate,M.double)*2:
        Y = step(X)
        r,k = M.readings(X)
        v,l = M.readings(Y)
        factor = factor*pow(l*pow(k,-1,p)%p,p,p*p)*(1+p*(v-r)) % (p*p)
        paths = [step(Z) for Z in paths]
        for Z,Z0 in zip(paths,start):
            assert M.readings(Z)[0] == v
            assert M.pack(Z) == factor*M.pack(Z0) % (p*p)
        X = Y
    X,P = M.start(G),G
    for i in range(30):
        X = M.translate(M.tau(M.double(X)))
        P = E.add(E.tau(E.add(P,P)),G)
        assert M.point(X) == P
    if p == 79:
        X = M.start(G)
        for _ in range(8):
            X = M.double(X)
        assert M.pack(X) == 4527
        assert M.point(X)==E.mul(-1,E.phi(G))
        for k in (3,8):
            X = M.start(E.mul(k,G))
            print(k,M.readings(X),'after +G',M.readings(M.translate(X)))
    print('field bits',p.bit_length(),'translated pairs',len(points)*(len(points)-1))


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            check(E,G,True)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            check(E,G,False)
