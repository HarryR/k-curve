"""Run python3 -Werror -m notes.188_code.rigidity from the repository root."""
from draft import AffineJet, ConicFrame, Curve, EisensteinCover, SeededWalk, j0_order
from draft.k1_phase import FACTORS


def run(E,G,full):
    p,n = E.p,E.order
    F = ConicFrame(E,G)
    H = E.mul(2,G)
    other = ConicFrame(E,H)
    scale = F.encode(H)
    assert F.encode(G)==1 and F.encode(None)==0 and F.decode(0) is None
    beta = pow(E.beta,p,p*p)
    seen,lines,parabolas = set(),set(),set()
    J = AffineJet(E,level=2)
    for i in (range(1,n) if full else (1,2,3,7,19,n-1)):
        P = E.mul(i,G)
        line,k = F.readings(P)
        assert F.intersect(line,k)==P
        w = F.encode(P)
        assert F.decode(w)==P
        assert F.encode(E.phi(P)) == beta*w % (p*p)
        assert F.encode(E.mul(-1,P)) == -w % (p*p)
        assert other.encode(P)*scale % (p*p) == w
        assert J.split(J.join(None,w)) == (None,w)
        lines.add(line)
        parabolas.add(k)
        seen.add(w)
    if full:
        assert len(seen)==n-1
        print(p,n,len(lines),len(parabolas),len(seen))
        if p==79:
            for P in (H,(28,25)):
                w = F.encode(P)
                print(P,F.readings(P),w%p,w)
    assert F.encode(H) != 2
    # Scaling the model and both points leaves the normalized reading unchanged.
    u = 2
    scaled = Curve(p,E.b*pow(u,6,p)%p,n)
    def transform(P):
        return P[0]*u*u % p,P[1]*u**3 % p
    assert ConicFrame(scaled,transform(G)).encode(transform(H)) == F.encode(H)
    if full:
        for v in range(p*p):
            try:
                P = F.decode(v)
            except ValueError:
                assert v not in seen
            else:
                assert F.encode(P)==v


def counterexample():
    assert j0_order(691,3)==643
    E = Curve(691,3,643)
    G,H = (118,640),(217,90)
    F = ConicFrame(E,G)
    assert F.encode(G)!=F.encode(H)
    for level in (1,2):
        J = AffineJet(E,level=level)
        def coefficient(P):
            x,y = J.join(P)
            return y*pow(x,-2,J.modulus) % J.modulus
        assert (coefficient(G)==coefficient(H)) == (level==1)
        if level==1:
            assert coefficient(G)==157501
        print('lifted parabola',level,coefficient(G),coefficient(H))


if __name__ == '__main__':
    counterexample()
    C = SeededWalk(3).cover
    F = ConicFrame(C.pair.curve,C.marks[0])
    for P,v in (((78,9),708),((28,25),5685)):
        assert F.encode(P)==v
        assert C.pair.companion.mul(v,C.marks[1]) == (86,56)
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,G,True)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        for E,G in zip((C.pair.curve,C.pair.companion),C.marks):
            run(E,G,False)
        print(name,'both directions passed')
