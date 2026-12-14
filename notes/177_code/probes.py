"""Run python3 -Werror -m notes.177_code.probes from the project root."""
from draft import (Curve, Eis, EisensteinCover, JetCover, SeededWalk, W,
                   affine_probe, jet_probe, observed_multiplier)
from draft.eisenstein import ONE, ZERO, UNITS
from draft.k1_phase import FACTORS


def check(C):
    L, pair = C.period, C.pair
    P = C.points(Eis(4, 2))
    for h in (1, 2):
        J = JetCover(C, level=h)
        for a,b in ((1+L,ZERO), (ONE,L), (C.pi,W), (ZERO,ONE), (Eis(6,3),C.rho)):
            F = C.motion(a,b)
            assert affine_probe(C,F,P) == (C.points(a), C.points(b))
            assert affine_probe(C,F,(None,None)) == (C.points(a), C.points(b))
            assert pair.add(F(pair.add(P,C.marks)), F(pair.add(P,pair.act(-ONE,C.marks)))) == pair.add(F(P),F(P))
            for u in UNITS:
                assert F(pair.act(u,P)) == pair.add(pair.act(u,F(P)), C.points((1-u)*b))
            for marked in (False,True):
                calls = []
                def observe(X):
                    calls.append(J.lower(X))
                    return J.move(X,a,b)
                A,B = jet_probe(J, observe, P, marked=marked)
                assert (A,B) == (a % (L**h), b % (L**h))
                assert calls == [P, pair.add(P,C.marks) if marked else P]
        # Two different extensions of the same affine identity.
        X = J.lift(P)
        assert J.move(X,1+L) == X
        assert J.lower(J.move(X,ONE,L)) == P
        assert J.lower(J.move(X,1+L)) == P
        # Lowering before applying the identity erases the probe.
        try:
            jet_probe(J, lambda Z: J.lift(J.lower(Z)), P)
        except ValueError:
            pass
        else:
            raise AssertionError("lost kernel response went undetected")
    print(C.modulus.bit_length(), 'bit product passed')


def example(C):
    L = C.period
    J = JetCover(C,level=2)
    a = pow(Eis(6,3),1248,L**2)
    X = J.from_address(ONE)
    Y = J.move(X,a)
    Z = J.move(Y,a)
    assert observed_multiplier(J,X,Y,Z) == ((1,97),(1,79))
    A,B = jet_probe(J,lambda T: J.move(T,a),C.marks)
    assert J.labels(A) == (8537,2529) and B == ZERO
    print('single walk',observed_multiplier(J,X,Y,Z),'two probes',J.labels(A))
    # Rotate the fixed start zero, then shift by a mark.
    assert all(J.act(u,(None,None)) == (None,None) for u in UNITS)
    assert J.move(X,a) != X


if __name__ == '__main__':
    example(SeededWalk(3).cover)
    check(EisensteinCover.from_primes(13,7))
    check(SeededWalk(3).cover)
    for name in FACTORS:
        check(EisensteinCover.from_pi(Curve.named(name).pi))
