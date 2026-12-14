"""Run python3 -Werror -m notes.167_code.jets from the repository root."""
from draft import K1Phase, SeededWalk, EisensteinCover
from draft.affine_jet import AffineJet
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.witt_carry import WittCarry, ghost_sum


def check(J, K, P, exhaustive=False):
    E, p = J.curve, J.curve.p
    x, y = P
    assert K.side.prime == p
    raw = ghost_sum(p, 2, x**3, E.b)[1]
    u = (K.side.frobenius-1)//p
    assert raw == u*K.coefficient(x**3, E.b) % p
    assert J.normal(P) == (raw+J.offset) % p
    R = J.torsion(P)
    assert J.project(R) == R
    assert J.multiple(1-E.order, R) == R
    assert J.delta(J.teich(x)) == 0
    for t in (range(p) if exhaustive else (0, 1, p-1)):
        X,Y = J.lift(P, t)
        assert (X % p,Y % p) == P and (Y*Y-X**3-J.coefficient) % (p*p) == 0
        assert (2*y*J.delta(Y)-3*x*x*J.delta(X)) % p == J.normal(P)
        assert J.delta(X) == t
        assert J.project((X,Y)) == R
    # Change of model B -> B+p by isomorphism (X,Y) -> (s²X,s³Y).
    s = 1+p*pow(6*E.b, -1, p)
    other = AffineJet(E, J.offset+1)
    assert other.torsion(P) == (s*s*R[0] % (p*p), s**3*R[1] % (p*p))
    assert other.invariant(P) == J.invariant(P) == J.invariant(E.phi(P))
    assert J.invariant(P) == J.invariant(E.mul(-1,P))
    assert J.tangent(E.phi(P)) == E.beta*J.tangent(P) % p
    assert J.tangent(E.mul(-1,P)) == -J.tangent(P) % p
    return R


def small(cover):
    sides = FrobeniusPhase.paired(cover.pair.curve, 2)
    for E, G, side in zip((cover.pair.curve, cover.pair.companion), cover.marks, sides[::-1]):
        p, q = E.p, E.order
        J, K = AffineJet(E), WittCarry(side)
        points = [E.mul(i, G) for i in range(q)]
        lifts = [None]+[check(J, K, P, True) for P in points[1:]]
        raw = [J.lift(P) for P in points]
        tangent = [J.tangent(P) for P in points]
        mismatches = 0
        for i, P in enumerate(lifts):
            for j, Q in enumerate(lifts):
                assert J.add(P,Q) == lifts[(i+j) % q]
                V = J.add(raw[i],raw[j])
                k = (i+j) % q
                mismatches += V != raw[k]
                shift = (tangent[k]-tangent[i]-tangent[j]) % p
                if k:
                    assert V == J.lift(points[k], 2*points[k][1]*shift)
                else:
                    assert not shift and V is None
        assert mismatches
        print('p,q',p,q,'G',G,'normal',J.normal(G),'K',K.coefficient(G[0]**3,E.b),
              'u',(side.frobenius-1)//p,'dx=0',raw[1],'torsion',lifts[1],
              'digits',tuple(map(J.delta,lifts[1])), 'raw failures',mismatches,
              'invariants',len({J.invariant(P) for P in points[1:]}), 'of', (q-1)//6, 'tangents',len(set(tangent[1:])))


if __name__ == '__main__':
    small(EisensteinCover.from_primes(13,7))
    small(SeededWalk(3).cover)
    for name in FACTORS:
        E = K1Phase(name).curve
        J = AffineJet(E)
        K = WittCarry(FrobeniusPhase.paired(E,2)[1])
        G = E.generator().xy()
        X = check(J,K,G)
        Y = check(J,K,E.mul(2,G))
        assert J.add(X,X) == Y
        assert J.add(X,Y) == J.torsion(E.mul(3,G))
        print(name, 'outer affine checks passed')
