"""Run python3 -Werror -m notes.183_code.lift from the project root."""

from draft import (Curve, EisensteinCover, JetCover, PlaneLift, ScalarPlane,
                   SeededWalk, W, Eis, loop_residue)
from draft.k1_phase import FACTORS


def check(C, full):
    for side,E in enumerate((C.pair.curve,C.pair.companion)):
        n = E.order
        plane = ScalarPlane(n,3)
        low,high = (PlaneLift(JetCover(C,level=h),plane) for h in (1,2))
        G = C.marks[side]
        if full:
            for L in (low,high):
                # Count all homomorphisms by enumerating possible image
                # digits for one basis vector in each kernel.
                source,companion = L.components
                assert [u for u in range(source.kernel_order)
                        if n*u % source.kernel_order == 0] == [0]
                assert [u for u in range(companion.kernel_order)
                        if n*u % companion.kernel_order == 0] == [
                            i*n**(L.jets.level-1) for i in range(n)]
                fibre = [(7+3*i,i) for i in range(n)]
                assert len({L.encode(x) for x in fibre}) == n
                assert len({L.encode(x,(1,0)) for x in fibre}) == 1
                assert len({L.jets.lower(L.encode(x)) for x in fibre}) == 1
        x,y = (10,1),(1,n-1)
        z = tuple((a+b)%n for a,b in zip(x,y))
        for L in (low,high):
            J = L.jets
            for weights in ((0,0),(1,0),(0,1),(2,3)):
                X = L.encode(x,weights)
                assert J.add(X,L.encode(y,weights)) == L.encode(z,weights)
                assert L.read(X)[0] == E.mul(7,G)
                assert J.lift(J.lower(X)) == L.encode(x,(0,0))
                for alpha in (W,Eis(2),C.pi):
                    r = C.labels(alpha)[side]
                    assert J.act(alpha,X) == L.encode((r*x[0],r*x[1]),weights)
        assert high.jets.truncate(high.encode(x)) == low.encode(x,(0,0))
        assert low.encode(x) != low.encode(x,(0,0))
        # Compatible integer representatives exhibit the carry at wrap.
        H = high.jets
        S = H.add(high.retain(7,1),high.retain(0,n-1))
        assert S == high.retain(7,n) and S != high.retain(7,0)
        assert H.truncate(S) == low.retain(7,0)
        for k in (1,n-1,n,n+1,n*n-1):
            X = high.retain(7,k)
            assert H.truncate(X) == low.retain(7,k)
            assert high.read(X) == (E.mul(7,G),k)
            if full:
                for h in (1,2):
                    # Multiplicative realization of an independently kept count.
                    modulus = n**(h+1)
                    assert loop_residue(1+n,pow(1+n,k,modulus),n,h+1) == (k%n**h,n**h)
        if full:
            # Traverse a whole hidden line with the same visible point.
            X = high.retain(7,0)
            step = high.retain(0,1)
            for i in range(n):
                assert H.truncate(X) == low.encode((7+3*i,i))
                X = H.add(X,step)
            assert high.read(X) == (E.mul(7,G),n)
            print(n,'both levels and a full hidden loop passed')


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7),SeededWalk(3).cover):
        check(C,True)
    for name in FACTORS:
        check(EisensteinCover.from_pi(Curve.named(name).pi),False)
        print(name,'paired checks passed')
