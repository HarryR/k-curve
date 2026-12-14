"""Run python3 -Werror -m notes.175_code.differences from the repository root."""
from math import inf

from draft import (Curve, Eis, EisensteinCover, JetCover, SeededWalk, W,
                   difference_levels, jet_differences, observed_multiplier)
from draft.eisenstein import ONE, ZERO
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS

H = Eis(6,3)
O = (None,None)


def raw(C, a, b):
    J = JetCover(C, level=2)
    first = JetCover(C)
    X = J.from_address(ONE)
    path = [X]
    for _ in range(6):
        X = J.move(X, a, b)
        path.append(X)
    rows = list(jet_differences(J, path))
    truncated = list(jet_differences(first, map(J.truncate, path)))
    rev = list(jet_differences(J, reversed(path)))
    reflect = 2*J.projector-1
    reflected = list(jet_differences(J, [J.act(reflect,x) for x in path]))
    # Recalibrate by the same unit and translation at every sample.
    change = 1-W
    calibrated = list(jet_differences(J, [J.move(x,change,H) for x in path]))
    for i in range(len(path)-2):
        fit = observed_multiplier(J,*path[i:i+3])
        assert fit == observed_multiplier(J,*calibrated[0][i:i+3])
        assert fit == observed_multiplier(J,*reflected[0][i:i+3])
        assert all(v % d == t for v,(t,d) in zip(J.labels(a),fit))
    for r, row in enumerate(rows[1:],1):
        for i,X in enumerate(row):
            assert J.truncate(X) == truncated[r][i]
            assert J.lower(X) == first.lower(truncated[r][i])
            assert rev[r][-1-i] == J.act(Eis((-1)**r), X)
            assert reflected[r][i] == J.act(reflect, X)
            assert calibrated[r][i] == J.act(change, X)
            assert J.act(reflect,reflected[r][i]) == X
            levels = difference_levels(C,a,b,ONE,r,index=i)
            expected = a**i*(a-1)**(r-1)*((a-1)+b)
            assert X == J.from_address(expected)
            assert tuple(t == 1 for t in levels) == tuple(P is not None for P in J.lower(X))
            assert tuple(t <= 2 for t in levels) == tuple(v != 0 for v in J.labels(J.address(X)))
            assert (X == O) == (min(levels)>2)


def scalar(C, a, b, x, stride, depth=8):
    # Directly iterate local residues without using the valuation formula.
    for side,A in enumerate(FrobeniusPhase.paired(C.pair.curve,depth)):
        n, m = A.modulus, A.prime
        u,v,y = map(A.evaluate,(a,b,x))
        seq = [y]
        for _ in range(7*stride+2):
            seq.append((u*seq[-1]+v) % n)
        for index in (0,1,2):
            row = seq[index::stride][:8]
            for r in range(1,7):
                row = [(q-p) % n for p,q in zip(row,row[1:])]
                h = difference_levels(C,a,b,x,r,index=index,stride=stride)[side]
                for d in range(1,depth+1):
                    assert (row[0] % m**d != 0) == (h <= d)


def toy(C):
    L = C.period
    for a,b in ((ONE,ONE),(1+L,ONE),(1+L,ZERO),(C.pi,ONE),
                (H,ZERO),(W,ONE),(ZERO,ONE),(-ONE,ONE)):
        raw(C,a,b)
        for stride in (1,2,3,6,7):
            scalar(C,a,b,Eis(2),stride)
    assert difference_levels(C,ONE,ONE,ONE,2) == (inf,inf)
    assert difference_levels(C,W,ONE,ONE,1,stride=3) == (inf,inf)
    assert difference_levels(C,ZERO,Eis(3),ONE,1,index=2) == (inf,inf)
    assert difference_levels(C,1+L,ONE,ONE,10**6) == (10**6,10**6)
    assert difference_levels(C,1+L,ONE,ONE,2,stride=C.modulus**20) == (42,42)
    print(C.modulus,'jet and symbolic checks passed')


if __name__ == '__main__':
    toy(EisensteinCover.from_primes(13,7))
    C = SeededWalk(3).cover
    toy(C)
    for a,b,stride in ((H,ZERO,1),(H,ZERO,96),(H,ZERO,1248),
                       (1+C.period,ONE,1),(1+C.period,ONE,97)):
        scalar(C,a,b,ONE,stride)
        print(a,b,stride,[difference_levels(C,a,b,ONE,j,stride=stride) for j in range(1,5)])
    J = JetCover(C,level=2)
    path = [J.from_address(pow(H,1248*i,C.period**2)) for i in range(4)]
    rows = list(jet_differences(J,path))
    assert all(J.lower(x) == C.marks for x in path)
    assert rows[1][0] != O and rows[2][0] == O
    print('return step', J.labels(J.address(rows[1][0])))
    assert observed_multiplier(J,*path[:3]) == ((1,97),(1,79))
    assert observed_multiplier(J,O,O,O) == ((0,1),(0,1))
    assert observed_multiplier(J,O,O,path[0]) is None
    assert observed_multiplier(J,O,path[0],J.from_address(2+C.period)) == tuple(
        zip(J.labels(1+C.period),(97**2,79**2)))
    for name in FACTORS:
        D = EisensteinCover.from_pi(Curve.named(name).pi)
        scalar(D,1+D.period,ONE,ONE,1,depth=5)
        assert difference_levels(D,1+D.period,ONE,ONE,3) == (3,3)
        print(name,'symbolic checks passed')
