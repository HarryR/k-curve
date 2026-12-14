"""Run python3 -Werror -m notes.174_code.lines from the repository root."""
from draft import Eis, EisensteinCover, JetAlgebra, JetCover, JetLine, SeededWalk, affine_step, straight_starts

H = Eis(6, 3)
O = (None, None)


def reject(function, args, expected):
    try:
        function(*args)
    except ValueError as exc:
        assert expected in str(exc), str(exc)
    else:
        raise AssertionError('expected rejection')


def check(C, level):
    J = JetCover(C, level=level)
    A = JetAlgebra(J)
    q,p = J.inner.curve.p,J.outer.curve.p
    Q,P = q**level,p**level
    base = JetLine(J, C.marks)
    # Use independent marks and offset instead of assuming the cover's choices.
    line = JetLine(J, C.points(Eis(2)), C.points(H))
    samples = [line.at((Q-2+3*i,P-1+2*i)) for i in range(5)]
    assert JetLine.fit(J, iter(samples)) == line
    assert JetLine.fit(J, samples[::-1]) == line
    assert line.step(samples) == (3,2)
    assert line.step(samples[::-1]) == (Q-3,P-2)
    assert affine_step(C.pair, map(J.lower,samples)) == C.points(C.join(6,4))
    assert JetLine.fit(J, [line.at(x) for x in ((0,0),(1,0),(0,1))]) == line
    reject(JetLine.fit,(J,[line.at((0,0)),line.at((1,0))]),'underdetermined')
    reject(JetLine.fit,(J,list(map(J.lift,map(J.lower,samples)))),'inconsistent')
    skip = [samples[0],samples[1],samples[3]]
    assert JetLine.fit(J, skip) == line
    reject(line.step,(skip,),'spacing')
    reject(affine_step,(C.pair,map(J.lower,skip)),'spacing')
    X,Y = samples[2]
    wrong = (X,J.inner.shift(Y,1))
    assert J.lower(wrong) == J.lower(samples[2])
    assert line.residual(wrong) == (J.outer.curve.mul(-1,line.marks[0]),None)
    reject(JetLine.fit,(J,samples[:2]+[wrong]),'inconsistent')
    if level == 2:
        high = (X,J.inner.shift(Y,q))
        modified = samples[:2]+[high]+samples[3:]
        assert J.truncate(high) == J.truncate(samples[2])
        assert JetLine.fit(J, modified) == line
        reject(line.step,(modified,),'spacing')
    assert base.closed_under_product(A) and not line.closed_under_product(A)
    assert not base.closed_under_product(JetAlgebra(J,marked=False))
    assert line.residual(A.product(line.at((0,0)),line.at((0,0)))) != O
    if (q,p,level) == (97,79,1):
        path = [J.from_address(Eis(1)+i*(H-1)) for i in range(3)]
        assert JetLine.fit(J,path[:2]) == base
        assert base.step(path) == (13,12)
        print('97/79',list(map(J.lower,path)),affine_step(C.pair,map(J.lower,path)))
        print('same line, unequal steps', [C.labels(H**i) for i in range(3)])
        reject(base.step,([J.from_address(H**i) for i in range(3)],),'spacing')
    print('orders',q,p,'level',level,'passed')


def locus(C, level):
    J = JetCover(C, level=level)
    A = JetLine(J,C.marks)
    L = C.period
    for a,b in ((H,Eis(0)), (H,Eis(1)), (C.pi,Eis(1)), (Eis(1),H),
                (1+L,Eis(0)), (1+L,Eis(1))):
        rule = straight_starts(J,a,b)
        count = 0
        for i in range(C.modulus**level if C.modulus == 91 else 120):
            z = Eis(i)
            labels = J.labels(z)
            predicted = rule is not None and all((x-r) % d == 0 for x,(r,d) in zip(labels,rule))
            y = a*z+b
            w = a*y+b
            assert predicted == (J.labels(w-2*y+z) == (0,0))
            if i < 4:
                path = [J.from_address(v) for v in (z,y,w)]
                assert J.move(path[0],a,b) == path[1] and J.move(path[1],a,b) == path[2]
                if predicted:
                    A.step(path)
                else:
                    reject(A.step,(path,), 'spacing')
            count += predicted
        if C.modulus == 91:
            assert count == (0 if rule is None else C.modulus**level//(rule[0][1]*rule[1][1]))
        else:
            print('level',level,'command',a,b,'conditions',rule)


def sweep(C):
    J = JetCover(C)
    A = JetAlgebra(J)
    count = closed = 0
    for i in range(1,C.modulus):
        marks = C.points(Eis(i))
        if None in marks:
            continue
        line = JetLine(J,marks)
        U = line.at((1,1))
        assert JetLine.fit(J,[O,U]) == line
        assert line.residual(J.act(H,U)) == O
        ok = line.residual(A.product(U,U)) == O
        assert ok == line.closed_under_product(A)
        closed += ok
        count += 1
    assert closed == 1
    print('marks tested',count,'product closed',closed)


if __name__ == '__main__':
    for cover in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        check(cover,1)
        check(cover,2)
        locus(cover,1)
        locus(cover,2)
        sweep(cover)
