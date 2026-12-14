"""Run python3 -Werror -m notes.169_code.product from the repository root."""
from draft import Curve, Eis, EisensteinCover, FormalJet, JetAlgebra, JetCover, SeededWalk, W
from draft.frobenius_phase import FrobeniusPhase
from draft.k1_phase import FACTORS
from draft.witt_carry import WittCarry

H = Eis(6, 3)
O = (None,None)


def laws(C, marked):
    J = JetCover(C)
    A = JetAlgebra(J, marked=marked)
    mul, add = A.product, J.add
    assert A.one == (J.from_address(Eis(1)) if marked else (FormalJet(1), FormalJet(1)))
    X = A.join((3, 4), C.points(1-W))
    Y = A.join((2, 1), C.points(W))
    Z = A.join((0, -1), C.marks)
    for V in (X, Y, Z, A.one, O):
        assert A.join(*A.split(V)) == V
        assert mul(V, A.one) == V and mul(V, O) == O
        assert mul(V, X) == mul(X, V)
        assert mul(X, mul(Y, V)) == mul(mul(X, Y), V)
        assert mul(X, add(Y, V)) == add(mul(X, Y), mul(X, V))
        assert A.power(V, 0) == A.one and A.power(V, 1) == V
        assert A.power(V, 3) == mul(V, mul(V, V))
    assert mul(X, A.power(X,-1)) == A.one
    assert A.log_residual(mul(X,Y)) == C.pair.add(A.log_residual(X), A.log_residual(Y))
    assert A.power(X,17) == mul(A.power(X,19), A.power(X,-2))
    for bad in (O, Z, J.lift(C.marks)):
        try:
            A.power(bad,-1)
        except ValueError:
            pass
        else:
            raise AssertionError("nonunit was invertible")
    for a in (H, W, C.pi, 1-C.pi, C.reflection, C.period):
        T = A.join(C.labels(a))
        assert mul(T,X) == J.act(a,X)
        if marked:
            assert T == J.from_address(a)
    assert mul(J.lift(C.marks), J.lift(C.points(H))) == O
    e, f = A.join((1,0)), A.join((0,1))
    assert add(e,f) == A.one and mul(e,f) == O
    assert mul(e,e) == e and mul(f,f) == f
    assert mul(A.from_command(H), A.from_command(W)) == A.from_command(H*W)
    assert A.power(A.from_command(H),2) == A.from_command(H**2)
    assert A.from_command(1+C.period) == add(A.one,J.lift(C.marks))
    assert A.from_command(Eis(1)) == A.one
    assert A.log_residual(A.from_command(1+C.period)) == C.marks
    assert A.from_command(C.period) == J.lift(C.marks)
    assert A.from_command(C.period**2) == O
    assert mul(A.from_command(C.pi), A.from_command(C.pi-1)) == J.lift(C.marks)
    plus = A.witt_add
    assert plus(plus(X,Y),Z) == plus(X,plus(Y,Z))
    assert mul(X,plus(Y,Z)) == plus(mul(X,Y),mul(X,Z))
    assert plus(A.one,A.one) == A.from_command(Eis(2))
    assert plus(A.one,A.one) != add(A.one,A.one)
    # The additive discrepancy is exactly the calibrated Witt carry.
    sides = FrobeniusPhase.paired(C.pair.curve,2)
    for a,b in ((Eis(1),Eis(1)), (H,Eis(1)), (H,W), (W,-W), (C.pi,1-C.pi)):
        k, t = (WittCarry(S).coefficient(S.evaluate(a), S.evaluate(b)) for S in sides)
        assert A.witt_add(A.from_command(a),A.from_command(b)) == A.from_command(a+b)
        error = J.lift(C.points(C.join(k,t)))
        assert A.from_command(a+b) == add(add(A.from_command(a),A.from_command(b)),error)


def grid(C):
    J = JetCover(C)
    A = JetAlgebra(J)
    X = A.join((2,3), C.marks)
    elements = [J.from_address(Eis(i)) for i in range(C.modulus)]
    projections = (C.scalar_tick(*C.labels(H)), C.scalar_tick(1,-1))
    for i, U in enumerate(elements):
        for j in (i, *projections):
            assert A.product(U, elements[j]) == elements[i*j % C.modulus]
        assert A.product(U,X) == J.act(Eis(i),X)
    print(C.modulus, 'marked elements passed')


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        laws(C, True)
        laws(C, False)
        grid(C)
    for name in FACTORS:
        C = EisensteinCover.from_pi(Curve.named(name).pi)
        laws(C, True)
        laws(C, False)
        print(name, 'both products passed')
