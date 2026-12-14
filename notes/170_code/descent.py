"""Run python3 -Werror -m notes.170_code.descent from the repository root."""
from draft import Curve, Eis, EisensteinCover, JetAlgebra, JetCover, SeededWalk, W
from draft.k1_phase import FACTORS

H = Eis(6, 3)
O = (None, None)


def chart(J, G):
    E = J.curve
    p, q = E.p, E.order
    S = J.join(G)
    assert J.multiple(q, S) is None
    # All formal parameters over every point on 13/7. Generate the group
    # independently by adding the same full-order element repeatedly.
    step = J.join(G, 1)
    P, X = None, None
    for i in range(q*p*p):
        assert J.split(X) == (P, i % (p*p))
        assert J.join(P, i) == X
        assert J.add(X, J.multiple(-1, X)) is None
        assert J.add(X, X) == J.join(E.add(P,P), 2*i)
        # Force opposite finite reductions, including nonzero formal output.
        assert J.add(X, J.join(E.mul(-1,P), 1-i)) == J.join(None, 1)
        P, X = E.add(P,G), J.add(X,step)
    assert X is None
    print('local states', q*p*p, 'passed')


def laws(C):
    T = JetCover(C, level=2)
    J = JetCover(C)
    A, B = JetAlgebra(T), JetAlgebra(J)
    e, mul, low = T.from_address, A.product, T.lower
    M, L, pi = C.modulus, C.period, T.projector
    X = A.join((2,3), C.points(W))
    Y = A.join((1,1), C.marks)
    Z = A.join((0,4), C.points(H))
    assert T.labels(pi) == (1,0) and T.labels(1-pi) == (0,1)
    lift = A.lift_action
    assert lift(C.pi) == e(pi) and lift(1-C.pi) == e(1-pi)
    assert lift(C.reflection) == e(2*pi-1)
    assert lift(H+L) == lift(H) and e(H+L) != e(H)
    assert mul(lift(H), lift(W)) == lift(H*W)
    assert low(lift(H)) == low(e(H))
    assert A.power(lift(H), (C.pair.curve.p-1)*(C.pair.curve.order-1)) == A.one
    assert e(C.pi**2) != e(C.pi)
    assert e(pi**2) == e(pi) and e(pi*(1-pi)) == O
    assert e((2*pi-1)**2) == A.one
    assert e(L) != O and e(L**2) == O
    assert e(1+L) != A.one and low(e(1+L)) == low(A.one)
    assert A.power(e(1+L), M) == A.one
    for alpha in (H, W, pi, 1-pi, 1+L, L, Eis(2)):
        Q = e(alpha)
        assert A.descends(Q)
        assert T.truncate(Q) == J.from_address(alpha)
        assert T.labels(T.address(Q)) == T.labels(alpha)
        assert mul(Q,X) == T.act(alpha,X)
        assert A.act_on_points(Q,low(X)) == C.pair.act(alpha,low(X)) == low(mul(Q,X))
        assert T.add(Q,e(H)) == e(alpha+H)
        assert mul(Q,e(H)) == e(alpha*H)
    assert T.truncate(mul(X,Y)) == B.product(T.truncate(X),T.truncate(Y))
    assert T.truncate(T.add(X,Y)) == J.add(T.truncate(X),T.truncate(Y))
    assert mul(X,T.add(Y,Z)) == T.add(mul(X,Y),mul(X,Z))
    assert mul(X,mul(Y,Z)) == mul(mul(X,Y),Z)
    assert mul(X,A.power(X,-1)) == A.one
    assert A.power(X,3) == mul(X,mul(X,X))
    assert A.log_residual(mul(X,Y)) == C.pair.add(A.log_residual(X),A.log_residual(Y))
    assert low(T.add(X,Y)) == C.pair.add(low(X),low(Y))
    # Even unit inputs with identical reductions can give different products.
    V = A.join((2,2), C.points(Eis(-1)))
    assert low(V) == low(A.one) == C.marks
    assert low(mul(X,V)) != low(mul(X,A.one))
    assert not A.descends(X)
    try:
        A.act_on_points(X, C.marks)
    except ValueError:
        pass
    else:
        raise AssertionError("ambiguous multiplier accepted")
    for jet, mark in zip((T.outer, T.inner), C.marks):
        P = jet.lift(mark, 5)
        assert jet.join(*jet.split(P)) == P
        assert jet.multiple(jet.curve.order, jet.project(P)) is None
        assert jet.split(jet.shift(P, -7))[1] == (jet.split(P)[1]-7) % jet.kernel_order
    print('order bits', C.modulus.bit_length(), 'second-jet identities passed')


if __name__ == '__main__':
    small = EisensteinCover.from_primes(13,7)
    T = JetCover(small, level=2)
    for jet, G in zip((T.outer,T.inner), small.marks):
        chart(jet,G)
    for C in (small, SeededWalk(3).cover):
        laws(C)
    for name in FACTORS:
        laws(EisensteinCover.from_pi(Curve.named(name).pi))
