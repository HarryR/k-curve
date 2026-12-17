"""Run python3 -Werror -m notes.228_code.rotation from the repository root."""
from draft import Curve, SeededWalk, ToyPairing, Eis


def turn(pair):
    c, d = pair
    return -d, c-d


def target(pair):
    x, y = pair
    return y.inv(), x*y.inv()


def source(E, pair):
    x, y = pair
    minus = E.mul(-1, y)
    return minus, E.add(x, minus)


def area(T, x, y):
    return T.pair(x[0], y[1]) * T.pair(x[1], y[0]).inv()


def check_cover():
    cover = SeededWalk(3).cover
    C, D = (cover.points(Eis(i)) for i in (14, 15))
    turns = (cover.points(Eis(-15)), cover.points(Eis(-1)))
    for i, (p, b) in enumerate(((79,3), (97,5))):
        base = Curve.j0(p,b)
        T = ToyPairing(base, base.order)
        E, Q = T.EC, T.G2
        X = E.embed(C[i]), E.embed(D[i])
        Y = E.mul(2,Q), E.mul(3,Q)
        X1, Y1 = source(E,X), source(E,Y)
        assert X1 == tuple(E.embed(P[i]) for P in turns)
        vals = tuple(T.pair(P,Q) for P in X)
        assert target(vals) == tuple(T.pair(P,Q) for P in X1)
        assert vals == target(target(target(vals)))
        assert target(vals[::-1])[::-1] == target(target(vals))
        assert area(T,X,Y) == area(T,X1,Y1) != E.F.one()
        z = E.F([1,1])
        units = z, z + E.F.one()
        assert target(target(target(units))) == units
        assert target(tuple(v**p for v in units)) == tuple(v**p for v in target(units))
        # The common CM turn is phi on A and phi^2 on B.
        def cm(P):
            x,y = P
            return E.F.embed(pow(base.beta,i+1,p))*x, y
        def graph(P):
            return P, E.mul(-1,cm(P))
        assert source(E, graph(X[0])) == graph(cm(X[0]))
        assert target(tuple(T.pair(P,Q) for P in graph(X[0]))) == tuple(
            T.pair(P,Q) for P in graph(cm(X[0])))
        print(p, 'rotated points', [E.to_base(P) for P in X1])


def split(a, r, beta):
    # r-1 = 3h with 3 coprime to h. Project onto mu_3.
    h = (r-1)//3
    c = pow(a, h*pow(h, -1, 3), r)
    i = (1, beta, beta**2 % r).index(c)
    return a*pow(c, -1, r) % r, i


def mix(a, b):
    u, i = split(a,97,61)
    v, j = split(b,79,55)
    x, y = turn((i,j))
    return u*pow(61,x,97)%97, v*pow(55,y,79)%79


def check_scalars():
    images = set()
    for a in range(1,97):
        for b in range(1,79):
            out = mix(a,b)
            assert mix(*mix(*out)) == (a,b)
            images.add(out)
    assert len(images) == 96*78
    assert mix(61,1) == (1,55)
    assert mix(1,1) == (1,1)
    print('cubic turn', (61,1), mix(61,1), mix(*mix(61,1)), 'images',len(images))


if __name__ == '__main__':
    check_scalars()
    check_cover()
