"""Run python3 -Werror -m notes.172_code.geometry from the project root."""
from collections import Counter
from draft import ActionGraph, Eis, EisensteinCover, PointAction, SeededWalk, W

O = (None, None)
H = Eis(6, 3)


def reject(call, *args, **kw):
    try:
        call(*args, **kw)
    except ValueError:
        return
    raise AssertionError("expected rejection")


def check(C):
    pair, G = C.pair, C.marks
    q, p = pair.curve.order, pair.curve.p
    pi = C.pi
    def action(z):
        return PointAction(pair, G, C.points(z))
    f = action(H)
    doubled = action(Eis(2))
    h = f.product(doubled, witness=H)
    assert h == doubled.product(f, witness=Eis(2)) == action(2*H)
    assert f.product(f, witness=H) == action(H**2)
    assert f.product(action(pi)).image == (f.image[0], None)
    assert f.product(action(1-pi)).image == (None, f.image[1])
    assert action(pi).product(action(1-pi)).image == O
    assert action(-Eis(1)).product(f) == action(-H)
    reject(f.product, doubled)
    reject(f.product, doubled, witness=Eis(1))
    reject(f.product, f.rebase(Eis(2)), witness=H)
    reject(f.graph().transform, pi,0,0,1)
    reject(ActionGraph, pair, O, G[:1]+(None,))

    # The graph whose multiplier is pi is vertical on just the inner side
    # after inversion. Inverting a second time restores both generators.
    left = action(pi).graph()
    inv = left.transform(0,1,1,0)
    assert inv.vertical == (False, True)
    reject(inv.as_action)
    assert inv.transform(0,1,1,0) == left

    # Enumerate projective slopes independently using local affine tables.
    tables = [[E.mul(i,g) for i in range(E.order)] for E,g in
              zip((pair.curve, pair.companion), G)]
    def affine(i, j):
        return tables[0][i % q], tables[1][j % p]
    counts = Counter()
    for i in range(q+1):
        for j in range(p+1):
            src = (G[0] if i < q else None, G[1] if j < p else None)
            img = affine(i if i < q else 1, j if j < p else 1)
            line = ActionGraph(pair, src, img)
            counts[line.vertical] += 1
            # r -> r/(1+r) and its inverse, including poles.
            moved = line.transform(1,0,1,1)
            assert moved.transform(1,0,-1,1) == line
            assert moved.vertical == (i == q-1, j == p-1)
            if any(line.vertical):
                continue
            X = line.as_action()
            assert moved.image == img and moved.source == affine(i+1, j+1)
            assert line.transform(W,0,0,1).image == pair.act(W,img)
            # Products from opposite unknown components with no witnesses.
            A = PointAction(pair,G,(img[0],G[1]))
            B = PointAction(pair,G,(G[0],img[1]))
            assert A.product(B) == B.product(A) == X
            # Witness matches the first factor outside and second inside.
            Y = PointAction(pair,G,affine(j+2,i+3))
            witness = C.join(i,i+3)
            assert X.product(Y, witness=witness).image == affine(i*(j+2),j*(i+3))
            assert X.add(Y).product(f, witness=H) == X.product(f, witness=H).add(Y.product(f, witness=H))
    assert counts == {(False,False):p*q, (False,True):q, (True,False):p, (True,True):1}

    for z in (H,H+pi,H+1-pi,H+1):
        g = action(z)
        e = f.agreement(g)
        expected = {pair.act(e, affine(i,j)) for i in range(q) for j in range(p)}
        actual = {affine(i,j) for i in range(q) for j in range(p)
                  if pair.act(H,affine(i,j)) == pair.act(z,affine(i,j))}
        assert actual == expected
        print('agreement', C.labels(e), len(actual))
    print('projective classes', sum(counts.values()), counts)


if __name__ == '__main__':
    check(EisensteinCover.from_primes(13,7))
    check(SeededWalk(3).cover)
