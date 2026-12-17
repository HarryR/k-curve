"""Generate and verify j=0 pairings. Run python3 -m notes.225_code.pairings."""
from draft import BLS12_381, BN254, Curve, ToyPairing


def check(label, toy):
    E, P, Q, t = toy.EC, toy.G1, toy.G2, toy.GT
    curve, r, k = E.base, toy.r, toy.k
    p = curve.p
    assert Curve.toy(p, curve.b).order == curve.order == r * toy.h
    assert pow(p, k, r) == 1 and all(pow(p, d, r) != 1 for d in range(1, k))
    assert E.eigenvalue_of(P, r) == 1 and E.eigenvalue_of(Q, r) == p % r
    assert E.mul(r, P) is None and E.mul(r, Q) is None
    assert t != E.F.one() and t**r == E.F.one()
    assert toy.pair(None, Q) == toy.pair(P, None) == E.F.one()
    # Check the two possible CM orientations on each source line.
    def rotate(point):
        x, y = point
        return E.F.embed(curve.beta)*x, y

    def cm_eigen(point):
        rotated = rotate(point)
        roots = (pow(p, k//3, r), pow(p, 2*k//3, r))
        return next(lam for lam in roots if E.mul(lam, point) == rotated)

    left, right = cm_eigen(P), cm_eigen(Q)
    assert left != right and left * right % r == 1
    assert toy.pair(rotate(P), Q) == t**left
    assert toy.pair(P, rotate(Q)) == t**right
    assert toy.pair(rotate(P), rotate(Q)) == t
    # Inputs have different source types. The two pairings share one target.
    x, a, b = 5, 3, 4
    X, U, V = E.mul(x, P), E.mul(a, P), E.mul(b, Q)
    first, second = toy.pair(X, Q), toy.pair(U, V)
    assert first == t**x and second == t**(a*b)
    assert first * second == t**((x + a*b) % r)
    print(f'{label:10} p={p} b={curve.b} #E={curve.order} r={r} h={toy.h} '
          f'k={k} G1={E.to_base(P)} CM=({left},{right}) x+ab={(x+a*b)%r}')


def main():
    for family, expected in ((BN254, [-1, 1]), (BLS12_381, [-2, 4])):
        seeds = list(ToyPairing.seeds(family, 4))
        assert seeds[:2] == expected
        for u in seeds[:2]:
            toy = ToyPairing.from_family(family, u)
            assert family.embedding_degree(u) == toy.k == 12
            assert toy.EC.base.t == family.trace(u)
            check(f'{family.name} {u}', toy)
    toy = ToyPairing(Curve.toy(43, 6), 13)
    assert toy.k == 6
    check('control', toy)
    for invalid in (lambda: ToyPairing.from_family(BN254, 0),
                    lambda: ToyPairing.from_family(BLS12_381, 2),
                    lambda: ToyPairing(toy.EC.base, 39),
                    lambda: toy.pair(toy.G2, toy.G1)):
        try:
            invalid()
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")


if __name__ == '__main__':
    main()
