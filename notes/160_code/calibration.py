"""Run python3 -Werror -m notes.160_code.calibration from the repository root."""
from random import Random

from draft import Eis, W, EisensteinCover, ExtensionCurve, K1Phase, SeededWalk
from draft.cm_lift import CMLift
from draft.k1_phase import FACTORS

H = Eis(6, 3)
D = Eis(2)
TAU = 1-W


def cm(X, a, P):
    if P is None:
        return None
    phi = (X.F.embed(X.base.beta)*P[0], P[1])
    return X.add(X.mul(a.a, P), X.mul(a.b, phi))


def actual():
    """Use actual q^2 and p^2 torsion on a small pair in degrees 7 and 13."""
    cover = EisensteinCover.from_primes(13, 7)
    lift = CMLift(cover.pair.curve)
    L = lift.period
    rng = Random(160)
    for side, E in enumerate((cover.pair.curve, cover.pair.companion)):
        m = E.order
        X = ExtensionCurve(E, m)
        cofactor, rem = divmod(X.order(), m*m)
        assert not rem and cofactor % m
        for _ in range(100):
            P = X.point_from_x(X.F([rng.randrange(E.p) for _ in range(m)]))
            if P is not None:
                Q = X.mul(cofactor, P)
                if X.mul(m, Q) is not None:
                    break
        else:
            raise AssertionError("missing primitive point")
        assert X.mul(m*m, Q) is None
        def apply(a, Q):
            return cm(X, a.conj() if side else a, Q)
        G = apply(L, Q)
        assert G is not None and X.frobenius(G) == G
        assert X.add(Q, G) == X.frobenius(Q) == apply(1+L, Q)
        orbit = [Q]
        for j in range(1, m+1):
            orbit.append(X.frobenius(orbit[-1]))
            assert orbit[-1] == X.add(orbit[-2], G)
        assert orbit[-1] == Q and len(set(orbit)) == m
        for a in (D, TAU, H, H.conj(), 1+L, H+L, W):
            (actions, shifts) = lift.split(a)
            v, n = actions[side], shifts[side]
            out = apply(a, Q)
            assert out == X.mul(lift.residues(a)[side], Q)
            assert out == X.mul(pow(v, m, m*m), orbit[n])
            assert apply(a, G) == X.mul(v, G)
        # Every lift above G has the same nonzero carry after m additions.
        carry = X.mul(m, Q)
        assert all(X.mul(m, V) == carry for V in orbit)
        assert X.frobenius(carry) == carry
        # Keeping the base relation fixed leaves the lifted residual arbitrary.
        R = X.mul(2, Q)
        Y = X.add(X.mul(2, Q), X.mul(4, R))
        assert apply(L, Y) == X.mul(10, G)
        residuals = set()
        for j in range(m):
            Yj = X.add(Y, X.mul(j, G))
            assert apply(L, Yj) == apply(L, Y)
            residuals.add(X.add(Yj, X.mul(-1, Y)))
        assert len(residuals) == m
        print('actual degree', m, 'fiber over', X.to_base(G), 'has', m, 'points')


def check(E):
    lift = CMLift(E)
    L, q, p = lift.period, E.order, E.p
    assert lift.split(1+L) == ((1, 1), (1, 1))
    assert lift.split(W)[1] == (0, 0)
    assert lift.split(H)[1] == lift.split(H.conj())[1]
    for i, m in enumerate((q, p)):
        assert 2*lift.split(TAU)[1][i] % m == lift.split(Eis(3))[1][i]
        assert 3*lift.split(TAU)[1][i] % m == lift.split(H)[1][i]
    for a in (D, H, TAU, H.conj(), 1+L, H+L, -W):
        actions, shift = lift.split(a)
        assert actions == (E.scalar_ev(a), E.ev(a))
        rotated = lift.rotation(a)
        assert tuple(rotated.reduce(m*m, root) for m, root, _ in lift._sides()) == lift.residues(a)
        for b in (D, H, W, 1+L):
            assert lift.split(a*b)[1] == tuple((u+v) % m for m, u, v in
                                              zip((q,p), shift, lift.split(b)[1]))
        for j in (1, 2, 97, 2**64+3):
            assert lift.split(a*(1+j*L)) == (actions, ((shift[0]+j) % q, (shift[1]+j) % p))
    for a in (D, TAU, H):
        assert all(lift.split(a)[1])
    print('bits', q.bit_length(), 'calibration checks passed')


def toy():
    C = SeededWalk(3).cover
    E = C.pair.curve
    lift = CMLift(E)
    for cmd in (D, Eis(3), TAU, H, H.conj(), H**2, H**98, H*(1+lift.period)):
        print(lift.split(cmd))
    q, p = E.order, E.p
    # Check the outer component even when the inner label is zero.
    m, _, step = next(lift._sides())
    tags = [(pow(k, 1-m, m*m)-1)//m * pow(step//m, -1, m) % m for k in range(1, m)]
    assert len(set(tags)) == 61 and tags[0] == tags[52] == 0
    print('all least positive labels, distinct tags', len(set(tags)),
          'equal to tag of 1', [k for k, t in enumerate(tags, 1) if not t])
    assert len({lift.split(H*(1+j*lift.period))[1] for j in range(q*p)}) == q*p
    assert lift.split(H**(q-1))[1][0] == 43
    assert lift.split(H**2)[0][0] == lift.split(D)[0][0]
    assert lift.split(H**2)[1][0] != lift.split(D)[1][0]
    check(E)


if __name__ == '__main__':
    actual()
    toy()
    for name in FACTORS:
        check(K1Phase(name).curve)
