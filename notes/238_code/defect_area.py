"""Affine areas of matched forward and reverse defects on the note 238 toys."""
from collections import Counter
from random import Random

from draft.cm_transfer import CMTransfer
from .compare import affine_sample
from .matched import PAIRS, matched_cover
from .transfer_laws import subtract


def defect(encoder, P, R):
    E, F = encoder.source, encoder.target
    U, V = encoder.encode(P)[0], encoder.encode(R)[0]
    return subtract(F, encoder.encode(E.add(P, R))[0], F.add(U, V))


def paired(forward, reverse, P, R):
    U, V = forward.encode(P)[0], forward.encode(R)[0]
    return defect(forward, P, R), defect(reverse, U, V)


def cross(E, P):
    x, y = P
    return E.lift(x).conj()*E.lift(y)


def check(name):
    C = matched_cover(name)
    E, F = C.pair.curve, C.pair.companion
    T, S = CMTransfer(C.pair), CMTransfer(C.pair, reverse=True)
    rng = Random(238)
    for op in ('double', 'add'):
        counts = Counter()
        for _ in range(128):
            P = affine_sample(E, rng)
            R = P if op == 'double' else affine_sample(E, rng)
            D, Drev = paired(T, S, P, R)
            if D is None or Drev is None:
                counts['identity'] += 1
                continue
            u, v = cross(F, D), cross(E, Drev)
            counts['finite'] += 1
            counts['same area'] += u.b == v.b
            counts['same magnitude'] += abs(u.b) == abs(v.b)
            counts['same normalized magnitude'] += abs(u.b)*E.p == abs(v.b)*F.p
            counts['nonzero mixed'] += (u*v).b != 0
            if counts['finite'] == 1:
                print(name, op, 'P,R', P, R, 'D,Drev', D, Drev, 'cross terms', u, v, 'mixed', u*v)
            # Exchange the starting side and recompute both defects.
            U, V = T.encode(P)[0], T.encode(R)[0]
            e, d = paired(S, T, U, V)
            assert e == Drev
            if d is not None:
                counts['reversed finite'] += 1
                counts['reversed source unchanged'] += (S.encode(U)[0], S.encode(V)[0]) == (P, R)
                counts['reversed area equal'] += (cross(F, d)*v).b == (u*v).b
                counts['reversed magnitude equal'] += abs((cross(F, d)*v).b) == abs((u*v).b)
            if counts['finite'] == 1:
                print('  recomputed mixed', cross(F, d)*v if d is not None else None)
            X, Y = P, R
            for _ in range(3):
                for sign in (1, -1):
                    d, e = paired(T, S, E.mul(sign, X), E.mul(sign, Y))
                    assert cross(F, d)*cross(E, e) == u*v
                    counts['symmetry checks'] += 1
                X, Y = E.phi(X), E.phi(Y)
            d, e = paired(T, S, E.add(P, P), E.add(R, R))
            if d is not None and e is not None:
                counts['doubled finite'] += 1
                counts['mixed held after doubling'] += (cross(F, d)*cross(E, e)).b == (u*v).b
        print(dict(counts))


if __name__ == '__main__':
    for name in PAIRS:
        check(name)
