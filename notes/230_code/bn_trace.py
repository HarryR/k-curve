"""Check the two BN254 CM orbits on the unit-scaling locus."""
from importlib import import_module

from draft import BN254, ToyPairing
from draft.family import SEEDS

units = import_module('notes.230_code.units')
trace = import_module('notes.230_code.scale').trace


def main():
    T = ToyPairing.from_family(BN254, SEEDS[BN254.name])
    E = T.EC.base
    pairs = units.check('BN254', E, T.r)
    assert len(pairs) == 6
    a,b = pairs[0]
    def orbit(P):
        return {E.mul(pow(E.p, j, T.r), P) for j in range(0,12,2)}
    A,B = orbit(a),orbit(b)
    assert len(A) == len(B) == 6 and A.isdisjoint(B)
    assert all(len(A.intersection(g)) == len(B.intersection(g)) == 1 for g in pairs)
    # The pairing of [p^j]P is a Frobenius conjugate, hence has the same trace.
    print('BN254 trace separates all six pairs:', trace(T,a) != trace(T,b))


if __name__ == '__main__':
    main()
