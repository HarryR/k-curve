"""Run python3 -Werror -m notes.195_code.calibration."""
from itertools import product

from draft import (AffineJet, EisensteinCover, SeededWalk, TangentCalibration,
                   tangent_coordinates)


def experiment(E, G):
    p = E.p
    points = [E.mul(i, G) for i in range(1, E.order)]
    coords = {P: tangent_coordinates(E, P) for P in points}
    ratios = set()
    for P, (a, h) in coords.items():
        ratios.add(a*pow(h, -1, p) % p)
        for d in range(p):
            assert AffineJet(E, d).tangent(P) == (a+d*h) % p
        assert coords[E.mul(-1,P)] == (-a % p, -h % p)
        assert coords[(P[0]*E.beta % p, P[1])] == (E.beta*a % p, E.beta*h % p)

    truth = TangentCalibration(p-2, 1, 1)
    readings = {P: truth.read(E, P) for P in points}
    counts = [0, 0]
    for P in points:
        for n, steps in enumerate(((1, -1, 2), (1, 2, 4))):
            triple = [E.mul(i, P) for i in steps]
            try:
                result = TangentCalibration.fit(E, [(Q, readings[Q]) for Q in triple])
            except ValueError as err:
                assert str(err) == 'collinear tangent coordinates' and E.order == 7
            else:
                assert result == truth
                counts[n] += 1
    print('field', p, 'starts', len(points), 'directions', len(ratios),
          'successful fits', counts)
    if p <= 13:
        # Independently enumerate every frame using actual lifted readings.
        table = {(d,P): AffineJet(E,d).tangent(P) for d in range(p) for P in points}
        candidates = list(product(range(1,p), range(p), range(p)))
        sizes = []
        ordered = [G, E.mul(2,G), E.mul(4,G)]
        for P in ordered + [P for P in points if P not in ordered]:
            candidates = [(s,d,c) for s,d,c in candidates
                          if (s*table[d,P]+c) % p == readings[P]]
            sizes.append(len(candidates))
        print('first three', [(P,coords[P],readings[P]) for P in ordered],
              'survivors', sizes)
        assert sizes[:3] == ([42,6,1] if p == 7 else [156,12,12])
        assert len(candidates) == (1 if p == 7 else 12)


if __name__ == '__main__':
    for cover in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        for E,G in zip((cover.pair.curve, cover.pair.companion), cover.marks):
            experiment(E,G)
