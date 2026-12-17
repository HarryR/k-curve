"""Export ambiguous pairs for the 325 toy models, plus the two alternate marks."""
import csv
import sys
from collections import defaultdict

from draft import Eis, EisensteinCover, StarProfile
from .affine_check import covers
from .profile_counts import candidate_pairs, roots

HEADER = ('p q b mark_x mark_y model x1 y1 x2 y2 h1_a h1_b h2_a h2_b '
          'initial_minus initial_plus tau_minus tau2_minus').split()


def records():
    for base in covers():
        E, F = base.pair.curve, base.pair.companion
        p, q = E.p, E.order
        lifts = [E.lift(i) for i in range(p)]
        squares, cubes = roots(p, 2), roots(p, 3)
        for b in sorted({E.b*pow(t, 6, p) % p for t in range(1, p)}):
            cover = EisensteinCover.from_pi(base.pi, constants=(b, F.b))
            curve = cover.pair.curve
            pairs = list(candidate_pairs(curve, squares, cubes, lifts))
            if not pairs:
                continue
            marks = [('default' if b == E.b else 'other', cover.marks[0])]
            if p == 229 and b in (6, 39):
                marks.append(('alternate_mark', {6: (74, 154), 39: (151, 152)}[b]))
            for model, A in marks:
                assert curve.on_curve(A)
                marked = EisensteinCover.from_pi(base.pi, constants=(b, F.b),
                                                  marks=(A, base.marks[1]))
                # Ground truth by forward projection on these finite toys only.
                groups = defaultdict(list)
                for i in range(1, q):
                    P = curve.mul(i, A)
                    groups[StarProfile.point(curve, P)].append((P, i))
                assert len(groups) == q-1-6*len(pairs)
                for H, group in sorted(groups.items()):
                    if len(group) == 1:
                        continue
                    assert len(group) == 2
                    values = []
                    for P, i in sorted(group):
                        source = marked.to_inner(Eis(i))
                        back = marked.to_outer(2*source.address)
                        h = (2*source.address-back.address)/marked.pi
                        assert h == (2*(Eis(i) % marked.rho)).round_div(marked.pi)
                        assert curve.add(back.point, curve.mul(curve.scalar_ev(h), A)) == curve.add(P, P)
                        values.append(h)
                    h1, h2 = values
                    if h1 != h2:
                        (P, _), (Q, _) = sorted(group)
                        yield (p, q, b, *A, model, *P, *Q, h1.a, h1.b, h2.a, h2.b,
                               *H.initial, H.tau_minus, H.tau2_minus)


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator=chr(10))
    writer.writerow(HEADER)
    writer.writerows(records())
