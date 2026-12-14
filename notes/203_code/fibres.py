"""Run python3 -Werror -m notes.203_code.fibres."""
from collections import Counter, defaultdict

from draft import Curve, EisensteinCover, SeededWalk
from draft.cm_transfer import CMTransfer, _orbit
from draft.k1_phase import FACTORS


def find_placement(cover, reverse):
    """Toy search only. Cache the target orbit of each parameter."""
    codec = CMTransfer(cover.pair, reverse)
    E, F = codec.source, codec.target
    G = cover.marks[int(reverse)]
    bases = {min(_orbit(E, E.mul(n, G)[0])) for n in range(1, E.order)}
    targets = [min(_orbit(F, codec._place(t)[0]))
               for t in range(1, (F.p+1)//2) if t != codec.skip]
    limit = (E.order-2)//(F.order-1)+1
    for a in range(1, E.p):
        for b in range(E.p):
            hits = Counter(targets[((m-1)*a+b) % E.p % codec.size] for m in bases)
            if max(hits.values()) == limit:
                return a, b
    raise ValueError("no optimal affine placement")


def audit(cover, reverse, placement):
    codec = CMTransfer(cover.pair, reverse, placement=placement)
    E, F = codec.source, codec.target
    G, H = cover.marks[::(-1 if reverse else 1)]
    expected = defaultdict(list)
    for n in range(E.order):
        P = E.mul(n, G)
        Q, tag = codec.encode(P)
        expected[Q].append((tag, P))

    counts = Counter()
    for n in range(F.order):
        Q = F.mul(n, H)
        rows = codec.preimages(Q)
        assert rows == sorted(expected[Q])
        counts[len(rows)] += 1
        for rank, (tag, P) in enumerate(rows):
            assert codec.encode_compact(P) == (Q, rank)
            assert codec.decode_compact(Q, rank) == P
            assert codec.encode_compact(E.phi(P)) == (F.phi(F.phi(Q)), rank)
            assert codec.encode_compact(E.mul(-1, P)) == (F.mul(-1, Q), rank)
        for invalid in (-1, len(rows)):
            try:
                codec.decode_compact(Q, invalid)
            except ValueError:
                continue
            raise AssertionError("out-of-range rank accepted")
    print(E.order, 'to', F.order, placement, dict(sorted(counts.items())))
    return dict(counts)


if __name__ == '__main__':
    C = SeededWalk(3).cover
    assert audit(C, False, (1, 0)) == {0: 24, 1: 25, 2: 18, 3: 12}
    assert audit(C, True, (1, 0)) == {0: 30, 1: 55, 2: 12}
    assert find_placement(C, False) == (1, 60)
    assert find_placement(C, True) == (35, 93)
    assert audit(C, False, (1, 60)) == {0: 24, 1: 13, 2: 42}
    assert audit(C, True, (35, 93)) == {0: 18, 1: 79}

    codec = CMTransfer(C.pair)
    G, H = C.marks
    E, F = codec.source, codec.target
    Q = (86, 56)
    assert E.mul(14, G) == (25, 67) and E.mul(15, G) == (53, 53)
    assert F.mul(76, H) == Q
    assert codec.preimages(Q) == [(4, (25, 67)), (5, (53, 53))]
    for k, tick in ((14, 2051), (15, 7581)):
        assert C.scalar_tick(k, 76) == tick
        assert C.points(C.join(k, 76)) == (E.mul(k, G), Q)
    assert C.to_inner(C.join(14, 0)).point == (82, 92)
    for name in FACTORS:
        cover = EisensteinCover.from_pi(Curve.named(name).pi)
        for reverse in (False, True):
            codec = CMTransfer(cover.pair, reverse)
            for i in (1, 2, 17):
                P = codec.source.mul(i, cover.marks[int(reverse)])
                assert codec.decode_compact(*codec.encode_compact(P)) == P
    print('Named samples passed')
