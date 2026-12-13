"""Compressed projective residue tree for a registered set of CF tails."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft.eis_canon import Fold, Vec, _fold, is_canonical
from draft.eisenstein import ONE, TAU, W, ZERO, Eis


def determinant(left: Vec, right: Vec) -> Eis:
    a, c = left
    b, d = right
    return a * d - c * b


def residue(value: Eis, modulus: Eis) -> Eis:
    num = value * modulus.conj()
    norm = modulus.norm()
    return value - Eis(num.a // norm, num.b // norm) * modulus


def projective_label(a: Eis, c: Eis, prime: Eis, depth: int) -> tuple[bool, Eis]:
    modulus = prime**depth
    denominator_unit = not prime.divides(c)
    numerator, denominator = (a, c) if denominator_unit else (c, a)
    units = modulus.norm() - (prime**(depth - 1)).norm()
    ratio = numerator * pow(denominator, units - 1, modulus)
    return denominator_unit, residue(ratio, modulus)


@dataclass(frozen=True)
class Node:
    depth: int
    representative: Vec
    children: tuple[Node, ...] = ()
    indices: tuple[int, ...] = ()


class ResidueTree:
    """Index locally primitive columns through a chosen prime-power depth."""

    def __init__(self, prime: Eis, depth: int, columns: list[Vec]):
        self.prime = prime
        self.cap = depth
        self.root = self._build(list(enumerate(columns))) if columns else None

    def shared_depth(self, left: Vec, right: Vec) -> int:
        det = determinant(left, right)
        lo, hi = 0, self.cap + 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if (self.prime**mid).divides(det):
                lo = mid
            else:
                hi = mid
        return lo

    def _build(self, entries: list[tuple[int, Vec]]) -> Node:
        rep = entries[0][1]
        depth = min(self.shared_depth(rep, col) for _, col in entries)
        if depth == self.cap:
            return Node(depth, rep, indices=tuple(i for i, _ in entries))

        modulus = self.prime**(depth + 1)
        buckets: list[list[tuple[int, Vec]]] = []
        for entry in entries:
            for bucket in buckets:
                if modulus.divides(determinant(entry[1], bucket[0][1])):
                    bucket.append(entry)
                    break
            else:
                buckets.append([entry])
        return Node(depth, rep, tuple(self._build(bucket) for bucket in buckets))

    def lookup(self, query: Vec) -> tuple[int, ...]:
        node = self.root
        while node is not None:
            if not (self.prime**node.depth).divides(determinant(query, node.representative)):
                return ()
            if not node.children:
                return node.indices
            modulus = self.prime**(node.depth + 1)
            node = next((child for child in node.children
                         if modulus.divides(determinant(query, child.representative))), None)
        return ()


def transport(fold: Fold, column: Vec) -> Vec:
    a, b, c, d = fold
    x, y = column
    return a * x + b * y, c * x + d * y


def check_jumps(prime: Eis) -> None:
    split, cap = 9, 24
    tails = [(ONE, ZERO), (ZERO, ONE), (prime**split, ONE), (prime**cap, ONE)]
    tree = ResidueTree(prime, cap, tails)
    assert tree.root is not None and tree.root.depth == 0
    _, cluster = tree.root.children
    assert cluster.depth == split
    assert [leaf.depth for leaf in cluster.children] == [cap, cap]
    assert tree.lookup((prime**(split - 1), ONE)) == ()  # fails inside the first jump
    assert tree.lookup((prime**(cap - 1), ONE)) == ()  # fails inside the next jump
    assert tree.lookup((ZERO, ONE)) == (1, 3)  # indistinguishable at the chosen cap

    probes = tails + [(prime**j, ONE) for j in range(cap + 1)]
    probes += [(-x, -y) for x, y in probes]
    prefix = [W, Eis(3), Eis(2, 3)]
    assert is_canonical(prefix)
    fold = _fold(prefix)
    a, b, c, d = fold
    inverse = (d, -b, -c, a)  # the omitted determinant is a projective unit
    transported = [transport(fold, col) for col in tails]
    other = ResidueTree(prime, cap, transported)
    for left, right in combinations(probes, 2):
        det = determinant(left, right)
        expected = max(j for j in range(cap + 1) if (prime**j).divides(det))
        assert tree.shared_depth(left, right) == expected
        assert other.shared_depth(transport(fold, left), transport(fold, right)) == expected
    modulus = prime**cap
    for query in probes:
        expected = tuple(i for i, col in enumerate(tails)
                         if modulus.divides(determinant(query, col)))
        target = transport(fold, query)
        assert tree.lookup(query) == other.lookup(target) == expected
        assert tree.lookup(transport(inverse, target)) == expected

    blocks = [[modulus, modulus], [modulus], [prime**split + modulus], [2 * modulus]]
    for index, block in enumerate(blocks):
        word = prefix + block
        assert is_canonical(word)
        a, _, c, _ = _fold(word)
        assert index in tree.lookup(transport(inverse, (a, c)))
    print(f"{prime}: projective residue paths 0 -> {split} -> {cap}, checked hits and skipped-edge misses")


def check_two_digit_coverage(prime: Eis, digits: list[Eis]) -> None:
    depth = 3
    modulus = prime**depth
    residues = [sum((d * prime**i for i, d in enumerate(word)), ZERO)
                for word in product(digits, repeat=depth)]
    targets = [(x, ONE) for x in residues]
    targets += [(ONE, y) for y in residues if prime.divides(y)]
    assert len(targets) == (len(digits) + 1) * len(digits)**(depth - 1)

    def large_lift(digit: Eis) -> Eis:
        while digit.norm() <= 4:
            digit += modulus
        return digit

    prefix = [W, Eis(3)]
    fold = _fold(prefix)
    for x, y in targets:
        q, r = (x - ONE, ONE) if y == ONE else (ZERO, y)
        word = prefix + [large_lift(q), large_lift(r)]
        assert is_canonical(word)
        a, _, c, _ = _fold(word)
        assert modulus.divides(determinant((a, c), transport(fold, (x, y))))
    print(f"{prime}: two canonical digits reach all {len(targets)} projective labels at residue depth {depth}")


if __name__ == "__main__":
    for prime, digits in ((TAU, [ZERO, ONE, -ONE]), (Eis(2), [ZERO, ONE, W, ONE + W])):
        check_jumps(prime)
        check_two_digit_coverage(prime, digits)
