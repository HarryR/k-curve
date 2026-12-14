"""Implicit additive maps on paired points, specified by one image (note 171)."""
from __future__ import annotations

from dataclasses import dataclass

from .companion import CompanionPair, Pair
from .eisenstein import Eis
from .motion import _point


def _normalize(pair: CompanionPair, points: Pair) -> Pair:
    P, R = points
    return _point(pair.curve, P), _point(pair.companion, R)


@dataclass(frozen=True)
class PointAction:
    """The unique additive endomorphism taking a full source to its image.

    Equality of these records compares presentations, not abstract maps.
    No scalar index is stored. then() requires the actual middle point.
    """
    pair: CompanionPair
    source: Pair
    image: Pair

    def __post_init__(self):
        source = _normalize(self.pair, self.source)
        if None in source:
            raise ValueError("both source components must be nonzero")
        object.__setattr__(self, 'source', source)
        object.__setattr__(self, 'image', _normalize(self.pair, self.image))

    @property
    def invertible(self) -> bool:
        return None not in self.image

    def matches(self, command: Eis) -> bool:
        """Check a supplied action at the source, which determines the map."""
        return self.pair.act(command, self.source) == self.image

    def sample(self, command: Eis) -> tuple[Pair, Pair]:
        """One input-output pair, with input expressed relative to source."""
        return self.pair.act(command, self.source), self.pair.act(command, self.image)

    def rebase(self, unit: Eis) -> PointAction:
        """Move both endpoints, preserving the endomorphism."""
        return PointAction(self.pair, *self.sample(unit))

    def add(self, other: PointAction) -> PointAction:
        """Pointwise sum at a shared source."""
        if self.pair is not other.pair or self.source != other.source:
            raise ValueError("sum needs the same pair and source")
        return PointAction(self.pair, self.source, self.pair.add(self.image, other.image))

    def then(self, other: PointAction) -> PointAction:
        """Compose aligned images, first self then other."""
        if self.pair is not other.pair or self.image != other.source:
            raise ValueError("composition needs the same pair and a matching middle point")
        return PointAction(self.pair, self.source, other.image)

    def inverse(self) -> PointAction:
        """Reverse an invertible graph generator."""
        if not self.invertible:
            raise ValueError("a zero image component prevents inversion")
        return PointAction(self.pair, self.image, self.source)

    def product(self, other: PointAction, *, witness: Eis | None = None) -> PointAction:
        """Compose at a common mark with a known factor on each component.

        The witness's outer and inner actions can match different operands.
        Zero, identity and negation need no witness. No search is performed.
        """
        if self.pair is not other.pair or self.source != other.source:
            raise ValueError("product needs the same pair and source")
        labels = (None, None) if witness is None else self.pair.multipliers(witness)

        def component(E, G, P, Q, k):
            if P is None or Q is None:
                return None
            if P == G:
                return Q
            if Q == G:
                return P
            minus = E.mul(-1, G)
            if P == minus:
                return E.mul(-1, Q)
            if Q == minus:
                return E.mul(-1, P)
            if k is not None:
                known = E.mul(k, G)
                if known == P:
                    return E.mul(k, Q)
                if known == Q:
                    return E.mul(k, P)
            raise ValueError("need one matching factor on each unresolved component")

        curves = self.pair.curve, self.pair.companion
        result = tuple(map(component, curves, self.source, self.image, other.image, labels))
        return PointAction(self.pair, self.source, result)

    def agreement(self, other: PointAction) -> Eis:
        """Project onto exactly the inputs where these two actions agree."""
        if self.pair is not other.pair or self.source != other.source:
            raise ValueError("agreement needs the same pair and source")
        pi = self.pair.curve.pi
        return (pi*int(self.image[0] == other.image[0])
                + (1-pi)*int(self.image[1] == other.image[1]))

    def graph(self) -> ActionGraph:
        return ActionGraph(self.pair, self.source, self.image)


@dataclass(frozen=True)
class ActionGraph:
    """Two projective lines given by a common generator (input, output).

    A vertical local line is valid even though it is not a function.
    Equality compares generators, not the lines they span.
    """
    pair: CompanionPair
    source: Pair
    image: Pair

    def __post_init__(self):
        source = _normalize(self.pair, self.source)
        image = _normalize(self.pair, self.image)
        if any(x is None and y is None for x, y in zip(source, image)):
            raise ValueError("a local line needs a nonzero generator")
        object.__setattr__(self, 'source', source)
        object.__setattr__(self, 'image', image)

    @property
    def vertical(self) -> tuple[bool, bool]:
        return self.source[0] is None, self.source[1] is None

    def as_action(self) -> PointAction:
        return PointAction(self.pair, self.source, self.image)

    def transform(self, a, b, c, d) -> ActionGraph:
        """Apply (a*r+b)/(c*r+d) homogeneously, allowing vertical outputs."""
        a, b, c, d = (x if isinstance(x, Eis) else Eis(x) for x in (a,b,c,d))
        if 0 in self.pair.multipliers(a*d-b*c):
            raise ValueError("matrix must be invertible on both components")

        def row(u, v):
            return self.pair.add(self.pair.act(u, self.image), self.pair.act(v, self.source))

        return ActionGraph(self.pair, row(c,d), row(a,b))
