"""Prime powers for split and norm-one actions, oriented as in AUTOS.md."""
from dataclasses import dataclass
from functools import lru_cache

from .parameters import CURVES


# Index by the integer being factored, so reconstructed and reversed models
# share the same data even without a curve name.
_KNOWN = {
    params[key] + delta: tuple(params[side + suffix].items())
    for params in CURVES.values()
    for side, key in (("p", "p"), ("q", "n"))
    for delta, suffix in ((-1, "_minus"), (1, "_plus"))
}


@lru_cache(maxsize=128)
def _factor_items(n: int) -> tuple[tuple[int, int], ...]:
    if n in _KNOWN:
        return _KNOWN[n]
    if n < 1:
        raise ValueError("expected a positive order")
    from sympy import factorint
    return tuple(sorted((int(r), int(e)) for r, e in factorint(n).items()))


def factor_powers(n: int) -> dict[int, int]:
    """Fresh prime-to-exponent map. Unlisted orders are factored on demand."""
    return dict(_factor_items(n))


@dataclass(frozen=True)
class OrderFactors:
    """p is the field size and q the group order of the current outer curve."""
    p: int
    q: int

    @property
    def p_minus(self) -> dict[int, int]:
        return factor_powers(self.p - 1)

    @property
    def p_plus(self) -> dict[int, int]:
        return factor_powers(self.p + 1)

    @property
    def q_minus(self) -> dict[int, int]:
        return factor_powers(self.q - 1)

    @property
    def q_plus(self) -> dict[int, int]:
        return factor_powers(self.q + 1)
