"""Find short strided covers of lift boxes using anchored pairing ratios."""
from collections import defaultdict
from dataclasses import dataclass
from math import gcd, isqrt, sqrt
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "71_code"))

from region_transport import lift_box, lift_box_cover

from draft import Curve, TorsionNavigator
from draft.extension import Fqe


class PairingOnlyNavigator(TorsionNavigator):
    DLOG_CAP = 0


@dataclass
class BoundedOffsets:
    length: int
    width: int
    small: dict[Fqe, int]
    jump: Fqe
    shift: Fqe

    @classmethod
    def precompute(cls, generator: Fqe, order: int, stride: int, length: int) -> "BoundedOffsets":
        """Prepare lookup of h in [1-length, length-1] for (generator**stride)**h."""
        size = 2 * length - 1
        if not 1 <= size <= order:
            raise ValueError("the signed offset range must fit within the group order")
        if gcd(stride, order) != 1:
            raise ValueError("stride must be invertible modulo the order")
        width = isqrt(size - 1) + 1
        step = generator ** (stride % order)
        small = {}
        value = generator.F.one()
        for low in range(width):
            small[value] = low
            value *= step
        return cls(length, width, small, value.inv(), step ** (length - 1))

    def lookup(self, ratio: Fqe) -> tuple[int | None, int]:
        """Return the bounded relative offset and the number of table probes."""
        size = 2 * self.length - 1
        value = ratio * self.shift
        scans = (size + self.width - 1) // self.width
        for high in range(scans):
            low = self.small.get(value)
            if low is not None:
                position = high * self.width + low
                if position < size:
                    return position - (self.length - 1), high + 1
            value *= self.jump
        return None, scans

    def cover_bounds(self, ratios: list[Fqe]) -> tuple[tuple[int, int] | None, int]:
        """Find the shortest run covering the ratios and the anchor at offset zero."""
        lo = hi = probes = 0
        for ratio in ratios:
            offset, count = self.lookup(ratio)
            probes += count
            if offset is None:
                return None, probes
            lo = min(lo, offset)
            hi = max(hi, offset)
        return ((lo, hi) if hi - lo < self.length else None), probes


def check_curve(p: int, b: int) -> None:
    curve = Curve.toy(p, b)
    nav = PairingOnlyNavigator(curve)
    base_generator = nav.EC.to_base(nav.G)
    z = nav.zeta
    order = nav.ell
    length = 2 * isqrt(order)
    side = max(3, 2 * isqrt(isqrt(p)) - 4)
    eigenvalue = curve.glv_lambda()
    strides = {3**j * pow(eigenvalue, k, order) % order
               for j in range(4) for k in range(3)}
    strides = sorted({min(d, order - d) for d in strides})
    plans = {d: BoundedOffsets.precompute(z, order, d, length) for d in strides}

    groups = defaultdict(list)
    for s in Random(72).sample(range(1, order), min(order // 4, 48)):
        point = curve.mul(s, base_generator)
        groups[lift_box(curve, point, side)].append((s, point))

    cases = []
    probes = 0
    for box, seeds in groups.items():
        cell, _ = lift_box_cover(curve, {box}, side)
        if not cell - {point for _, point in seeds}:
            continue
        scalar, anchor = seeds[0]
        normalize = (z**scalar).inv()
        ratios = [nav.weil(nav.EC.embed(point), nav.R) * normalize
                  for point in sorted(cell) if point != anchor]
        covers = {}
        for d, plan in plans.items():
            bounds, count = plan.cover_bounds(ratios)
            probes += count
            if bounds is not None:
                covers[d] = bounds
        cases.append((scalar, cell, covers))
        if len(cases) == 8:
            break

    # Construct the independent scalar oracle only after the cover decisions.
    oracle = {curve.mul(a, base_generator): a for a in range(order)}
    centered = 0
    for scalar, cell, actual in cases:
        expected = {}
        for d in strides:
            inv = pow(d, -1, order)
            offsets = [(oracle[point] - scalar) * inv % order for point in cell]
            signed = [h if h <= order // 2 else h - order for h in offsets]
            lo, hi = min(signed), max(signed)
            if hi - lo < length:
                expected[d] = lo, hi
        assert actual == expected
        centered += any(-(length // 2) <= lo <= hi < length - length // 2
                        for lo, hi in actual.values())

    found = sum(bool(covers) for _, _, covers in cases)
    print(f"Pairing order {order}, length cap {length}: {found}/{len(cases)} boxes covered, "
          f"{centered}/{len(cases)} with a centered run")
    print(f"  entries per stride / sqrt(order): {plans[strides[0]].width / sqrt(order):.2f}; "
          f"mean probes per box and stride / sqrt(order): {probes / len(cases) / len(strides) / sqrt(order):.2f}")
    print("  Every stride decision and endpoint agrees with the independent oracle.")


if __name__ == "__main__":
    for p, b in ((103, 5), (373, 6), (2143, 5)):
        check_curve(p, b)
