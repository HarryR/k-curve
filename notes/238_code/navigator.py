"""One-column closed walk on the 79-field toy. Run python3 -m notes.238_code.navigator."""
from draft import Curve
from .landscape import readings


def observe(P, G):
    """Return time-ordered (minus, plus, y) readings with no tick or second column."""
    E = Curve.toy(79, 3)
    if G is None or not E.on_curve(G) or not E.on_curve(P):
        raise ValueError("Expected a point and a nonidentity mark on the 79-field toy")
    doubled = E.add(P, P)
    first = E.add(doubled, G)
    second = E.add(first, G)
    half = E.mul(pow(2, -1, E.order), second)
    end = E.add(half, E.mul(-1, G))
    assert half == E.add(P, G) and end == P
    return tuple(tuple(readings(point, E.p))
                 for point in (P, doubled, first, second, half, end))


if __name__ == '__main__':
    mark = (50, 5)
    for step, row in zip(('start', 'double', '+G', '+G', 'halve', '-G'),
                         observe((25, 67), mark)):
        print(f'{step:6} {row}')
