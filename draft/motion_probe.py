"""Controlled starts for a shared affine update (note 177)."""
from .eisenstein import ONE, W, Eis


def affine_probe(cover, observe, points):
    """Return the multiplier applied to the marks and the translation as points.

    Assume observe(X) = a X + B on the pair. No scalar labels required.
    """
    pair = cover.pair
    Y = observe(points)
    shifted = observe(pair.add(points, cover.marks))
    rotated = observe(pair.act(W, points))
    slope = pair.add(shifted, pair.act(-ONE, Y))
    drift = pair.add(rotated, pair.act(-W, Y))
    # (1-w)(2+w) = 3, invertible on both prime-order groups.
    inverse = Eis(pow(3, -1, cover.modulus)) * (2+W)
    return slope, pair.act(inverse, drift)


def jet_probe(jets, observe, points, *, marked=False):
    """Read (linear, offset) as common residues from two lifted evaluations.

    Assume observe implements JetCover.move with fixed unknown parameters.
    Use a pure kernel displacement by default, or a marked unit displacement.
    Verify agreement on both observations, including their affine reductions.
    """
    X = jets.lift(points)
    K = (jets.from_address(ONE) if marked else
         (jets.outer.join(None, 1), jets.inner.join(None, 1)))
    X1 = jets.add(X, K)
    Y, Y1 = observe(X), observe(X1)

    def digits(state):
        return jets.inner.split(state[1])[1], jets.outer.split(state[0])[1]

    def combine(k, a):
        q, p = jets.inner.kernel_order, jets.outer.kernel_order
        return Eis(a+p*((k-a)*pow(p, -1, q) % q)) % (jets.cover.period**jets.level)

    b, end = digits(Y), digits(Y1)
    linear = combine(end[0]-b[0], end[1]-b[1])
    offset = combine(*b)
    if jets.move(X, linear, offset) != Y or jets.move(X1, linear, offset) != Y1:
        raise ValueError("observations disagree with a shared lifted update")
    return linear, offset
