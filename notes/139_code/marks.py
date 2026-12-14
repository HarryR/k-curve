"""Six modes with G and 2G. Run python3 -Werror -m notes.139_code.marks."""
from unittest.mock import patch

from draft import Curve, K1Phase, TranslationSpectrum
from draft.k1_phase import FACTORS


def factored(E, P, mark):
    """Closed forms for the DFT of the six translated abscissas."""
    x, y = P
    X, Y = mark
    p, b = E.p, E.b
    r, s = pow(x, 3, p), pow(X, 3, p)
    inv = pow(r-s, -2, p)
    return tuple(f*inv % p for f in (
        x*(s*s+4*b*s+5*r*s+2*b*r),
        -2*X*Y*y*(s+2*r),
        3*x*x*X*X*(r+s+2*b),
        -2*x*Y*y*(2*s+r),
        X*(r*r+4*b*r+5*s*r+2*b*s),
        -6*x*x*X*X*y*Y,
    ))


def symmetric_ratio(ring, P):
    p = ring.curve.p
    f = ring.modes(ring.samples(P))
    return -f[2]*pow(f[5], -1, p) % p


def rejected(first, readings, other, second):
    try:
        first.recover_pair(readings, other, second)
    except ValueError:
        return
    raise AssertionError("accepted inconsistent rings")


def check(name):
    k = K1Phase(name)
    E, G = k.curve, k.walk.start
    p = E.p
    A = TranslationSpectrum(E, G)
    B = TranslationSpectrum(E, E.add(G, G))
    C = TranslationSpectrum(E, E.add(G, B.mark))
    assert A.mark[0]**3 % p != B.mark[0]**3 % p
    # Compare the two common lifts and a different lift with the same outer point.
    assert k.lift_scalar(2) == 2
    assert k.labels(2+k.curve.order)[0] == 2
    assert k.labels(2+k.curve.order)[1] != 2
    assert k.angle(2) == 2*k.angle(1) % k.modulus

    with patch.object(E, "mul", side_effect=AssertionError("unexpected point multiplication")), \
         patch.object(E, "scalar_ev", side_effect=AssertionError("unexpected label")):
        for P in (None, *A.steps, *B.steps):
            assert A.recover_pair(A.samples(P), B, B.samples(P)) == P
        P = C.mark
        readings = []
        ab = symmetric_ratio(A, B.mark)
        for i in range(66):
            x, y = P
            z, w = A.samples(P), B.samples(P)
            assert A.recover_pair(z, B, w) == B.recover_pair(w, A, z) == P
            for ring, samples in ((A, z), (B, w)):
                X, Y = ring.mark
                f = ring.modes(samples)
                assert f == factored(E, P, ring.mark) and f[5] == ring.orientation(samples)
                assert (f[2]+f[5])*(y+Y)**2 % p == 3*x*x*X*X % p
                assert (f[2]-f[5])*(y-Y)**2 % p == 3*x*x*X*X % p
                u, v = ring.ratios(samples)
                assert u*x*x % p == (2*x**3+X**3) % p
                assert v*y % p == (y*y+Y*Y) % p
            # Three pairwise readings satisfy the Gram determinant identity.
            a, b = symmetric_ratio(A, P), symmetric_ratio(B, P)
            assert (1 + 2*a*b*ab - a*a - b*b - ab*ab) % p == 0
            # Differential addition predicts each doubled-reference measurement.
            for h, t, (X, _) in zip(z, w, A.steps):
                assert (t+x)*(h-X)**2 % p == 2*(h*X*(h+X)+2*E.b) % p
            if i:
                # 3G tests the interpolation out of sample.
                extra = C.samples(P)
                assert C.modes(extra) == factored(E, P, C.mark)
                assert A.recover_pair(z, C, extra) == P
                s, t, h = (pow(r.mark[0], 3, p) for r in (A, B, C))
                for u, v, w3 in zip(A.ratios(z), B.ratios(w), C.ratios(extra)):
                    assert (w3*(t-s) - u*(t-h) - v*(h-s)) % p == 0
            readings.append((x, y))
            P = E.add(P, G)

        rejected(A, z, A, z)
        rejected(A, z, B, B.samples(P))
        rejected(A, z, B, tuple((v+1) % p for v in w))
        ratios = [len({b*pow(a, -1, p) % p for a, b in zip(values, values[1:])})
                  for values in zip(*readings)]
        assert min(ratios) > 1
        print(name, "66 two-mark inversions and triangles, 65 third-mark checks,",
              "13 exceptions, distinct x/y ratios", ratios)


if __name__ == "__main__":
    for curve_name in FACTORS:
        check(curve_name)
