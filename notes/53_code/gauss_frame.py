"""Note 53: the Z[i] (Gaussian) canonical CF frame -- the Q(i) counterpart of the
Z[omega] frame -- and its wiring to the torus (the crossing direction, note 52).

Verifies: (1) round-trip + prefix-closure of the canonical Gaussian CF over a census;
(2) exactness of the Z[zeta_12] -> Z[i] module coordinates; (3) the named torus moves
get Gaussian frames, with i acting as the mu_4 rotation on Gaussian coordinates.

Run:  python3 draft/notes/53_code/gauss_frame.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, Z12, Zi, GaussFrame                 # noqa: E402
from draft.gauss import address, is_canonical, _fold, _gcd, _exact_div, UNITS  # noqa: E402
from draft.torus import ONE12, ZETA12                        # noqa: E402


def _unit_mul(x: Zi, y: Zi) -> bool:
    return any(x == u * y for u in UNITS)


def main() -> None:
    # (1) canonical Gaussian CF: round-trip (fold recovers slope up to a unit) and the
    # prefix-closure property (every prefix of a canonical word is canonical).
    R = range(-6, 7)
    pts = [Zi(a, b) for a in R for b in R if (a or b)]
    rt = pref = 0
    for p in pts:
        for q in pts:
            g = _gcd(p, q)
            v = (_exact_div(p, g), _exact_div(q, g))
            w = address(*v)
            A, _, C, _ = _fold(w)
            assert _unit_mul(A, v[0]) and _unit_mul(C, v[1])
            assert is_canonical(w)
            rt += 1
            for k in range(len(w)):
                assert is_canonical(w[:k])
                pref += 1

    # (2) Z[zeta_12] = Z[i].1 (+) Z[i].zeta is exact: g0 + g1*zeta rebuilds U.
    import random
    random.seed(0)
    for _ in range(500):
        c = tuple(random.randint(-9, 9) for _ in range(4))
        U = Z12(*c)
        g0, g1 = U.gauss_coords()
        # g1*zeta: (x1+y1 i) zeta = x1 zeta + y1 zeta^3 zeta = x1 zeta + y1(zeta^2-1)
        rebuilt = Z12(g0.a - g1.b, g1.a, g1.b, g0.b)
        assert rebuilt == U

    # (3) named torus moves (note 52): i is a Gaussian scalar (slope oo), and i acts as
    # the mu_4 rotation on Gaussian coordinates -- iPi's coords = i * Pi's coords.
    E = Curve.toy(79, 3)
    pi = Z12.from_omega(E.pi.a, E.pi.b)
    I = Z12(0, 0, 0, 1)
    assert I.gauss_coords() == (Zi(0, 1), Zi(0, 0))          # i -> (i, 0): Gaussian scalar
    assert I.gauss_frame().depth() == 0                      # slope oo, no direction
    g0, g1 = pi.gauss_coords()
    h0, h1 = (I * pi).gauss_coords()
    assert (h0, h1) == (Zi(0, 1) * g0, Zi(0, 1) * g1)        # i-crossing = mu_4 turn
    assert pi.gauss_frame().depth() == 2 and (I * pi).gauss_frame().depth() == 2
    assert (I * pi).norm() == E.p * E.p                      # iPi: N = p^2 (note 29)

    print(f"Gaussian CF frame: {rt} round-trips, {pref} prefix-checks, all canonical")
    print(f"  pi   gauss=({g0},{g1}) depth 2;  i*pi gauss=({h0},{h1}) = i * pi-coords (mu_4 turn)")
    print("Z[i] frame + torus Q(i) wiring verified")


if __name__ == "__main__":
    main()
