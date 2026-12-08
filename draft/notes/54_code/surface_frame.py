"""Note 54: the surface-side Gaussian frame. For p = 3 mod 4 (p inert in Z[i]),
Z[i]/(p) = F_{p^2}, so a point of a j=0 curve over F_{p^2} lifts into Z[i]^2 and frames
into P^1(Z[i]) -- the DEGREE-2-residue analogue of frame.py's degree-1 F_p frame over
the split prime pi of Z[omega]. A point of E'(F_{p^2}) IS a point of the Weil-restriction
surface Res_{F_{p^2}/F_p}E' = E x E (note 29); this frames it via Z[i] = Z[omega][J], J=[i].

Verifies on toy p=79: lift round-trip + mu_4-equivariance of xi_i, frames of ACTUAL
curve points (round-trip through the frame), depth O(log q).

Run:  python3 draft/notes/54_code/surface_frame.py
"""
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft.gauss import Zi, GaussFrame, lift_fp2, UNITS      # noqa: E402


# F_{p^2} = Z[i]/(p), p = 3 mod 4: elements are Zi with coords in [0, p).
def fmul(x, y, p):
    z = x * y
    return Zi(z.a % p, z.b % p)


def fred(x, p):
    return Zi(x.a % p, x.b % p)


def main() -> None:
    p = 79
    assert p % 4 == 3                                        # p inert => Z[i]/(p) = F_{p^2}
    q = p * p

    # (1) xi_i round-trip over all of F_{p^2}, and mu_4-equivariance xi_i(u*x)=u*xi_i(x).
    random.seed(0)
    for _ in range(3000):
        z = Zi(random.randrange(p), random.randrange(p))
        L = lift_fp2(z, p)
        assert fred(L, p) == z
        for u in UNITS:
            assert lift_fp2(fmul(u, z, p), p) == u * L

    # (2) frame ACTUAL points of y^2 = x^3 + 3 over F_{p^2}; round-trip through the frame.
    b = Zi(3, 0)
    sqrt = {}
    for a in range(p):
        for c in range(p):
            s = Zi(a, c)
            sqrt.setdefault(fmul(s, s, p), s)
    pts, xi = [], 0
    while len(pts) < 40 and xi < q:
        x = Zi(xi % p, xi // p)
        rhs = fred(fmul(fmul(x, x, p), x, p) + b, p)
        if rhs in sqrt:
            pts.append((x, sqrt[rhs]))
        xi += 1
    assert pts

    depths = []
    for (x, y) in pts:
        fr = GaussFrame.from_fp2(x, y, p)
        v0, v1 = fr.vector                                   # faithful: v = s * p(W)
        assert fred(v0, p) == x and fred(v1, p) == y         # round-trip through the frame
        depths.append(fr.depth())

    bound = int(math.log(q) / 1.3169578969248166) + 1        # inverse regulator of Q(sqrt3)
    assert max(depths) <= bound
    print(f"F_{{{p}^2}} = Z[i]/({p}) (inert, p=3 mod4): xi_i round-trip + mu_4-equivariance OK")
    print(f"framed {len(pts)} curve points; depth {min(depths)}..{max(depths)} <= bound {bound}")
    print("surface (Res E') point -> Z[i] frame: the degree-2-residue analogue of frame.py")


if __name__ == "__main__":
    main()
