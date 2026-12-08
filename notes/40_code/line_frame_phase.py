"""Note 40: the resolvent phase, predicted from the integral frame's CONTENT IDEAL
(no eigenline discrete log, no marked x-coordinate). Expert-resolved closure of note
39's open piece. Run: python3 draft/notes/40_code/line_frame_phase.py

Setup = note 39: E: y^2 = x^3 + 3 over F_7, psi(x,y) = (2x, y), eta = 2; levels ell =
13 (target degree 12) and ell = 19 (target degree 3), both Frobenius lines.

Predictor (frame side, over Z[omega], independent of the pairing and of the point's
coordinates): for a point P on an eigenline, identify its Frobenius eigenvalue r by the
Frobenius test Frob_p(P) = [r]P. The EIGENSPACE frame is the annihilator ideal
    I_r = (ell, pi - r),   pi = Frobenius in Z[omega]   (here pi = omega - 2),
built by Frame.line_frame(base_curve, ell, r). Its content scalar s generates the
degree-one prime acting trivially on that line, and Frame.line_eigenvalue() reads the
CM eigenvalue lambda_r with omega - lambda_r in (s): psi = [omega] acts as [lambda_r] on
the line. With h = 7^(k/3) mod ell the order-three target Frobenius, pick e in {1,2} by
lambda_r = h^e mod ell. The claim verified: for t = e_ell(P,Q) (Q on the opposite line),
    A_j(e_ell(psi P, Q)) = eta^(e j) A_j(t),   j = 1, 2,
for every nonzero P on each line -- including when a mode vanishes. 48 checks at level
13, 72 at level 19. The prediction uses neither x(psi P)/x(P) nor the enumeration scalar.
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from draft import Curve                                     # noqa: E402
from draft.extension import ExtensionCurve                  # noqa: E402
from draft.frame import Frame                               # noqa: E402


def difference(ec, P, Q):
    return ec.add(P, (Q[0], -Q[1]) if Q else None)


def generator(ec, ell, eigen, other):
    cofactor = ec.order()
    while cofactor % ell == 0:
        cofactor //= ell
    for _ in range(100):
        P = ec.mul(cofactor, ec._random_point())
        if not P:
            continue
        P = difference(ec, tuple(z ** 7 for z in P), ec.mul(other, P))
        if not P:
            continue
        while (nxt := ec.mul(ell, P)) is not None:
            P = nxt
        assert tuple(z ** 7 for z in P) == ec.mul(eigen, P)
        return P
    raise ValueError("failed to sample an eigenvector")


def run(base, ell, degree, k, eigenvalues):
    ec = ExtensionCurve(base, degree)
    F = ec.F
    eta = F.embed(2)                                        # = beta, the marked cube root
    h = pow(7, k // 3, ell)                                 # order-3 target Frobenius
    frob = lambda P: tuple(z ** 7 for z in P)

    def mode(j, v):                                         # resolvent A_j in the target
        return sum((eta ** ((-j * r) % 3) * v ** pow(h, r, ell) for r in range(3)), F.zero())

    lines = [generator(ec, ell, r, s) for r, s in (eigenvalues, eigenvalues[::-1])]
    total = 0
    for index, _r_enum in enumerate(eigenvalues):
        G, Q = lines[index], lines[1 - index]
        for a in range(1, ell):
            P = ec.mul(a, G)
            # --- identify the eigenvalue r from P by the Frobenius test (no pairing) ---
            r = next(rr for rr in eigenvalues if frob(P) == ec.mul(rr, P))
            # --- frame-side predictor: content ideal I_r = (ell, pi - r) over Z[omega] ---
            fr = Frame.line_frame(base, ell, r)
            lam = fr.line_eigenvalue()                      # psi acts as [lam] on this line
            assert fr.s.norm() == ell                       # content generates a norm-ell prime
            e = 1 if lam == h % ell else 2
            assert lam == pow(h, e, ell)
            # --- the CM rotation really is [lam] on the point; phase check in the target --
            rotated = (eta * P[0], P[1])
            assert rotated == ec.mul(lam, P)
            t, u = ec.weil_pairing(P, Q, ell), ec.weil_pairing(rotated, Q, ell)
            assert t != F.one() and t ** ell == F.one()
            for j in (1, 2):
                assert mode(j, u) == eta ** ((e * j) % 3) * mode(j, t)
                total += 1
    print(f"level {ell} (target degree {k}): phase law verified from the content ideal "
          f"on both lines, {total} checks; lambda_r/e taken from Frame.line_frame, "
          f"NOT from x(psiP)/x(P) or the enumeration scalar")


def main() -> None:
    random.seed(40)
    base = Curve.toy(7, 3)
    run(base, 13, 12, 12, (1, 7))
    run(base, 19, 9, 3, (5, 9))
    print("OK: the integral frame's content ideal independently predicts the resolvent phase")


if __name__ == "__main__":
    main()
