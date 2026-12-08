"""Note 33: the a^2-law test for an additive crossing, on frame observables.

An additive crossing c: G1 -> G2 forces its pairing observable q(P)=e(P,c(P)) to obey
    q([a]P) = q(P)^{a^2}                               (degree 2 under elliptic [a]),
because q([a]P)=e([a]P,[a]c(P))=e(P,c(P))^{a^2}. For an F_ell-valued observable f with
q=zeta^f this is f([a]G)=a^2 f(G). It is NECESSARY, and on a cyclic prime-order G1 also
SUFFICIENT for existence (a valid q with q(G)!=1 defines the crossing). A necessary
parity signature is evenness, f(-P)=f(P), since a^2=(-a)^2.

This script tests every frame/torus observable of G1 points for the law. Verdict
(verified p=13,103): s_x and Nnorm are EVEN (the [-1] CM-unit / Kummer level, note 15)
but NO frame quantity satisfies the a^2-law or is even affine in a^2 -- the frame reaches
the {+-1} level, not the squaring a->a^2. So the frame/torus do not supply the crossing.

Run:  python3 draft/notes/33_code/a2_law.py [--p 103 --b 21]
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, Frame                            # noqa: E402


def observables(E: Curve, P: tuple[int, int]) -> dict[str, int]:
    x, y = P
    ell, sev = E.order, E.scalar_ev
    fr = Frame.from_xy(E, P)
    A, C = fr.slope
    dC = sev(C)
    return {
        "content": sev(fr.s),
        "Nnorm": fr.s.norm() % ell,                       # relative norm of the content
        "sx": sev(E.lift(x)),
        "sy": sev(E.lift(y)),
        "slope": (sev(A) * pow(dC, -1, ell)) % ell if dC else -1,
    }


def fit_affine_in_a2(vals: dict[int, int], ell: int) -> bool:
    """Is f([a]G) = alpha*a^2 + gamma (mod ell) for all a? (affine in a^2 = the law up to
    a constant). Solve from a=1,2; verify on all. (Diagnostic only: at tiny ell the few
    distinct a^2 values let a 2-parameter fit pass spuriously -- trust it at ell >~ 50.)"""
    rows = [[(a * a) % ell, 1, vals[a]] for a in (1, 2)]
    # 2x2 solve for (alpha, gamma)
    (p1, _, y1), (p2, _, y2) = rows
    det = (p1 - p2) % ell
    if det == 0:
        return False
    alpha = ((y1 - y2) * pow(det, -1, ell)) % ell
    gamma = (y1 - alpha * p1) % ell
    return all(vals[a] == (alpha * a * a + gamma) % ell for a in range(1, ell))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=103)
    ap.add_argument("--b", type=int, default=21)
    a = ap.parse_args()
    E = Curve.toy(a.p, a.b)
    ell = E.order
    G = E.all_points()[0]
    pts = [None] * ell
    Q = G
    for i in range(1, ell):
        pts[i] = Q
        Q = E.add(Q, G)
    F = {i: observables(E, pts[i]) for i in range(1, ell)}
    keys = list(F[1])
    print(f"E/F_{a.p} (b={a.b}), ell={ell}; frame observables under elliptic [a]:")
    print(f"  {'quantity':8}  {'even':5}  {'a^2-law':7}  {'affine-in-a^2':13}")
    pure_laws = 0
    for k in keys:
        vals = {i: F[i][k] for i in range(1, ell)}
        even = all(vals[i] == vals[(ell - i) % ell] for i in range(1, ell) if (ell - i) % ell)
        a2 = all(vals[i] == (i * i * vals[1]) % ell for i in range(1, ell))
        aff = fit_affine_in_a2(vals, ell)
        pure_laws += a2
        print(f"  {k:8}  {str(even):5}  {str(a2):7}  {str(aff):13}")
    # robust verdict: parity survives (Kummer / [-1] CM unit); the pure a^2 law never does
    assert F[1]["sx"] == F[(ell - 1) % ell]["sx"]          # s_x even (the Kummer level)
    assert not F[1]["content"] == F[(ell - 1) % ell]["content"]   # content NOT even
    assert pure_laws == 0                                  # no observable has the pure a^2-law
    print("verdict: frame reaches the {+-1} (Kummer) level; no a^2-law -> no frame-supplied crossing")


if __name__ == "__main__":
    main()
