"""Note 56: the (A_0, A_1, A_2) dynamics under [m] (candidate-1 probe).

With t = e(P,Q), [m]P -> t^m, so A_j([m]P) = A_j(t^m) = sum_r eta^{-jr} (sigma^r t)^m is a
WEIGHTED POWER SUM of the orbit roots {t, sigma t, sigma^2 t}. Every weighted power sum of
the roots of the orbit cubic X^3 - S X^2 + S^q X - 1 obeys that cubic's linear recurrence,
so:

  (1) all three modes obey the SAME order-3 XTR recurrence u_m = S u_{m-1} - S^q u_{m-2}
      + u_{m-3}, differing only in seeds -> an ORIENTED ladder exists;
  (2) BUT inverse finite Fourier t = (A_0+A_1+A_2)/3 shows the modes merely REPACKAGE t,
      so the oriented ladder = powering t in F_{p^k}: no compression, no new operator;
  (3) sigma-structure: A_0 = trace is sigma-INVARIANT (in F_{p^{k/3}}, the compressed
      field); A_1, A_2 are sigma-EIGENVECTORS (eigenvalues eta, eta^2) living in the FULL
      F_{p^k}. Compression = sigma-invariance = the trace; orientation = the eigencomponent
      = inherently full-field. You get cheap-[m] compression OR orientation, never both.
Recovering the index a from the modes = recovering it from t = the dlog (no missing locus).

Run:  python3 draft/notes/56_code/mode_ladder.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                      # noqa: E402
from draft.cmtrace import CMTrace                            # noqa: E402
from draft.symplectic import TorsionNavigator                # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)                                      # #E = ell = 13, k = 12
    nav = TorsionNavigator(E)
    cm = CMTrace(nav)
    EC, F, ell, q, e1 = nav.EC, cm.F, cm.ell, cm.q, cm._e1   # sigma = ^{p^{k/3}} = ^{e1}
    g1, inv3 = nav.G, cm._inv3

    for a in (1, 2, 5, 7, 11):
        P = EC.mul(a, g1)
        S, Sq = cm.trace(P), cm.trace(P) ** q

        # (1) all three modes obey the SAME recurrence (char poly = orbit cubic), 3 seeds
        u = [list(cm.modes(None)), list(cm.modes(P)), list(cm.modes(EC.mul(2, P)))]
        for _ in range(3, ell):
            u.append([S * u[-1][j] - Sq * u[-2][j] + u[-3][j] for j in range(3)])
        for m in range(ell):
            assert tuple(u[m]) == tuple(cm.modes(EC.mul(m, P) if m else None))

        # (2) inverse Fourier: modes repackage t exactly (so the ladder == powering t)
        t = nav.weil(P, cm.Q)
        A0, A1, A2 = cm.modes(P)
        assert inv3 * (A0 + A1 + A2) == t

        # (3) sigma-structure: A_0 invariant (in the compressed field), A_1/A_2 eigenvectors
        assert A0 ** e1 == A0                                # sigma-invariant: A_0 in F_{p^{k/3}}
        assert A1 ** e1 == cm._eta * A1                      # sigma A_1 = eta A_1 (full field)
        assert A2 ** e1 == cm._eta ** 2 * A2                 # sigma A_2 = eta^2 A_2
        assert A1 != F.zero() and A1 ** e1 != A1             # A_1 NOT in the compressed field

    print("(1) all three modes obey the SAME XTR recurrence (orbit cubic), 3 seeds -> oriented ladder")
    print("(2) t = (A_0+A_1+A_2)/3: modes repackage t, so the ladder = powering t in F_{p^k} (no compression)")
    print("(3) A_0 sigma-invariant (compressed field); A_1,A_2 sigma-eigenvectors (full F_{p^k})")
    print("=> compression XOR orientation; recovering the index from the modes = the dlog")


if __name__ == "__main__":
    main()
