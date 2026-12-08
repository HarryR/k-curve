"""Note 55: aligned addition on the CM-orbit trace quotient -- the consumer for the
nontrivial Fourier modes A_1, A_2 (note 34's Pi_j), resolving the notes 37/38 alignment
gap. New API: CMTrace.modes / CMTrace.trace_of_sum.

With sigma(t)=t^{p^{k/3}} and the unnormalized modes A_j(t)=sum_r eta^{-jr} sigma^r(t)
(A_0 = S, the XTR trace), finite-Fourier inversion gives

    3 S(tu) = S(t)S(u) + A_1(t)A_2(u) + A_2(t)A_1(u)

(all cross terms vanish by character orthogonality except the three with the SAME
conjugate index). With t=e(P,Q), u=e(R,Q) and e(P+R,Q)=tu, this computes S(P+R) from the
ORIENTED modes of P and R -- no new pairing. It is the binary-addition counterpart of
trace_ladder (powering): the ladder needs only S, addition needs the relative alignment
that the nontrivial modes carry. Orientation is never recovered FROM the trace.

Run:  python3 draft/notes/55_code/aligned_trace.py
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
    F, ell, e1, e2 = cm.F, cm.ell, cm._e1, cm._e2
    g1, Q = nav.G, cm.Q

    # (1) the identity directly on the order-ell target mu_ell = {zeta^a} (all 169 pairs)
    zeta = nav.weil(g1, Q)
    mu = [zeta ** a for a in range(ell)]

    def modes_of(t):
        orb = [t, t ** e1, t ** e2]
        return tuple(sum((cm._eta ** ((-j * r) % 3) * orb[r] for r in range(3)), F.zero())
                     for j in range(3))

    pairs = 0
    for t in mu:
        for u in mu:
            tu = t * u
            Stu = tu + tu ** e1 + tu ** e2
            At, Au = modes_of(t), modes_of(u)
            assert Stu == cm._inv3 * (At[0] * Au[0] + At[1] * Au[2] + At[2] * Au[1])
            pairs += 1

    # (2) the shipped API: trace_of_sum(modes(P), modes(R)) == trace(P+R), no new pairing
    checks = 0
    for a in range(1, ell):
        for b in range(1, ell):
            P, R = nav.EC.mul(a, g1), nav.EC.mul(b, g1)
            assert cm.trace_of_sum(cm.modes(P), cm.modes(R)) == cm.trace(nav.EC.add(P, R))
            checks += 1

    # (3) A_0 is the trace; and rotating BOTH inputs by psi leaves S(P+R) fixed,
    # rotating ONE changes it (the alignment is relative).
    assert cm.modes(g1)[0] == cm.trace(g1)
    P, R = g1, nav.EC.mul(2, g1)
    base = cm.trace_of_sum(cm.modes(P), cm.modes(R))
    assert cm.trace_of_sum(cm.modes(cm.psi(P)), cm.modes(cm.psi(R))) == base      # both: fixed
    assert cm.trace_of_sum(cm.modes(cm.psi(P)), cm.modes(R)) != base              # one: changes

    print(f"aligned-product identity verified on all {pairs} target pairs")
    print(f"CMTrace.trace_of_sum == trace(P+R) on {checks} point pairs (no new pairing)")
    print("both-rotate fixed, one-rotate changes: alignment is relative; orientation not "
          "recoverable from the trace")


if __name__ == "__main__":
    main()
