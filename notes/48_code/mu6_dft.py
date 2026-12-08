"""Note 48: the per-curve mu_6 DFT of the coordinate projection -- the per-POINT mirror
of note 47's per-ENSEMBLE sextic selection rule.

Note 47 (over the prime ensemble): the six twists rotate the Frobenius angle through
mu_6; the m-th Hecke/Weyl harmonic S_m is twist-INVARIANT iff 6|m, else its mu_6
twist-AVERAGE is 0, and the un-pinned mu_6 phase is the sextic character chi_6 (finite
part of psi).

Here (one curve, over its points): Aut(E)=mu_6 acts on a point's orbit {g^i.P},
g = -omega (g^3=[-1], g^6=1). The coordinate-projection channels split by mu_6 harmonic:

  CLEAN (pure single harmonic, verified over ALL points):
    u = x^3  -> eigenvalue  1  (mu_6-INVARIANT) -- harmonic m=0, the 'geometric' part
                (E/mu_6 = u-line, note 36; per-point analogue of note 47's 6|m survivor)
    s_x      -> eigenvalue  lambda (order 3)     -- the CM/GLV harmonic (note 15)
    s_y      -> eigenvalue  -1     (order 2)     -- the Kummer/[-1] parity harmonic (note 33)
  and the mu_6-AVERAGE (1/6)sum_i chan(g^i.P) = chan(P) for u, = 0 for s_x,s_y --
  EXACTLY note 47's rule (survive iff mu_6-invariant), now per point.

  UN-PINNED (the fundamental m=1):
    content d -> transforms by -lambda generically, but its mu_6 phase is BRANCH-dependent
                 per point (ratio ranges over all of mu_6) -- the frame-content ambiguity
                 (note 04) = the un-normalized datum of notes 32-34. The thing note 47's
                 sextic character chi_6 pins GLOBALLY is this same per-curve mu_6 phase.

Run:  python3 draft/notes/48_code/mu6_dft.py
"""
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, Frame                               # noqa: E402


def run(p: int, b: int) -> None:
    E = Curve.toy(p, b)
    ell, lam = E.order, E.glv_lambda()
    g = lambda P: E.phi((P[0], (-P[1]) % p))                 # g = -omega : (x,y)->(beta x,-y)
    r6 = (-lam) % ell                                         # primitive 6th root of unity mod ell
    assert pow(r6, 6, ell) == 1 and pow(r6, 3, ell) != 1 and pow(r6, 2, ell) != 1
    rinv = pow(r6, ell - 2, ell)
    sev = E.scalar_ev
    ch = {"u":       lambda P: sev(E.lift(pow(P[0], 3, p))),
          "s_x":     lambda P: sev(E.lift(P[0])),
          "s_y":     lambda P: sev(E.lift(P[1])),
          "content": lambda P: sev(Frame.from_xy(E, P).s)}
    eig = {"u": 1, "s_x": lam % ell, "s_y": ell - 1}
    mu6 = {pow(r6, k, ell) for k in range(6)}
    pts = [Q for Q in E.all_points() if Q is not None and Q[1] != 0]

    harm = {}
    for name in ("u", "s_x", "s_y"):                          # CLEAN channels
        f = ch[name]
        assert all(f(g(Q)) == (eig[name] * f(Q)) % ell for Q in pts)       # per-point law
        orbit = [pts[0]]
        for _ in range(5):
            orbit.append(g(orbit[-1]))
        assert g(orbit[-1]) == pts[0]                         # order 6
        seq = [f(Q) for Q in orbit]
        fhat = [sum(pow(rinv, (m * i) % 6, ell) * seq[i] for i in range(6)) % ell
                for m in range(6)]
        support = [m for m in range(6) if fhat[m]]
        assert len(support) == 1                              # a single pure harmonic
        assert (sum(seq) % ell != 0) == (name == "u")         # mu_6-average survives iff invariant
        harm[name] = support[0]
    assert set(harm.values()) == {0, 3, 4}                    # three DISTINCT clean harmonics

    cont = Counter((ch["content"](g(Q)) * pow(ch["content"](Q), ell - 2, ell)) % ell
                   for Q in pts if ch["content"](Q))
    assert set(cont) <= mu6 and len(cont) > 1                 # in mu_6 but branch-dependent

    print(f"E/F_{p} (b={b}): ell={ell}, lambda={lam}, -lambda={r6}  ({len(pts)} points)")
    print(f"  CLEAN harmonics:  u->m={harm['u']}(inv)  s_x->m={harm['s_x']}(order3)  "
          f"s_y->m={harm['s_y']}(order2)  | mu_6-avg survives only for u")
    print(f"  content: un-pinned fundamental, phase ratios {dict(cont)} (all in mu_6)\n")


if __name__ == "__main__":
    run(103, 21)   # ell=97
    run(199, 3)    # ell=211
    print("per-point mu_6 selection rule MATCHES note 47 (survive iff mu_6-invariant); "
          "the content's un-pinned mu_6 phase is what chi_6 pins globally")
