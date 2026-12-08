"""Note 51: the three Fourier transforms of the construction, and the one leftover
frequency. Companion to note 49 (the MOVES in the frequency domain); this is the
TRANSFORMS. The unifying principle, demonstrated cheaply on the scalar line Z/ell of a
deployment-degree toy curve (toy(7,3): y^2=x^3+3 / F_7, #E=ell=13, k=12):

  Each transform diagonalizes the small abelian action it has, and the discrete log is
  the leftover regular-representation frequency that none of them resolves.

  (alpha) Heisenberg / W over E[ell]  -- diagonalizes translation vs modulation (G1<->G2);
          the pairing deposits the scalar a as the EXPONENT zeta^a (note 19). A
          multiplicative character of order m is blind to mu_ell (constant) unless ell|m;
          only the order-ell character separates all a -- that readout IS the dlog.
  (beta)  CM order-3 resolvent / XTR trace (notes 35/38) -- diagonalizes psi=[lambda]
          (order 3); A_0=S(P) is an ORBIT invariant: it resolves the CM orbit {P,psiP,psi^2P}
          (fibers of 3) but leaves the orbit index free.
  (gamma) Hecke angle / mu_6 (notes 46/47/48) -- the mu_6 CM-unit action; its mu_6-AVERAGE
          keeps only the invariant channel (u-line), kills s_x,s_y,content (note 48's rule,
          = note 47's 6|m survivor per point).

Each resolves a FINITE action (orders 3, 6, and the coprime-character group); none pins
the scalar, which lives at the order-ell frequency = the dlog.

Run:  python3 draft/notes/51_code/three_transforms.py
"""
import os
import sys

import sympy

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                      # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)
    ell, lam = E.order, E.glv_lambda()                       # ell=13; lambda=[omega], order 3
    assert pow(lam, 3, ell) == 1 and lam != 1

    # ---- (beta) CM order-3 resolvent: psi=[lambda] partitions the scalar line -----------
    orbit = lambda a: frozenset({a, (lam * a) % ell, (lam * lam * a) % ell})
    orbits = {orbit(a) for a in range(1, ell)}
    assert len(orbits) == (ell - 1) // 3 and all(len(o) == 3 for o in orbits)
    # A_0 = XTR trace is constant on each orbit -> resolves 4 orbits, not the scalar a.

    # ---- (gamma) mu_6 Hecke/projection harmonics: the mu_6-AVERAGE is the selector -------
    g6 = (-lam) % ell                                        # generator of mu_6 on the line
    assert pow(g6, 6, ell) == 1 and pow(g6, 3, ell) != 1 and pow(g6, 2, ell) != 1
    channels = {"s_x": lam, "s_y": ell - 1, "content": g6, "u": 1}   # eigenvalues (note 48)
    for name, eig in channels.items():
        avg = sum(pow(eig, i, ell) for i in range(6)) % ell
        assert (avg != 0) == (name == "u")                   # survives iff mu_6-invariant

    # ---- (alpha) Heisenberg: the scalar is the exponent zeta^a; cheap characters are blind
    # Surrogate field F_q0 with ell | q0-1 (q0=79: q0-1 = 2*3*13), so mu_ell <= F_q0^*.
    q0 = 79
    assert (q0 - 1) % ell == 0
    zeta = pow(sympy.primitive_root(q0), (q0 - 1) // ell, q0)
    mu_ell = [pow(zeta, a, q0) for a in range(ell)]          # {zeta^a} = the pairing values
    for m in (d for d in (2, 3, 6, 13, 26, 39, 78) if (q0 - 1) % d == 0):
        e = (q0 - 1) // m
        distinct = len({pow(v, e, q0) for v in mu_ell})      # a character of order m on mu_ell
        assert distinct == (ell if m % ell == 0 else 1)      # blind (1) unless ell | m
    # mu_6 (order 6) is coprime to ell -> blind; the order-ell character separates = dlog.

    print(f"toy(7,3): ell={ell}, lambda={lam} (order 3), -lambda={g6} (order 6)")
    print(f"  (beta)  CM order-3 resolvent: {len(orbits)} orbits of size 3 "
          f"-> resolves the CM orbit, not the scalar")
    print(f"  (gamma) mu_6 average: survives only for the invariant channel u "
          f"(note 47's 6|m survivor, per point)")
    print(f"  (alpha) characters of order m coprime to ell are blind to mu_ell; "
          f"only ell|m (the dlog) separates")
    print("one picture: three finite-action transforms, the scalar left at the "
          "order-ell frequency (the dlog)")


if __name__ == "__main__":
    main()
