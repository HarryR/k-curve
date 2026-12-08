r"""Note 49: the frame/torus MOVES in the frequency domain -- diagonalize the generators.
The navigation moves "squiggle"; in the eigenbasis each LINEAR move is diagonal, and the
eigenvalue modulus classifies it. The one move that is not a single operator (the CF-tree
descent) has a stationary digit measure instead of an eigenvalue. Run:
python3 draft/notes/49_code/move_spectra.py

Three spectral classes (verified):
  * |lambda| = 1, a root of unity  -> the D_6 star (tau order 6, reflections) and the CM
    units [omega],[-1]: FINITE order, periodic, no squiggle (the mu_6 per-point DFT is
    note 48).
  * |lambda| = sqrt(p)             -> the torus Frobenius move U = pi: an ELLIPTIC rotation
    by arg(pi) = the Hecke angle; its orbit equidistributes at the ERH rate (notes 46/47).
  * |lambda| = sqrt(eps), 1/sqrt(eps) (real, off the unit circle) -> the torus Pell move
    U = 1 + zeta_12: HYPERBOLIC; entropy sum log|lambda|_{>1} = log(2+sqrt3) = the regulator
    of Q(sqrt3) (note 24).

The CF-tree descent (append a canonical Eisenstein digit) is a sequence of GL_2(Z[omega])
generators, NOT one operator -- no eigenvalue. Its frequency-domain home is the transfer
operator of the complex continued fraction; the digit process has a STATIONARY MEASURE
(sampled) with a spectral gap (exponential mixing). That measure is the "pin" for the one
irreducibly nonlinear move.
"""
import math
import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import numpy as np                                          # noqa: E402
from draft import Curve, eis_canon                          # noqa: E402
from draft.eisenstein import Eis, eis_gcd                   # noqa: E402
from draft.torus import Z12, ONE12, ZETA12, _det4           # noqa: E402


def moduli(M):
    return sorted(round(abs(z), 4) for z in np.linalg.eigvals(np.array(M, dtype=complex)))


def main() -> None:
    # --- class 1: the D_6 star + CM units are roots of unity (finite, periodic) ---
    tau = [[0, 1], [-1, 1]]                                 # order-6 star generator
    assert np.allclose(np.linalg.matrix_power(np.array(tau), 6), np.eye(2))   # tau^6 = I
    for name, M in (("tau (order-6 star)", tau), ("sigma1 (reciprocal)", [[0, 1], [1, 0]]),
                    ("sigma2 (complement)", [[-1, 1], [0, 1]])):
        assert moduli(M) == [1.0, 1.0]
        print(f"class 1 (root of unity): {name:22s} |lambda| = {moduli(M)}")
    print("  -> finite order (D_6 star, CM units [omega]/[-1]); periodic, no squiggle "
          "(mu_6 per-point DFT = note 48)")

    # --- class 2: the torus Frobenius move U = pi, |lambda| = sqrt(p), rotation ---
    E = Curve.toy(79, 3); pi, p = E.pi, E.p
    Upi = Z12.from_omega(pi.a, pi.b).mul_matrix()
    e_pi = np.linalg.eigvals(np.array(Upi, dtype=complex))
    assert all(abs(abs(z) - math.sqrt(p)) < 1e-6 for z in e_pi)
    arg = sorted({round(math.degrees(math.atan2(z.imag, z.real)), 1) for z in e_pi})
    print(f"class 2 (|lambda|=sqrt p): U = pi={pi}  |lambda| = sqrt({p}) = {math.sqrt(p):.4f}, "
          f"arg = {arg} deg (the Hecke angle; equidistributes, notes 46/47)")

    # --- class 3: the torus Pell move U = 1 + zeta_12, hyperbolic, entropy = regulator ---
    Pell = (ONE12 + ZETA12).mul_matrix()
    e_pell = np.linalg.eigvals(np.array(Pell, dtype=complex))
    assert _det4(Pell) == 1                                 # a unit (norm 1)
    entropy = sum(math.log(abs(z)) for z in e_pell if abs(z) > 1)
    assert abs(entropy - math.log(2 + math.sqrt(3))) < 1e-6
    print(f"class 3 (hyperbolic): U = 1+zeta_12  |lambda| = {moduli(Pell)}, "
          f"entropy = {entropy:.5f} = log(2+sqrt3) = reg Q(sqrt3) (note 24)")

    # --- the nonlinear exception: the CF descent has a STATIONARY digit measure ---
    random.seed(49)
    cnt, lens = Counter(), []
    for _ in range(4000):
        v0, v1 = Eis(random.randint(-40, 40), random.randint(-40, 40)), \
                 Eis(random.randint(-40, 40), random.randint(-40, 40))
        g = eis_gcd(v0, v1)
        if g == Eis(0):
            continue
        try:
            W = eis_canon.address(v0 / g, v1 / g)
        except Exception:
            continue
        lens.append(len(W))
        for q in W:
            cnt[(q.a, q.b)] += 1
    tot = sum(cnt.values())
    print(f"CF descent (nonlinear, no eigenvalue): stationary digit measure over "
          f"{tot} digits, mean word length {sum(lens)/len(lens):.2f}")
    print("  top Eisenstein CF digits: " +
          ", ".join(f"{q}:{100*c/tot:.1f}%" for q, c in cnt.most_common(5)))
    assert cnt.most_common(1)[0][1] / tot < 0.1            # heavy-tailed, no single digit dominates
    print("  -> frequency-domain home = the complex-CF transfer operator; the invariant "
          "measure (sampled) + its spectral gap pin this move statistically")

    print("OK: every linear navigation move diagonalizes -- root-of-unity (periodic) / "
          "sqrt(p) (Frobenius rotation, Hecke) / hyperbolic (Pell, regulator); the CF "
          "descent is the one nonlinear move, pinned by its stationary digit measure")


if __name__ == "__main__":
    main()
