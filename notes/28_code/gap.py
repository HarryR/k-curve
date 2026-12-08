"""Note 28: the rank-4 torus receives only the diagonal (counting) half of E x E.

The automorphism U = pi lives in the rank-2 subring Z[omega] <= Z[zeta_12], so
mult-by-U is BLOCK-DIAGONAL on the splitting Z[zeta_12] = Z[omega].1 + Z[omega].i
(i = zeta_12^3): it drives the two Z[omega]-copies identically and does nothing in
the mu_4 / i-direction. Hence Fix_T(U^n) = (point group)^2 (paired invariant
factors) and the single-point map E -> T is not invertible -- only E x E <-> T is.

Run:  python3 draft/notes/28_code/gap.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve                                    # noqa: E402
from draft.eisenstein import Eis                           # noqa: E402
from draft.torus import (                                  # noqa: E402
    Torus, Z12, ONE12, ZETA12, _smith_invariant_factors,
)


def main() -> None:
    E = Curve.toy(79, 3)
    n = E.order
    print(f"E = toy(79, 3),  #E = {n}")

    # --- U_pi lies in the even subring Z[omega] = span(1, z^2) ---------------
    Upi = Z12.from_omega(E.pi.a, E.pi.b)
    print(f"pi = {E.pi}  ->  U_pi coords {Upi.c}")
    assert Upi.c[1] == 0 and Upi.c[3] == 0                  # odd (i-direction) slots empty

    # mult-by-U_pi is block-diagonal on even {1,z^2} vs odd {z,z^3} indices:
    M = Upi.mul_matrix()
    for i in (0, 2):
        for j in (1, 3):
            assert M[i][j] == 0 and M[j][i] == 0            # no coupling across the split
    # the two diagonal 2x2 blocks are the SAME mult-by-pi block on Z[omega]:
    block_even = [[M[i][j] for j in (0, 2)] for i in (0, 2)]
    block_odd = [[M[i][j] for j in (1, 3)] for i in (1, 3)]
    assert block_even == block_odd
    print(f"  two identical pi-blocks on Z[omega]: {block_even}")

    # --- i (= z^3) lives purely in the dropped direction; i*pi couples ------
    i_elt = Z12(0, 0, 0, 1)
    assert i_elt.c == (0, 0, 0, 1)
    assert (i_elt * Upi).c[1] != 0 or (i_elt * Upi).c[3] != 0   # i*pi has odd slots

    # --- Fix_T(pi^n) is literally (point group)^2 (paired factors) ----------
    T = Torus(Upi)
    for k in (1, 2, 3):
        fix = T.fix_structure(k)
        pt = tuple(d for d in _smith_invariant_factors((ONE12 - Upi ** k).mul_matrix())
                   if d != 1)                               # redundant cross-check
        # rank-2 point-group invariant factors of E over F_{p^k}:
        disp2 = Eis(1, 0) - E.pi ** k
        ef = disp2.norm()
        assert fix == pt
        # every invariant factor appears an even number of times (two equal copies):
        for d in set(fix):
            assert fix.count(d) % 2 == 0
        # order is (#E(F_p^k))^2:
        prod = 1
        for d in fix:
            prod *= d
        assert prod == ef * ef
        print(f"  n={k}: Fix_T = {fix}   (#E_{k} = {ef},  order = {ef}^2)")

    # --- contrast: a non-scalar U couples the copies (Fix no longer a square) ---
    for name, U in (("U=1+zeta", ONE12 + ZETA12), ("U=i*pi", i_elt * Upi)):
        Tc = Torus(U)
        structs = [Tc.fix_structure(k) for k in (1, 2, 3)]
        print(f"  {name:9}: {structs}")
    # 1+zeta at n=1 is a unit (empty Fix); neither matches the paired (#E)^2 pattern.
    assert Torus(ONE12 + ZETA12).fix_structure(1) == ()

    print("OK: rank-4 torus holds E x E; U=pi fills only the diagonal (counting) half.")


if __name__ == "__main__":
    main()
