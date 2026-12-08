"""Note 31: the i*pi construction at size (BN254, BLS12-381) -- and why there is
nothing new to build for the pairing toolkit.

On E[ell] (ell = prime subgroup order, ord_ell(p) = 12) Frobenius has eigenvalues
1 (the line G1 = E(F_p)[ell]) and p (the line G2). The i*pi source
    H_n[ell] = ker(1 + pi^(2n)) | E[ell]
is G2 exactly when n = 3 (mod 6), and 0 otherwise:
  * on G1, pi acts as 1, so 1 + pi^(2n) = 2 (never 0 mod ell);
  * on G2, pi acts as p, so 1 + pi^(2n) = 1 + p^(2n) = 0 iff 2n = 6 (mod 12).
At the first useful level n = 3 the surface roundtrip specialises on G2 to
    P |-> (P, -pi^3 P) = (P, [-p^3] P),
whose inverse is projection to P; the second coordinate is a KNOWN MULTIPLE on the
SAME G2 line. So it gives no independent pairing partner (e(P, [m]P) = 1 by
alternation), and the existing G1/G2 navigator already supplies independence /
complement. Verdict: nothing new to build.

Run:  python3 draft/notes/31_code/isize_verdict.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft.family import BN254, BLS12_381, SEEDS            # noqa: E402


def main() -> None:
    for fam in (BN254, BLS12_381):
        u = SEEDS[fam.name]
        p, r = fam.prime(u), fam.subgroup_order(u)
        k = fam.embedding_degree(u)
        assert k == 12
        # ord_r(p) = 12 and p^6 = -1 mod r
        assert all(pow(p, d, r) != 1 for d in (1, 2, 3, 4, 6)) and pow(p, 12, r) == 1
        assert pow(p, 6, r) == r - 1

        # H_n[ell] = ker(1 + pi^(2n)): G2 (eigenvalue p) iff 1 + p^(2n) = 0 mod r
        g2_levels = [n for n in range(1, 13) if (1 + pow(p, 2 * n, r)) % r == 0]
        assert g2_levels == [3, 9]                          # n = 3 (mod 6)
        # G1 (eigenvalue 1): operator is 1 + 1 = 2, never 0
        assert (1 + 1) % r != 0

        # at n = 3, second coordinate -pi^3 P on G2 is [-p^3] P (pi acts as p on G2)
        mult = (-pow(p, 3, r)) % r
        # e(P, [mult] P) = e(P,P)^mult = 1  (alternating): no independent partner
        print(f"{fam.name}: k={k}, p^6=-1 mod r OK; "
              f"H_n[ell]=G2 iff n in {g2_levels} (n=3 mod 6); "
              f"n=3 map P->(P,[{'-p^3 mod r'}]P), partner mult={mult} on same G2 line")

    print("OK: usable at size at n=3, input is already G2, output a known multiple "
          "-> nothing new to build for the pairing toolkit")


if __name__ == "__main__":
    main()
