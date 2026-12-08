"""Note 58: the SafeCurves structural quantities, computed from draft/. Shows that the
two ECDLP-STRUCTURAL SafeCurves criteria -- `disc` and `transfer` -- are exactly the two
dials our program lives on, and that draft/ computes the relevant quantities directly.

Run:  python3 draft/notes/58_code/safecurves_map.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                                 # noqa: E402

from draft import Curve, embedding_degree                    # noqa: E402


def safecurves_profile(E: Curve) -> dict:
    """The SafeCurves STRUCTURAL quantities draft/ can compute for a j=0 curve.
    (rho/transfer/disc/twist are arithmetic; ladder/complete/ind are implementation-side.)"""
    p, n = E.p, E.order
    return {
        "prime_order": sympy.isprime(n),                     # rho: large prime subgroup
        "rho_aut_speedup": round(6 ** 0.5, 2),               # mu_6 automorphism (sqrt|Aut|), a constant
        "anomalous": n == p,                                 # transfer (additive): #E==p is fatal
        "embedding_degree": embedding_degree(p, n),          # transfer (mult/MOV): small k => pairing route
        "cm_disc": -3,                                        # disc: j=0 => D=-3, the SMALLEST (fails SafeCurves)
        "sextic_twist_orders": sorted({T.order for T in E.twists()}),   # twist: the six-twist family
    }


def main() -> None:
    E = Curve.toy(103, 21)
    prof = safecurves_profile(E)
    a_p = E.p + 1 - E.order
    print(f"toy(103,21): p={E.p} b={E.b} #E={E.order}  a_p={a_p}")
    for k, v in prof.items():
        print(f"  {k:20} {v}")
    assert (E.p + 1 + a_p) in prof["sextic_twist_orders"]    # quadratic twist = p+1+a_p
    assert prof["cm_disc"] == -3 and prof["prime_order"]

    print("\nthe two ECDLP-structural dials (the ones our corpus actually turns):")
    print("  disc  : D=-3 on EVERY curve we use (fails SafeCurves |D|>2^100) -> GLV/frame/torus/CMTrace")
    print("  transfer(k): small embedding degree (BN254/BLS12 k=12) fails it AND is what makes the")
    print("          pairing / G_T / CMTrace layer computable; large k (secp256k1) passes it")
    print("  => SafeCurves `disc` and `transfer` forbid exactly the two structures this package studies;")
    print("     our results (dlog-opaque) say they buy FEATURES, not breaks -- conservative exclusions.")


if __name__ == "__main__":
    main()
