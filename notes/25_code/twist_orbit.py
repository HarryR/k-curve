"""Note 25 (A): the explicit Grössencharacter's finite part.

For each prime p = 1 mod 6, the six sextic twists y^2 = x^3 + g^i (g a sextic
non-residue) have Frobenii pi_i that form the full sextic-UNIT orbit of a base
generator pi_0 (together with its conjugate): {u*pi_0, u*conj(pi_0) : u in mu_6}.
This is the finite (sextic residue character) part of the CM Hecke Grössencharacter
psi of Q(omega); the quadratic subtwist i -> i+3 sends a_p -> -a_p.

Run:  python3 draft/notes/25_code/twist_orbit.py [--bound 600]
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import sympy                                               # noqa: E402
from draft import Curve                                    # noqa: E402
from draft.eisenstein import Eis                           # noqa: E402

UNITS = [Eis(1, 0), Eis(-1, 0), Eis(0, 1), Eis(0, -1), Eis(-1, -1), Eis(1, 1)]


def sextic_nonresidue(p: int) -> int:
    return next(z for z in range(2, p)
                if pow(z, (p - 1) // 2, p) != 1 and pow(z, (p - 1) // 3, p) != 1)


def check(bound: int) -> tuple[int, int]:
    checked = failures = 0
    for p in sympy.primerange(7, bound):
        if p % 6 != 1:
            continue
        g = sextic_nonresidue(p)
        pi0 = Curve.j0(p, 1).pi
        orbit = {((u * pi0).a, (u * pi0).b) for u in UNITS} | \
                {((u * pi0.conj()).a, (u * pi0.conj()).b) for u in UNITS}
        pis = {(Curve.j0(p, pow(g, i, p)).pi.a, Curve.j0(p, pow(g, i, p)).pi.b)
               for i in range(6)}
        checked += 1
        if not (pis <= orbit) or len(pis) != 6:
            failures += 1
        # quadratic subtwist: a_p(i+3) = -a_p(i)
        ap = [p + 1 - Curve.j0(p, pow(g, i, p)).order for i in range(6)]
        assert all(ap[i] == -ap[i + 3] for i in range(3))
    return checked, failures


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bound", type=int, default=600)
    a = ap.parse_args()
    checked, failures = check(a.bound)
    print(f"sextic twists = Frobenius unit-orbit: {checked} primes, failures={failures}")
    assert failures == 0


if __name__ == "__main__":
    main()
