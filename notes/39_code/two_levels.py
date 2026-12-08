"""Same-curve orientation control. Run with python3 draft/notes/39_code/two_levels.py."""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from draft import Curve
from draft.extension import ExtensionCurve


def difference(ec, P, Q):
    return ec.add(P, (Q[0], -Q[1]) if Q else None)


def generator(ec, ell, eigen, other):
    cofactor = ec.order()
    while cofactor % ell == 0:
        cofactor //= ell
    for _ in range(100):
        P = ec.mul(cofactor, ec._random_point())
        if not P:
            continue
        P = difference(ec, tuple(z ** 7 for z in P), ec.mul(other, P))
        if not P:
            continue
        while (next_point := ec.mul(ell, P)) is not None:
            P = next_point
        assert tuple(z ** 7 for z in P) == ec.mul(eigen, P)
        return P
    raise ValueError("Failed to sample an eigenvector")


def run(ell, degree, k, eigenvalues):
    ec = ExtensionCurve(Curve.toy(7, 3), degree)
    F = ec.F
    beta = F.embed(2)
    sigma_exponent = 7 ** (k // 3)
    def mode(j, v):
        return sum((beta ** ((-j*r) % 3) * v ** pow(sigma_exponent, r, ell)
                    for r in range(3)), F.zero())

    lines = [generator(ec, ell, r, s) for r, s in (eigenvalues, eigenvalues[::-1])]
    for index, eigen in enumerate(eigenvalues):
        G, Q = lines[index], lines[1-index]
        # With beta=2 the CM Frobenius is omega-2 on this curve.
        scalar = (eigen + 2) % ell
        exponent = 1 if scalar == sigma_exponent % ell else 2
        assert scalar == pow(sigma_exponent, exponent, ell)
        seen = [set(), set()]
        for a in range(1, ell):
            P = ec.mul(a, G)
            rotated = (beta * P[0], P[1])
            assert P[0] != F.zero() and rotated == ec.mul(scalar, P)
            phase = rotated[0] * P[0].inv()
            t = ec.weil_pairing(P, Q, ell)
            u = ec.weil_pairing(rotated, Q, ell)
            assert t != F.one() and t ** ell == F.one()
            for j in (1, 2):
                value = mode(j, t)
                assert mode(j, u) == phase ** ((exponent * j) % 3) * value
                seen[j-1].add(value)
        print(ell, eigen, scalar, exponent, [len(values) for values in seen],
              [F.zero() in values for values in seen], flush=True)


if __name__ == "__main__":
    random.seed(39)
    run(13, 12, 12, (1, 7))
    run(19, 9, 3, (5, 9))
