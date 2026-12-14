"""Certify which cyclotomic scalings work on the four k1 winding cycles."""
from math import gcd

from sympy import cyclotomic_poly, totient

from draft import K1Phase
from draft.k1_phase import FACTORS


def has_root(n, prime):
    """For n = prime^a * d, the roots modulo prime have exact order d."""
    while n % prime == 0:
        n //= prime
    return (prime-1) % n == 0


def checks():
    for name, (_, factors) in FACTORS.items():
        walk = K1Phase(name).walk
        m = walk.lifts
        primes = {r for r in factors if m % r == 0}

        def works(n):
            return not any(has_root(n, r) for r in primes)

        # phi(n)^2 >= n/2, so this covers all indices of degree at most 8.
        candidates = [(int(totient(n)), n) for n in range(1, 129) if works(n)]
        degree = min(candidates)[0]
        lowest = [n for d, n in candidates if d == degree]
        triadic = next(n for n in (3, 9, 27, 81) if works(n))
        assert lowest == {"secp160k1": [5, 10], "secp192k1": [9, 18],
                          "secp224k1": [24], "secp256k1": [9, 18]}[name]
        assert triadic == (81 if name == "secp224k1" else 9)
        assert works(2*triadic) and works(72)
        if name == "secp224k1":
            assert 82837 in primes
            for n, x in [(9, 9214), (27, 1977)]:
                assert gcd(int(cyclotomic_poly(n, x)), m) % 82837 == 0
        # The common three-step multiplier also works with the conjugate step.
        other = K1Phase(name, conjugate=True).walk.lifts
        assert m % other == 0
        for x in (0, 1, 7, 9214, 742995 << 90):
            a = -x**12
            f = int(cyclotomic_poly(72, x))
            assert f == 1+a+a*a and gcd(f, m) == 1
        print(name, "lowest degree", degree, "indices", lowest,
              "first power of three", triadic, "Phi_72 verified")


if __name__ == "__main__":
    checks()
