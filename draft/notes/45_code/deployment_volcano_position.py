r"""Note 45: where the DEPLOYMENT curves sit in their isogeny volcanoes. Direction B,
anchored to the real curves (BN254, BLS12-381, secp256k1) instead of a generic j!=0 toy.
Run: python3 draft/notes/45_code/deployment_volcano_position.py

All three are j = 0 (CM by the maximal order O_K = Z[omega], disc -3). For a j=0 ordinary
curve over F_p with Frobenius trace t:
    4p - t^2 = 3 f^2 ,   f = conductor of Z[pi] inside O_K.
f is how deep the FROBENIUS reaches below the crater: the ell-volcano has height v_ell(f),
so descending ell-isogenies (leaving the j=0 / disc-(-3) locus, to curves of smaller
endomorphism order and j != 0) exist exactly at the primes ell | f.

Crucially Cl(O_K) = Cl(Z[omega]) is TRIVIAL (class number 1). So the horizontal
(ideal-class) action at the crater fixes the curve -- there is NO horizontal graph of
distinct j=0 curves to walk (no CSIDH-style action here). The only ell-isogenies that leave
the j=0 locus are the descending ones at ell | f. That BOUNDS direction B at deployment: the
oriented-isogeny / class-group angle gives no new horizontal handle on these curves,
consistent with the within-curve dlog-opacity of notes 28-43.

This script verifies 4p - t^2 = 3 f^2 for each curve and extracts the small (<= 10^6)
prime factors of f by trial division -- those are the cheaply-accessible descending
volcanoes. The full factorizations (recorded, from an offline factor):
    BN254     : f = 59 * (127-bit prime)
    BLS12-381 : f = 11 * 31 * 503 * 10177 * 64223 * 859267 * 52437899 * 24305087161
                    * (64-bit prime)
    secp256k1 : f = 3 * 79 * 349 * 2698097 * (large prime)
"""
import sys
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import draft.family as fam                                  # noqa: E402


def small_factors(f, bound=10 ** 6):
    """The prime factors of f up to `bound` (with multiplicity), plus the remaining
    cofactor -- the cheaply-accessible descending primes vs the large part."""
    out, d, m = {}, 2, f
    while d <= bound and d * d <= m:
        while m % d == 0:
            out[d] = out.get(d, 0) + 1
            m //= d
        d += 1 if d == 2 else 2
    return out, m                                           # (small factors, cofactor)


def frobenius_conductor(name, p, t):
    assert p % 3 == 1, "j=0 CM by Z[omega] needs p = 1 mod 3"
    disc = 4 * p - t * t                                    # = 3 f^2  (CM disc -3 f^2)
    assert disc > 0 and disc % 3 == 0
    f = isqrt(disc // 3)
    assert 3 * f * f == disc, "4p - t^2 is not -3 f^2: not CM by Z[omega]"
    small, cof = small_factors(f)
    print(f"{name}:  p {p.bit_length()}-bit, t {t.bit_length()}-bit")
    print(f"  4p - t^2 = 3 f^2,  f {f.bit_length()}-bit")
    print(f"  accessible descending primes (ell | f, ell <= 1e6): {sorted(small)}")
    print(f"  remaining cofactor: {cof.bit_length()}-bit "
          f"{'(prime or prime-power beyond the sieve)' if cof > 1 else ''}")
    return f


def main() -> None:
    bn = fam.BN254; u = fam.SEEDS["BN254"]
    frobenius_conductor("BN254", bn.prime(u), bn.trace(u))
    bls = fam.BLS12_381; ub = fam.SEEDS["BLS12-381"]
    p, t = bls.prime(ub), bls.trace(ub)
    frobenius_conductor("BLS12-381", p, t if (4 * p - t * t) % 3 == 0 and 4 * p > t * t else -t)
    p256 = 2 ** 256 - 2 ** 32 - 977
    n256 = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    frobenius_conductor("secp256k1", p256, p256 + 1 - n256)

    # Cl(O_K) = Cl(Z[omega]) is trivial: the crater is one j=0 vertex, no horizontal action.
    # (h(-3) = 1; checked as the count of primitive reduced forms of discriminant -3.)
    forms = [(a, b, c) for a in range(1, 2) for b in range(-a, a + 1)
             for c in [(b * b + 3) // (4 * a)] if 4 * a * c - b * b == 3 and -a < b <= a]
    assert len(forms) == 1
    print("Cl(Z[omega]) is trivial (h(-3)=1): the j=0 crater is a single vertex -- NO "
          "horizontal class-group action to distinct curves; only descending ell-isogenies "
          "(ell | f) leave the j=0 locus. Direction B gives no horizontal handle here.")


if __name__ == "__main__":
    main()
