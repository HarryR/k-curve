"""Invert the two order constructions. Run python3 -m notes.130_code.inverse."""
from argparse import ArgumentParser

from draft import EisensteinCover, K1Phase, SeededWalk, W, frobenius_from_orders
from draft.curve import CURVES


def inspect(p, q):
    pi = frobenius_from_orders(p, q)
    L = pi*(pi-1)
    print("pi", pi, "rho", pi-1, "common period", L)
    try:
        walk = SeededWalk.from_primes(p, q)
    except ValueError as err:
        print("No note 128 seed:", err)
    else:
        print("seed", walk.seed, "step", walk.step, "marks", walk.cover.marks)


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError(f"unexpected success for {args}")


def checks():
    for seed in (3, 263, 17000000000000201657):
        w = SeededWalk(seed)
        c = w.cover
        E, F = c.pair.curve, c.pair.companion
        p, q = E.p, E.order
        recovered = SeededWalk.from_primes(p, q)
        other = recovered.cover
        assert recovered.seed == seed and recovered.step == w.step
        assert (other.period, other.marks) == (c.period, c.marks)
        assert (other.pair.curve.b, other.pair.companion.b) == (E.b, F.b)
        assert frobenius_from_orders(p, q) == c.pi
        assert (other.pi.norm(), other.rho.norm()) == (p, q)
        reject(SeededWalk.from_primes, q, p)
        print(f"recovered {seed} from {p.bit_length()} and {q.bit_length()} bits")

    for name in CURVES:
        k1 = K1Phase(name)
        p, q = k1.curve.p, k1.curve.order
        for m, n in ((p, q), (q, p)):
            reject(SeededWalk.from_primes, m, n)
        pi = frobenius_from_orders(p, q)
        assert (pi.norm(), (pi-1).norm()) == (p, q)
        assert frobenius_from_orders(q, p) == (1-pi).conj()
        L = (p-q)*pi-p
        assert L == pi*(pi-1) == k1.period
        assert EisensteinCover.from_primes(p, q).period == L
        # Derive the common CM root directly from L, independent of the two roots.
        root = -L.a*pow(L.b, -1, p*q) % (p*q)
        assert (root**2+root+1) % (p*q) == 0
        assert root == k1.tick(W)
        assert (6+3*root) % (p*q) == k1.multiplier
        print(name, "pi", pi, "period and H verified, no note 128 seed")

    # A valid gap with wrong absolute sizes, a nonsquare and invalid inputs.
    for p, q in [(13, 31), (13, 61), (7, 19), (79, 79), (79.0, 97), (3, 7)]:
        reject(SeededWalk.from_primes, p, q)
    # Valid algebraic gap and sizes can still fail primality or the model checks.
    for seed in (11, 45, 87):
        f = (3*seed*seed-6)//7
        p = 7*f*f+5*f+1
        reject(SeededWalk.from_primes, p, p+5*f+3)
    for p, q in ((7, 97), (13, 17), (7, 7), (25, 31)):
        reject(EisensteinCover.from_primes, p, q)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("orders", type=int, nargs="*", help="outer field p and order q")
    args = parser.parse_args()
    if not args.orders:
        checks()
    elif len(args.orders) == 2:
        try:
            inspect(*args.orders)
        except ValueError as err:
            parser.error(str(err))
    else:
        parser.error("provide both p and q")
