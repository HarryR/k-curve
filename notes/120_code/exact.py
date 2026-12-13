"""Exact six-direction calibration on the toy orbit graphs of notes 119-120.

Run python3 -Werror -m notes.120_code.exact [--example].
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction

from sympy import isprime

from draft import CompanionPair, Curve


def orbit(E, P):
    """An orbit key in the original coordinate field, with its own identity key."""
    return None if P is None else pow(P[0], 3, E.p)


def solve(rows, n):
    """Eliminate a single augmented system modulo the prime n, in place."""
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i] % n)
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = pow(rows[i][i], -1, n)
        rows[i] = [x*scale % n for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [(x-row[i]*y) % n for x, y in zip(row, rows[i])]
    return [row[-1] for row in rows]


class Calibration:
    """Dense global solve for small graphs. Retain one residue per orbit."""

    def __init__(self, E, R):
        n = E.order
        if not isprime(n) or n % 6 != 1 or R is None or not E.on_curve(R):
            raise ValueError("expected a marked curve of prime order 1 mod 6")
        self.E = E
        rot = [R, E.phi(R), E.phi(E.phi(R))]
        self.steps = rot + [E.mul(-1, Q) for Q in rot]
        lam = E.glv_lambda()
        self.units = [s*pow(lam, i, n) % n for s in (1, -1) for i in range(3)]
        # Traverse the quotient graph. No point position or scalar walk is needed.
        reps = {None: None}
        keys = [None]
        rows = {}
        for c in keys:
            neighbors = [E.add(reps[c], Q) for Q in self.steps]
            rows[c] = Counter(orbit(E, P) for P in neighbors)
            for P in neighbors:
                key = orbit(E, P)
                if key not in reps:
                    reps[key] = P
                    keys.append(key)
        assert len(keys) == 1 + (n-1)//6
        # Dirichlet condition H(O)=0. Omit the dependent equation at O.
        nonzero = keys[1:]
        lap = [[rows[i][j] - 6*int(i == j) for j in nonzero] + [6] for i in nonzero]
        self.values = dict(zip(nonzero, solve(lap, n)))
        self.values[None] = 0
        for c, counts in rows.items():
            total = sum(mult*self.values[k] for k, mult in counts.items())
            assert (total - 6*self.values[c]) % n == 6
        assert self.values[orbit(E, R)] == 1

    def ring(self, P):
        return tuple(self.values[orbit(self.E, self.E.add(P, Q))] for Q in self.steps)

    def signed(self, P):
        """Oriented first moment of the calibrated ring, modulo the group order."""
        n = self.E.order
        return sum(u*h for u, h in zip(self.units, self.ring(P))) * pow(36, -1, n) % n

    def support(self, P, m):
        """Exponents of the six roots in the real wave, retaining multiplicities."""
        n = self.E.order
        k = self.signed(P)
        return Counter(m*u*k % n for u in self.units)


def relative(pair, source, target, P, Q):
    x = pair.source_turns(source.signed(P))
    y = pair.companion_turns(target.signed(Q))
    return tuple((s-t) % 1 for s, t in zip(x, y))


def cover_winding(source, target, P, Q):
    """One ring on the common cover. Conjugate the companion rotations."""
    n, p = source.E.order, target.E.order
    M = n*p
    e, f = p*pow(p, -1, n), n*pow(n, -1, p)

    def combine(left, right):
        return [(e*x+f*right[j]) % M for x, j in zip(left, (0, 2, 1, 3, 5, 4))]

    units = combine(source.units, target.units)
    H = combine(source.ring(P), target.ring(Q))
    return sum(u*v for u, v in zip(units, H))*pow(36, -1, M) % M


def check(E, R, cal, m):
    n = E.order
    # Independently label points only for checks.
    points = [E.mul(k, R) for k in range(n)]
    assert len(set(points)) == n
    for k, P in enumerate(points):
        assert cal.values[orbit(E, P)] == pow(k, 6, n)
        assert cal.signed(P) == k
        support = cal.support(P, m)
        assert sum(pow(j, 6, n)*v for j, v in support.items()) % n == 6*pow(m*k, 6, n) % n
        # Exact formal sums: A(6f)(P) = (6f)(R) (6f)(P).
        lhs = Counter()
        for Q in cal.steps:
            lhs.update(cal.support(E.add(P, Q), m))
        rhs = Counter((a+b) % n for a in cal.support(R, m).elements()
                      for b in support.elements())
        assert lhs == rhs
    print(f"order {n} over {E.p}: {len(cal.values)} orbits, {n} exact signed and wave checks")
    return points


def controls(E, cal, points):
    """Test whether field-side geometric quantities can be calibrated affinely."""
    n = E.order
    tests = {
        "x cubed": lambda P: orbit(E, P),
        "x norm": lambda P: E.lift(P[0]).norm(),
        "y norm": lambda P: E.lift(P[1]).norm(),
    }
    for name, test in tests.items():
        vals = {orbit(E, P): test(P) % n for P in points if P is not None}
        # An affine readout needs constant Laplacian on every row away from O.
        defects = set()
        for P in points[1:]:
            neighbors = [E.add(P, Q) for Q in cal.steps]
            if None not in neighbors:
                defects.add((sum(vals[orbit(E, T)] for T in neighbors) -
                             6*vals[orbit(E, P)]) % n)
        assert len(defects) > 1
        print(f"  {name}: {len(defects)} distinct interior Laplacians")


def example(pair, source, target):
    P = (25, 67)
    assert source.signed(P) == 14
    print("units", source.units, "ring", source.ring(P))
    print("H(P)", source.values[orbit(source.E, P)], "signed", source.signed(P))
    print("source turns", pair.source_turns(source.signed(P)))
    assert pair.transfer_label(source.signed(P)) == 36
    for Q, j, h in [((27, 26), 444, 5543), ((82, 92), -235, 984)]:
        turns = relative(pair, source, target, P, Q)
        assert turns[0] == Fraction(j, 7663) % 1
        assert cover_winding(source, target, P, Q) == h
        print("companion", Q, "winding", h, "relative turns", turns)


def main(brief):
    E, F = Curve.j0(79, 3), Curve.j0(97, 5)
    R, S = (50, 5), (1, 43)
    pair = CompanionPair(E, F, S)
    source, target = Calibration(E, R), Calibration(F, S)
    example(pair, source, target)
    if brief:
        return
    X = check(E, R, source, -11)
    Y = check(F, S, target, -10)
    controls(E, source, X)
    controls(F, target, Y)
    seen = set()
    for k, P in enumerate(X):
        for a, Q in enumerate(Y):
            d = relative(pair, source, target, P, Q)
            assert d == pair.difference_turns(pair.difference_address(k, a))
            h = cover_winding(source, target, P, Q)
            assert (h % 97, h % 79) == (k, a)
            assert d == tuple(Fraction(m*h % 7663, 7663) for m in (101, 54, 47))
            seen.add(h)
    assert len(seen) == 7663
    print("7,663 exact relative phases verified")
    for p, b in [(31, 3), (67, 2), (97, 10), (109, 11), (139, 2), (661, 23)]:
        E = Curve.j0(p, b)
        R = next(iter(E.all_points()))
        check(E, R, Calibration(E, R), E.annihilator().conj().a)
    # Recalibrating at a different mark rescales both the sixth and signed moments.
    E = pair.curve
    changed = Calibration(E, E.add(X[1], X[1]))
    for P in X:
        assert 64*changed.values[orbit(E, P)] % E.order == source.values[orbit(E, P)]
        assert 2*changed.signed(P) % E.order == source.signed(P)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    main(parser.parse_args().example)
