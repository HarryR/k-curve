"""Translate by individual kernel points, then trace back to the base field.

Run python3 -Werror -m notes.100_code.split from the repository root.
"""
from collections import Counter
from dataclasses import dataclass

from sympy import isprime, primerange, primitive_root

from draft import Curve, ExtensionCurve, Fq, Hurwitz
from draft.hurwitz import HI, HW
from draft.point_relations import neg


def modes(E, P):
    """Coefficients of x(P+(r,0)) and x(P+(0,s)), r^3=-b and s^2=b."""
    if P is None:
        return (0, 1, 0), (0, 0)
    p, b = E.p, E.b
    x, y = P
    u, v = pow(y*y, -1, p), pow(x*x, -1, p)
    return ((-3*b*x*u % p, (1-3*b*u) % p, 3*x*x*u % p),
            (2*b*v % p, -2*y*v % p))


def recover(E, cubic, quadratic):
    """Use the untraced coefficients. The quadratic pair already suffices."""
    if quadratic == (0, 0):
        return None
    p, b = E.p, E.b
    t, u = quadratic
    y = -b*u*pow(t, -1, p) % p
    x = (y*y-b)*t*pow(2*b, -1, p) % p
    assert x == cubic[0]*pow(cubic[1]-1, -1, p) % p
    return x, y


def local_pair(E, P):
    """Independent direct readings of the two base-field correction increments."""
    x = lambda R: R[0] if R else 0
    return ((4*x(E.add(P, P))-x(P)) % E.p,
            ((1-E.beta)**2*x(E.tau(P))-x(P)) % E.p)


@dataclass
class Orbit:
    """Labels are ordered by Frobenius, with label 0 the formal root."""
    E: Curve
    degree: int

    def __post_init__(self):
        E, d = self.E, self.degree
        if d not in (2, 3):
            raise ValueError("need a quadratic or cubic orbit")
        constant = E.b if d == 3 else -E.b
        if pow(-constant, (E.p-1)//d, E.p) in (0, 1):
            raise ValueError("kernel polynomial must be irreducible")
        F = Fq(E.p, d, [constant % E.p]+[0]*(d-1))
        self.ext = ext = ExtensionCurve(E, d, field=F)
        root = F([0, 1])
        T = (root, F.zero()) if d == 3 else (F.zero(), root)
        self.kernel = []
        for _ in range(d):
            assert ext.is_on(T) and ext.mul(2 if d == 3 else 3, T) is None
            self.kernel.append(T)
            T = ext.frobenius(T)
        assert self.kernel[0] == T and len(set(self.kernel)) == d
        self.cm = []
        for x, y in self.kernel:
            self.cm.append(self.kernel.index((F.embed(E.beta)*x, y)))
        self.periods = tuple(ext.add(ext.frobenius(T), ext.mul(-1, T))[0]
                             for T in self.kernel)

    def read(self, P):
        R = self.ext.embed(P)
        return tuple(self.ext.add(R, T)[0] for T in self.kernel)

    def trace(self, row):
        return sum(row, self.ext.F.zero())

    def check_frobenius(self, row):
        assert tuple(z**self.E.p for z in row) == row[1:]+row[:1]

    def check_operators(self, row, rotated, reversed_row):
        beta = self.ext.F.embed(self.E.beta)
        self.check_frobenius(row)
        assert all(rotated[self.cm[i]] == beta*z for i, z in enumerate(row))
        assert reversed_row == (row if self.degree == 3 else row[::-1])

    def check_hurwitz(self, row):
        # Use one integral quaternion per field-basis coefficient. The labels
        # permute independently of this choice of coefficient representatives.
        conjugates = tuple(z**self.E.p for z in row)
        for a, b in zip(columns(row), columns(conjugates)):
            if self.degree == 3:
                assert HW*a*HW.conj() == b
                assert sum((a.i2, a.j2, a.k2)) == sum((b.i2, b.j2, b.k2))
            else:
                assert HI*a*HI.conj() == b

    def accumulate(self, pts, marked):
        F = self.ext.F
        rows = {P: self.read(P) for P in pts}
        current = (F.zero(),)*self.degree
        prefixes = []
        for P in pts:
            row = rows[P]
            self.check_operators(row, rows[self.E.phi(P)], rows[neg(self.E, P)])
            channel = 0 if self.degree == 3 else 1
            expected = modes(self.E, P)[channel]
            assert row[0].c == expected
            assert self.trace(row) == F.embed(local_pair(self.E, P)[channel])
            prefixes.append(current)
            current = tuple(x+y for x, y in zip(current, row))
            self.check_frobenius(current)
            if marked:
                self.check_hurwitz(row)
                self.check_hurwitz(current)
        assert current == self.periods and self.trace(current).is_zero()
        return rows, prefixes


def columns(row):
    for coords in zip(*(z.c for z in row)):
        if len(row) == 3:
            yield Hurwitz(0, *(2*t for t in coords))
        else:
            a, b = coords
            yield Hurwitz(0, 2*(a+b), 2*(a-b), 0)


def prefix_controls(raw, drift, p):
    """Compare all cyclic starts and remove the linear drift independently."""
    n = len(raw)
    def shift(v, amount):
        return (v[0], (v[1]+amount) % p, *v[2:])
    # For j<k a different start may put j, but not k, after a wrap.
    seen = set()
    collision = False
    for v in raw:
        if v in seen or shift(v, -drift) in seen:
            collision = True
        seen.add(v)
    mean = drift*pow(n, -1, p) % p
    centered = [shift(v, -j*mean) for j, v in enumerate(raw)]
    for j, v in enumerate(centered):
        mirror = centered[(1-j) % n]
        # The last coordinate is odd on vertices, the other four are even.
        assert v[4] == mirror[4]
        assert all((v[i]+mirror[i]-centered[1][i]) % p == 0 for i in range(4))
    return dict(all_starts=int(not collision), centered=len(set(centered)),
                no_drift_column=len({v[:1]+v[2:] for v in raw}),
                cubic_only=len({v[:3] for v in raw}),
                quadratic_only=len({v[3:] for v in raw}))


def other_generators(pts, cr, qr, raw, drift, p):
    """Use validated extension readings in each possible constant-step order."""
    values = [cr[P][0].c+qr[P][0].c for P in pts]
    n = len(pts)
    result = Counter()
    for step in range(1, n):
        total = (0,)*5
        prefixes = []
        for i in range(n):
            prefixes.append(total)
            total = tuple((a+b) % p for a, b in zip(total, values[i*step % n]))
        assert total == (0, drift, 0, 0, 0)
        if step == 1:
            assert prefixes == raw
        check = prefix_controls(prefixes, drift, p)
        result.update(steps=1, every_start=check["all_starts"],
                      centered_steps=int(check["centered"] == n))
    return result


def winding(pts, cr, kappa, p):
    """On reversing an edge, subtract its original forward reading."""
    n = len(pts)
    for turns in (-1, 0, 1, 2):
        j = 4
        value = 0
        for step in [1, -1]+[1 if turns > 0 else -1]*(n*abs(turns)):
            source = j if step > 0 else (j-1) % n
            value += step*cr[pts[source]][0].c[1]
            j = (j+step) % n
        assert j == 4 and value*kappa % p == turns % p


def verify(E, Q, marked=False):
    pts = [None]
    for _ in range(E.order-1):
        pts.append(E.add(pts[-1], Q))
    assert E.add(pts[-1], Q) is None and len(set(pts)) == E.order
    cubic, quadratic = Orbit(E, 3), Orbit(E, 2)
    cr, cp = cubic.accumulate(pts, marked)
    qr, qp = quadratic.accumulate(pts, marked)
    p, n = E.p, E.order
    kappa = pow(-E.b, (p-1)//3, p)
    assert cubic.periods[0].c == (0, kappa*kappa % p, 0)
    assert quadratic.periods[0].is_zero()
    winding(pts, cr, kappa, p)
    u = doubled = tau = 0
    count = [set() for _ in range(4)]
    for j, P in enumerate(pts):
        c, q = cr[P][0].c, qr[P][0].c
        assert recover(E, c, q) == P
        traces = local_pair(E, P)
        cumulative = ((4*doubled-u) % p, ((1-E.beta)**2*tau-u) % p)
        assert cubic.trace(cp[j]) == cubic.ext.F.embed(cumulative[0])
        assert quadratic.trace(qp[j]) == quadratic.ext.F.embed(cumulative[1])
        for bucket, value in zip(count, (traces, (c, q), cumulative, (cp[j][0], qp[j][0]))):
            bucket.add(value)
        if marked and j in (0, 1, 4, n-4):
            print("j, P, cubic labels, quadratic labels, traces", j, P,
                  [z.c for z in cr[P]], [z.c for z in qr[P]], traces)
            print("prefixes", [z.c for z in cp[j]], [z.c for z in qp[j]], cumulative)
        if P:
            u = (u+P[0]) % p
            doubled = (doubled+E.add(P, P)[0]) % p
            tau = (tau+E.tau(P)[0]) % p
    assert u == doubled == tau == 0
    assert len(count[0]) == (n+1)//2 and len(count[1]) == n
    raw = [c[0].c+q[0].c for c, q in zip(cp, qp)]
    drift = cubic.periods[0].c[1]
    controls = prefix_controls(raw, drift, p)
    controls.update(other_generators(pts, cr, qr, raw, drift, p))
    if marked:
        print("kappa, CM permutations", kappa, cubic.cm, quadratic.cm)
        print("periods", [z.c for z in cubic.periods], [z.c for z in quadratic.periods])
        print("distinct local trace, local split, prefix trace, prefix split", *map(len, count))
        print(controls)
    return len(count[2]), len(count[3]), controls


if __name__ == "__main__":
    verify(Curve.toy(79, 3), (25, 67), True)
    stats = Counter()
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.toy(p, pow(root, i, p))
            if E.order >= 7 and isprime(E.order) and E.order != p:
                trace, split, controls = verify(E, E.all_points()[0])
                stats.update(controls)
                stats.update(models=1, points=E.order, distinct_traced=trace,
                             distinct_split=split, full_traced=int(trace == E.order),
                             full_split=int(split == E.order),
                             full_centered=int(controls['centered'] == E.order))
    print(stats)
