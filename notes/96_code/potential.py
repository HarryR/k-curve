"""Potential in Eisenstein, Hurwitz and centered chord coordinates.
Run python3 -m notes.96_code.potential from the repository root.
"""
from dataclasses import dataclass
from importlib import import_module
from itertools import combinations_with_replacement

import numpy as np
from sympy import Matrix, isprime, primerange, primitive_root
from sympy.polys.matrices import DomainMatrix

from draft import ChordChart, Curve, Eis, Frame, Hurwitz

vol = import_module("notes.93_code.volume")
area = vol.area

# Coordinates (u.a,u.b,v.a,v.b). First two planes stay fixed under v -> -v.
PLANES = [(0, 1), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3)]
J = np.array([1, 1, -1, -1, -1, -1])


def point_vector(E, P):
    if P is None:
        return np.zeros(4, dtype=np.int64)
    u, v = Frame.from_xy(E, P).vector
    return np.array([u.a, u.b, v.a, v.b], dtype=np.int64)


def hurwitz(x):
    a, b, c, d = x
    return Hurwitz.from_eis_coords(Eis(a, b), Eis(c, d))


def wedge(x, y):
    return np.stack([x[..., i]*y[..., j]-x[..., j]*y[..., i]
                     for i, j in PLANES], axis=-1)


def plane_map(images):
    return np.stack([wedge(images[i], images[j]) for i, j in PLANES])


# Rows convert a bivector to the doubled (A,D) convention from note 95.
BASIS = np.eye(4, dtype=np.int64)
HAM = vol.coords(list(map(hurwitz, BASIS)))
PAIR = np.stack([vol.signature(HAM[[i, j]]) for i, j in PLANES])
assert Matrix(PAIR).det() != 0


@dataclass
class FoldedPotential:
    chart: ChordChart
    period: np.ndarray
    by_slope: dict

    def read(self, P):
        if P is None:
            return np.zeros(6, dtype=np.int64)
        state = self.chart.state(P)
        row = self.by_slope[state.slope]
        return (row if state.branch else J*row).copy()

    @classmethod
    def build(cls, E, Q):
        """Q generates the full odd-order toy group. Store branch 1 per slope."""
        n = E.order
        if n < 3 or n % 2 == 0:
            raise ValueError("expected odd order >= 3")
        chart = ChordChart.at(E, Q)
        x = point_vector(E, None)
        P = None
        prefix = np.zeros(6, dtype=np.int64)
        records = {}
        for j in range(1, n//2+1):
            P = E.add(P, Q)
            if P is None:
                raise ValueError("step does not generate the group")
            state = chart.state(P)
            if state.slope in records:
                raise ValueError("step does not generate the group")
            y = point_vector(E, P)
            prefix = prefix+wedge(x, y)
            records[state.slope] = j, state.branch, prefix
            x = y
        # The middle edge P -> -P is its own reflected reversal.
        period = prefix-J*prefix+wedge(x, x*[1, 1, -1, -1])
        values = {}
        for slope, (j, branch, subtotal) in records.items():
            g = n*subtotal-j*period
            values[slope] = g if branch else J*g
        return cls(chart, period, values)


def reference(E, pts):
    x = np.stack([point_vector(E, P) for P in pts])
    edges = wedge(x, np.roll(x, -1, axis=0))
    n = len(pts)
    W = edges.sum(axis=0)
    G = np.vstack([np.zeros(6, dtype=int), np.cumsum(n*edges-W, axis=0)[:-1]])
    assert np.array_equal(G[(-np.arange(n)) % n], G*J)
    assert not W[:2].any()
    h = vol.coords(map(hurwitz, x))
    direct = vol.signature(np.stack([h, np.roll(h, -1, axis=0)], axis=1))
    assert np.array_equal(edges @ PAIR, direct)
    assert np.array_equal((np.roll(G, -1, axis=0)-G) @ PAIR, n*direct-direct.sum(axis=0))
    return x, W, G


def transport(E, pts, g):
    # CM maps (u,v) to (omega*u,v). Point negation flips both v axes.
    cm = np.array([[0, 1, 0, 0], [-1, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    for _ in range(3):
        for sign in (1, -1):
            orbit = [E.mul(sign, P) for P in pts]
            transform = BASIS if sign == 1 else np.diag([1, 1, -1, -1])
            _, _, observed = reference(E, orbit)
            assert np.array_equal(g @ plane_map(transform), observed)
        pts = list(map(E.phi, pts))
        g = g @ plane_map(cm)


def rank(x):
    return DomainMatrix.from_Matrix(Matrix(x.tolist())).to_field().rank()


def ratio_check(design, g):
    # If nullity exceeds the separate column dependencies, check whether
    # every possible denominator is forced to vanish at some sample.
    d = design.shape[1]
    system = np.column_stack([design, design*g[:, None]])
    r = rank(system)
    if r == 2*d:
        return r, len(g)
    reduced, pivots = DomainMatrix.from_Matrix(Matrix(system.tolist())).to_field().rref()
    free = [i for i in range(2*d) if i not in pivots]
    kernel = Matrix.zeros(2*d, len(free))
    right = reduced.to_Matrix()[:r, free]
    for j, col in enumerate(free):
        kernel[col, j] = 1
    for j, col in enumerate(pivots):
        kernel[col, :] = -right[j, :]
    denominators = Matrix(design.tolist()) * kernel[d:, :]
    forced = sum(denominators.row(j).is_zero_matrix for j in range(len(g)))
    return r, forced


def degrees(x, G, max_degree=5):
    """Exact rational ranks on the supplied sample rows."""
    features = [np.ones(len(x), dtype=np.int64)]
    for degree in range(1, max_degree+1):
        for powers in combinations_with_replacement(range(x.shape[1]), degree):
            features.append(x[:, powers].prod(axis=1))
        design = np.column_stack(features)
        r = rank(design)
        joint = rank(np.column_stack([design, G]))
        print("degree, columns, rank, rank with G", degree, len(features), r, joint)
        if degree == 2:
            # A ratio p/q fitting a column needs p-G_i*q=0 at each node.
            print("quadratic ratio (rank, forced zero denominators)",
                  [ratio_check(design, g) for g in G.T])
        if r == len(x):
            break


def interpolate(nodes, values, modulus=None):
    """Newton coefficients, exactly over Q or over a prime field."""
    from fractions import Fraction
    coeff = [int(v) if modulus else Fraction(int(v)) for v in values]
    for step in range(1, len(nodes)):
        for i in range(len(nodes)-1, step-1, -1):
            diff = coeff[i]-coeff[i-1]
            gap = int(nodes[i]-nodes[i-step])
            coeff[i] = diff*pow(gap, -1, modulus) % modulus if modulus else diff/gap
    for z, actual in zip(nodes, values):
        y = 0
        for x, c in zip(reversed(nodes), reversed(coeff)):
            y = c+(z-x)*y
            if modulus:
                y %= modulus
        assert y == int(actual)
    return max((i for i, c in enumerate(coeff) if c), default=-1)


def slope_test(folded):
    # Infinity has its own row. O is evaluated separately as zero.
    rows = folded.by_slope
    finite = sorted(m for m in rows if m is not None)
    columns = np.stack([rows[m] for m in finite]).T
    print("finite slope count, branch-1 degrees over Q", len(finite),
          [interpolate(finite, col) for col in columns])


def field_test(E, Q, pts, W, G):
    """Evaluate the mixed wedge as xY-yX over the base field."""
    a, b = Q
    p = E.p
    beta = E.beta
    evaluate = np.array([0, 0, 1, beta, beta, beta*beta])
    g = G @ evaluate % p
    w = int(W @ evaluate % p)
    chart = ChordChart.at(E, Q)
    for j in range(1, len(pts)-1):
        x, y = pts[j]
        X, Y = pts[j+1]
        m = (3*a*a*pow(2*b, -1, p) if x == a else (y-b)*pow(x-a, -1, p)) % p
        assert m == chart.state(E.add(pts[j], chart.H)).slope
        area_xy = (x*Y-y*X) % p
        assert area_xy == (-a*m**3+3*b*m*m-3*a*a*m+a*b) % p
        assert area_xy == (a*(Y-y)+3*b*(x+X)+6*a*b-6*a*a*m) % p
        assert (g[j+1]-g[j]-E.order*area_xy+w) % p == 0
    half = E.order//2
    nodes = [x for x, y in pts[1:half+1]]
    values = [int(g[j])*pow(pts[j][1], -1, p) % p for j in range(1, half+1)]
    degree = interpolate(nodes, values, p)
    print("field projection period, affine nodes, degree of g/y", w, len(nodes), degree)


def endpoint_test(x, G, W):
    """Compare every length through one full period against direct sums."""
    n = len(x)
    edges = wedge(x, np.roll(x, -1, axis=0))
    total = np.zeros_like(edges)
    for length in range(1, n+1):
        total += np.roll(edges, 1-length, axis=0)
        diff = np.roll(G, -length, axis=0)-G
        assert np.array_equal(n*total, diff + length*W)
        assert np.array_equal(n*total[:, :2], diff[:, :2])
    print("marked forward arcs", n*n)


def check(E, Q, marked=False):
    pts = area.cycle(E, Q)
    x, W, G = reference(E, pts)
    folded = FoldedPotential.build(E, Q)
    recovered = np.stack([folded.read(P) for P in pts])
    assert np.array_equal(W, folded.period) and np.array_equal(G, recovered)
    if not marked:
        return
    print("p,b,N", E.p, E.b, E.order, "rows", len(folded.by_slope),
          "distinct even, odd, all", *(len(np.unique(a, axis=0)) for a in [G[:, :2], G[:, 2:], G]))
    transport(E, pts, G)
    endpoint_test(x, recovered, folded.period)
    print("period", W, "doubled pair", W @ PAIR)
    for j in (1, 4, -4, 48):
        print(pts[j], folded.chart.state(pts[j]), G[j], G[j] @ PAIR)
    print("lift coordinates")
    degrees(x, G)
    frames = [Frame.from_xy(E, P) for P in pts[1:]]
    print("distinct CF words", len({tuple(f.address()) for f in frames}))
    print("eight frame coefficients on affine points")
    degrees(np.array([f.coeffs for f in frames]), G[1:], 2)
    slope_test(folded)
    field_test(E, Q, pts, W, G)


if __name__ == "__main__":
    check(Curve.toy(79, 3), (25, 67), True)
    models = points = 0
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            curve = Curve.toy(p, pow(root, i, p))
            if curve.order > 3 and isprime(curve.order):
                check(curve, curve.all_points()[0])
                points += curve.order
                models += 1
    print("control models, points", models, points)
