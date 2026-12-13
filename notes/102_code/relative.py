"""Relative orientations and accumulated slopes. Run python3 -m notes.102_code.relative."""
from collections import Counter, defaultdict
from importlib import import_module
from itertools import product

from draft import Curve

tangent = import_module("notes.101_code.tangent")
chord = tangent.chord
O = (1, 0)


def homogeneous(p, point):
    """X/Z, Y/Z on the common model, for a valid nonidentity (c,e)."""
    c, e = point
    t = (c+2)*e*e % p
    return 12*t % p, -72*e % p, t*t % p


def add(p, left, right):
    """Add two valid (c,e) pairs on one model. Return (sum, normalized slope).

    A vertical chord has slope reading zero, as in note 97. No inversion
    for an identity or vertical chord, one batched inversion otherwise.
    """
    if left == O:
        return right, 0
    if right == O:
        return left, 0
    a, b, z = homogeneous(p, left)
    A, B, Z = homogeneous(p, right)
    v, u = (A*z-a*Z) % p, (B*z-b*Z) % p
    if not v:
        if u:
            return O, 0
        u, v = -3, left[1]  # tangent
    # m=u/v. The output coordinates have denominators v^2 L and v^3 L.
    L = z*Z % p
    X = (u*u*L-v*v*(a*Z+A*z)) % p
    Y = (u*(v*v*a*Z-X)-v**3*b*Z) % p
    # c'=3x'^3/y'^2-2, e'=-2y'/x'^2. Share the reciprocals.
    f, g = Y*Y*L % p, X*X % p
    inv = pow(f*g*v % p, -1, p)
    C = (3*X**3*g*v*inv-2) % p
    M = -2*Y*v*L*f*v*inv % p
    return (C, M), u*f*g*inv % p


def relative(p, c1, c2, rho):
    """Assume admissible affine fibers. Verify relative scale without taking roots."""
    rho %= p
    if not rho or c1 in (1, p-2) or c2 in (1, p-2):
        raise ValueError("expected two affine fibers and a nonzero orientation ratio")
    if ((1-c1)*(2+c2)**4*rho**6 - (1-c2)*(2+c1)**4) % p:
        raise ValueError("inconsistent relative orientation")
    return add(p, (c1, 1), (c2, rho))


def merge(p, left, right):
    """Compose the point and additive slope coordinates in a fixed frame."""
    P, a = left
    Q, b = right
    R, slope = add(p, P, Q)
    return R, (a+b+slope) % p


def advance(p, start, step, length):
    """Return endpoint and sum of length chord slopes, all in the original frame."""
    if length < 0:
        raise ValueError("expected a nonnegative length")
    if length == 0:
        return start, 0
    block = unit = step, 0
    for bit in bin(length)[3:]:  # leading 1 already in block
        block = merge(p, block, block)
        if bit == "1":
            block = merge(p, block, unit)
    return merge(p, (start, 0), block)


def reanchor(p, scale, rho):
    """Update d(T)/d(P) to d(T)/d(P+Q) after the last relative sum."""
    if scale == 0:
        raise ValueError("cannot anchor at O; keep the previous frame")
    return rho*pow(scale, -1, p) % p


def example():
    E = Curve.j0(79, 3)
    p, P, Q = E.p, (39, 25), (25, 67)
    c, d = tangent.encode(E, P)
    C, D = tangent.encode(E, Q)
    rho = D*pow(d, -1, p) % p
    print("inputs", (c, d), (C, D), "rho", rho)
    print("relative sum", relative(p, c, C, rho))
    print("all relative orientations", sorted((r, relative(p, c, C, r)[0][0])
          for r in {rho*s*pow(E.beta, i, p) % p for s in (-1, 1) for i in range(3)}))
    step = C, rho
    for length in (0, 1, 2, 3, 93, 94, 97, 100):
        (x, m), slope = advance(p, (c, 1), step, length)
        point = tangent.decode(E, (x, d*m % p))
        print(length, "sum", point, "frame", (x, m), "slopes", slope,
              "original", slope*pow(d, -1, p) % p)


def check_collisions(E, pairs, fibers):
    """All exceptional c(P) for fixed c(Q) come from differences of units."""
    # The three maps 1, 2, 1-phi commute with the units. All are invertible
    # here. Build their inverse permutations on the projected set for testing.
    images = {}
    for P, (c, _) in pairs.items():
        if P is None:
            continue
        row = (c, pairs[E.add(P, P)][0], pairs[E.tau(P)][0])
        assert images.setdefault(c, row) == row
    inverses = [{img[j]: c for c, img in images.items()} for j in range(3)]
    assert all(len(inv) == len(images) for inv in inverses)
    for C, row in images.items():
        predicted = {inv[v] for v in row for inv in inverses}
        actual = {c for c in images if len(set(fibers[c, C].values())) < 6}
        assert predicted == actual


def check_long_walk(E, Q):
    """Verify long supplied lengths against the slope identity independently."""
    P = E.mul(4, Q)
    c, d = tangent.encode(E, P)
    C, D = tangent.encode(E, Q)
    inv = pow(d, -1, E.p)
    step = C, D*inv % E.p
    for length in (10**6, 2**64-1, 2**256-1, 2**256+1):
        R = E.add(P, E.mul(length % E.order, Q))
        a, b = tangent.encode(E, R)
        total = chord.zeta(E, R)-chord.zeta(E, P)-length*chord.zeta(E, Q)
        assert advance(E.p, (c, 1), step, length) == ((a, b*inv % E.p), total*d % E.p)
        print("length bits, set bits, merges", length.bit_length(), length.bit_count(),
              length.bit_length()-1+length.bit_count())


def verify(E, Q, marked=False):
    p, n = E.p, E.order
    pts = [None]
    for _ in range(n-1):
        pts.append(E.add(pts[-1], Q))
    assert E.add(pts[-1], Q) is None and len(set(pts)) == n
    pairs = {P: tangent.encode(E, P) for P in pts}
    Z = {P: chord.zeta(E, P) for P in pts}
    h = {c: d*Z[P] % p for P, (c, d) in pairs.items()}
    fibers = defaultdict(dict)
    for P, (c, d) in pairs.items():
        inv = pow(d, -1, p) if d else 0
        for T, (C, D) in pairs.items():
            R = E.add(P, T)
            a, b = pairs[R]
            m = chord.slope(E, P, T)
            assert add(p, (c, d), (C, D)) == ((a, b), m)
            if not d or not D:
                continue
            rho = D*inv % p
            (result, scale), normalized = relative(p, c, C, rho)
            assert (result, d*scale % p) == (a, b) and normalized == d*m % p
            assert h[result] == scale*(h[c]+h[C]*pow(rho, -1, p)+normalized) % p
            assert fibers[c, C].setdefault(rho, result) == result
    assert all(len(group) == 6 for group in fibers.values())
    check_collisions(E, pairs, fibers)
    counts = Counter(len(set(group.values())) for group in fibers.values())

    if marked:
        print("projected sums per ordered fiber pair", counts)
        check_long_walk(E, Q)
        # Each entry includes the slope, so associativity checks both outputs.
        table = [[add(p, pairs[A], pairs[B]) for B in pts] for A in pts]
        for i, j, k in product(range(n), repeat=3):
            P, a = table[i][j]
            R, b = table[j][k]
            assert P == pairs[pts[(i+j) % n]] and R == pairs[pts[(j+k) % n]]
            left, l = table[(i+j) % n][k]
            right, r = table[i][(j+k) % n]
            assert left == right and (a+l-b-r) % p == 0
        for i, P in enumerate(pts):
            d = pairs[P][1] or 1
            frame_inv = pow(d, -1, p)
            def in_frame(T):
                x, y = pairs[T]
                return x, y*frame_inv % p
            total, scale = 0, 1
            step = in_frame(Q)
            for length in range(2*n+1):
                R = pts[(i+length) % n]
                expected = in_frame(R), total*d % p
                assert advance(p, in_frame(P), step, length) == expected
                assert total == (Z[R]-Z[P]-length*Z[Q]) % p
                # Independently reanchor after each edge. At O we must stay
                # in the original frame until the next point is available.
                if R is None:
                    scale = step[1]
                else:
                    assert scale == in_frame(R)[1]
                    ratio = reanchor(p, scale, step[1])
                    (_, factor), _ = relative(p, pairs[R][0], step[0], ratio)
                    scale = scale*factor % p
                assert scale == in_frame(E.add(R, Q))[1]
                total = (total+chord.slope(E, R, Q)) % p
        print("triples, walks", n**3, n*(2*n+1))
    return counts


if __name__ == "__main__":
    import argparse
    from sympy import isprime, primerange, primitive_root

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="no exhaustive tests")
    args = parser.parse_args()
    example()
    if args.example:
        raise SystemExit
    verify(Curve.toy(79, 3), (25, 67), True)
    models = checks = 0
    counts = Counter()
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.toy(p, pow(root, i, p))
            if E.order >= 7 and isprime(E.order) and E.order != p:
                counts.update(verify(E, E.all_points()[0]))
                checks += E.order**2
                models += 1
    print("models, pairs, projected output counts", models, checks, counts)
