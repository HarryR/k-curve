"""Torsion coordinates, tangent transport and the slope primitive.
Run python3 -Werror -m notes.101_code.tangent [--example].
"""
from collections import Counter, defaultdict
from importlib import import_module

from draft import Curve

split = import_module("notes.100_code.split")
chord = import_module("notes.97_code.telescope")


def encode(E, P):
    c, d = split.modes(E, P)
    return c[1], d[1]


def decode(E, pair):
    c, d = pair
    if pair == (1, 0):
        return None
    p = E.p
    if not d or not (c+2) % p or (E.b*d**6*(c+2)**4-1728*(1-c)) % p:
        raise ValueError("outside the affine chart")
    x = 12*pow((c+2)*d*d, -1, p) % p
    y = -d*x*x*pow(2, -1, p) % p
    return x, y


def normalized(E, c):
    """Model and point of orientation 1, using no representative on E."""
    p = E.p
    if c == 1 or not (c+2) % p:
        raise ValueError("expected an affine fiber")
    t = pow(c+2, -1, p)
    b = 1728*(1-c)*t**4 % p
    if pow(b*pow(E.b, -1, p), (p-1)//6, p) != 1:
        raise ValueError("fiber is not rational on this curve")
    return Curve(p, b, E.order), (12*t % p, -72*t*t % p)


def h_value(E, c):
    if c == 1:
        return 0
    model, point = normalized(E, c)
    return chord.zeta(model, point)


def multiply(E, c, k):
    """Return c([k]P), d([k]P)/d(P) on a nonidentity fiber."""
    model, point = normalized(E, c)
    return encode(model, model.mul(k, point))


def transport(E, c, action):
    """Return c', M, A, B with d'=M*d and h'=M*(A*h+B), h=d*Z."""
    p, beta = E.p, E.beta
    if action == "double":
        u, v = 4-3*c*c, 3*c-2
        return ((1-64*(1-c)*pow(u*u, -1, p)) % p,
                2*u*pow(v*v, -1, p) % p, 2, -3)
    if action == "tau":
        t, v = 1-beta, 3*c-2
        return ((1+3*(1-c)*(c+2)**2*pow(v*v, -1, p)) % p,
                t*v*(c+2)*pow(3*(2-c)**2, -1, p) % p,
                (1-beta**2) % p, -12*pow(t*(c+2), -1, p) % p)
    if action == "phi":
        return c, beta, beta**2 % p, 0
    if action == "neg":
        return c, -1 % p, -1, 0
    raise ValueError(action)


def compose(E, c, actions):
    """Compute the composite only from c, with no orientations or curve points."""
    if c == 1:
        raise ValueError("the identity has no nonzero orientation")
    scale, linear, offset = 1, 1, 0
    for action in actions:
        c, m, a, b = transport(E, c, action)
        scale = m*scale % E.p
        linear, offset = m*a*linear % E.p, m*(a*offset+b) % E.p
    return c, scale, linear, offset


def example():
    E = Curve.j0(79, 3)
    P = (39, 25)
    c, d = encode(E, P)
    h = h_value(E, c)
    model, point = normalized(E, c)
    print("normalized b, point, h", model.b, point, h)
    for j in range(9):
        C, M, A, B = compose(E, c, ["double"]*j)
        assert (C, M) == multiply(E, c, 2**j)
        print("j,c,d,h,M", j, C, M*d % E.p, (A*h+B) % E.p, M)
    print("eight doubles (c',M,A,B)", compose(E, c, ["double"]*8))
    print("composite affine update for h on return", A, B)


def inverse_slope(E, P, R):
    m = chord.slope(E, P, R)
    return -3*pow(m, -1, E.p) % E.p if m else 0


def defect(E, A, B, C):
    f = inverse_slope
    return (f(E, A, B)+f(E, E.add(A, B), C)-f(E, B, C)-f(E, A, E.add(B, C))) % E.p


def verify(E, Q, marked=False):
    p, n, beta = E.p, E.order, E.beta
    pts = [None]
    for _ in range(n-1):
        pts.append(E.add(pts[-1], Q))
    assert E.add(pts[-1], Q) is None and len(set(pts)) == n
    z = {P: chord.zeta(E, P) for P in pts}
    fibers = defaultdict(set)
    h_by_c = {}
    cc, dd = [], []
    for P in pts:
        c, d = encode(E, P)
        assert decode(E, (c, d)) == P
        cc.append(c)
        dd.append(d)
        if P is None:
            continue
        x, y = P
        m = chord.slope(E, P, P)
        assert m*d % p == -3 % p
        assert (4*E.add(P, P)[0]-(3*c-2)*x) % p == 0
        assert (c+2-3*x**3*pow(y*y, -1, p)) % p == 0
        h = d*z[P] % p
        fibers[c].add(d)
        assert h_by_c.setdefault(c, h) == h
        for action, R in (("double", E.add(P, P)), ("tau", E.tau(P)),
                          ("phi", E.phi(P)), ("neg", E.mul(-1, P))):
            C, M, A, B = compose(E, c, [action])
            D = M*d % p
            assert (C, D) == encode(E, R)
            assert (A*h+B-D*z[R]) % p == 0
        assert compose(E, c, ["double", "tau"]) == compose(E, c, ["tau", "double"])
    units = {s*pow(beta, i, p) % p for i in range(3) for s in (1, -1)}
    assert all(len(ds) == 6 and {next(iter(ds))*u % p for u in units} == ds
               for ds in fibers.values())
    assert len(fibers)*6 == n-1
    for c, ds in fibers.items():
        model, point = normalized(E, c)
        assert model.on_curve(point) and encode(model, point) == (c, 1)
        assert h_value(E, c) == h_by_c[c]
        d = min(ds)
        P = decode(E, (c, d))
        for k in (range(n) if marked else (0, 1, 2, 3, 7, n//2, n-1, n)):
            C, M = multiply(E, c, k)
            assert (C, M*d % p) == encode(E, E.mul(k, P))
    assert sum(cc) % p == pow(-E.b, 2*((p-1)//3), p) and sum(dd) % p == 0
    C, D = 0, 0
    prefixes = set()
    centered = set()
    mean = sum(cc)*pow(n, -1, p) % p
    for i, (c, d) in enumerate(zip(cc, dd)):
        prefixes.add((C, D))
        centered.add(((C-i*mean) % p, D))
        C, D = (C+c) % p, (D+d) % p
    if marked:
        print("c=70 fiber", sorted(fibers[70]))
        print("next c after +Q", [encode(E, E.add(decode(E, (70, d)), Q))[0]
                                  for d in sorted(fibers[70])])
        print("local distinct c,d,pair", len(set(cc)), len(set(dd)), len(set(zip(cc, dd))))
        print("prefix distinct raw, centered", len(prefixes), len(centered))
        print("period, first four", C, D, sum(cc[:4]) % p, sum(dd[:4]) % p)
        print("inverse-slope defect Q,Q,2Q", defect(E, Q, Q, E.add(Q, Q)))
        for c, h in h_by_c.items():
            out, M, A, B = compose(E, c, ["double"]*8)
            assert out == c and M == -beta % p and (A*h+B-h) % p == 0
            assert A != 1 and h == B*pow(1-A, -1, p) % p
    return len(prefixes), len(centered)


if __name__ == "__main__":
    import argparse
    from sympy import isprime, primerange, primitive_root

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="only run the coordinate example")
    args = parser.parse_args()
    example()
    if args.example:
        raise SystemExit
    verify(Curve.toy(79, 3), (25, 67), True)
    stats = Counter()
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.toy(p, pow(root, i, p))
            if E.order >= 7 and isprime(E.order) and E.order != p:
                raw, centered = verify(E, E.all_points()[0])
                stats.update(models=1, points=E.order, raw=raw, centered=centered,
                             full_raw=int(raw == E.order), full_centered=int(centered == E.order))
    print(stats)
