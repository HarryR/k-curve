"""Run python3 -Werror -m notes.112_code.domains [--example] [--diagram]."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from importlib import import_module
from itertools import product
from cmath import phase, rect
from math import pi, sqrt
from pathlib import Path

from draft import CompanionPair, Curve, Eis, W
from draft.eisenstein import UNITS, ZERO

encode = import_module("notes.101_code.tangent").encode
R, S = (50, 5), (1, 43)


def domains(E):
    return ({Eis(k) % E.annihilator() for k in range(E.order)},
            {E.lift(a) for a in range(E.p)})


def example(pair):
    E, F = pair.curve, pair.companion
    print(" k    P           z        label   companion    tangent labels")
    for k in (5, 6, 10, 12):
        P, z = E.mul(k, R), Eis(k) % E.annihilator()
        a = pair.transfer_label(k)
        print(f"{k:2}   {P!s:10}  {z!s:9} {a:4}    {F.mul(a, S)!s:12} {pair.tangent_labels(P, R)}")
    print("label 5:", pair.label_preimages(5))
    print("labels (5, 9):", pair.label_preimages(5, 9))
    print("labels (5, 11):", pair.label_preimages(5, 11))


def check_inverse(pair, ref, expected):
    E, F = pair.curve, pair.companion
    A, B = domains(E)
    labels, doubled, tangent = defaultdict(list), {}, defaultdict(list)
    for k in range(E.order):
        z = Eis(k) % E.annihilator()
        a, b = pair.transfer_label(k), pair.transfer_label(2*k)
        assert F.scalar_ev(z.conj()) == a == E.ev(z)
        labels[a].append(k)
        assert (a, b) not in doubled
        doubled[a, b] = k
        assert pair.label_preimages(a, b) == (k,)
        assert pair.transfer_label(k*E.glv_lambda()) == E.beta*a % E.p
    for a in range(E.p):
        assert pair.label_preimages(a) == tuple(labels[a])
    d0 = encode(E, ref)[1]
    for P in [None, *E.all_points()]:
        readings = pair.tangent_labels(P, ref)
        assert readings == tuple(encode(E, Q)[1]*pow(d0, -1, E.p) % E.p
                                 for Q in (P, E.add(P, P)))
        tangent[readings].append(P)
    for obs, points in tangent.items():
        assert len(points) <= 2
        assert set(pair.tangent_preimages(obs, ref)) == set(points)
    stats = len(A & B), sum(bool(v) for v in labels.values()), len(tangent)
    print(f"{E.order} -> {E.p}: overlap {stats[0]}, labels {stats[1]}, "
          f"double labels {len(doubled)}, tangent pairs {stats[2]}")
    assert stats == expected
    if E.p <= 79:
        for a, b in product(range(E.p), repeat=2):
            assert set(pair.tangent_preimages((a, b), ref)) == set(tangent.get((a, b), ()))


def check_carries(pair):
    E, F = pair.curve, pair.companion
    p, n, rho = E.p, E.order, E.annihilator()
    z = [Eis(i) % rho for i in range(n)]
    a = [pair.transfer_label(i) for i in range(n)]
    d = [pair.tangent_labels(E.mul(i, R), R)[0] for i in range(n)]
    assert len(set(d)) == 55
    assert sum(a[i] == d[i] for i in range(n)) == 13
    assert all(d[E.glv_lambda()*i % n] == E.beta*d[i] % p for i in range(n))
    assert all((W*r) % rho == W*r for r in z)
    unit_values = {E.ev(u) for u in (ZERO, *UNITS)}
    moves = {u: F.mul(E.ev(u), S) for u in (ZERO, *UNITS)}
    companion = [F.mul(v, S) for v in a]
    counts, doubles, direct, direct_doubles = Counter(), Counter(), Counter(), Counter()
    for i, j in product(range(n), repeat=2):
        k = (i+j) % n
        q = (z[i]+z[j]).round_div(rho)
        assert z[i]+z[j] == z[k]+q*rho
        assert E.ev(q) == (a[k]-a[i]-a[j]) % p
        assert F.add(F.add(companion[i], companion[j]), moves[q]) == companion[k]
        counts[q] += 1
        delta = (d[k]-d[i]-d[j]) % p
        direct[delta] += 1
        if i == j:
            doubles[q] += 1
            direct_doubles[delta] += 1
    assert counts[ZERO] == 5485 and all(counts[u] == 654 for u in UNITS)
    assert doubles[ZERO] == 25 and all(doubles[u] == 12 for u in UNITS)
    assert len(direct) == 79 and len(direct_doubles) == 43
    assert sum(direct_doubles[v] for v in unit_values) == 1
    assert pair.label_preimages(5) == (5, 6)
    assert pair.label_preimages(5, 0) == ()
    assert pair.label_preimages(5, 9) == (5,) and pair.label_preimages(5, 11) == (6,)
    assert pair.transfer_label(14) == 36 and pair.transfer_label(35) == 55
    assert Counter(Counter(a).values()) == {1: 61, 2: 18}
    print("9,409 additions and 97 doublings verified, including companion displacements")


def check(pair):
    check_carries(pair)
    check_inverse(pair, R, (79, 79, 97))
    check_inverse(CompanionPair(pair.companion, pair.curve, R), S, (79, 79, 79))
    for p, b, q, c, expected in [
            (67, 2, 73, 13, (67, 67, 73)),
            (31, 3, 43, 7, (31, 31, 37)),
            (661, 23, 673, 5, (655, 661, 673)),
            (673, 5, 661, 23, (655, 661, 661))]:
        E, F = Curve.j0(p, b), Curve.j0(q, c)
        other = CompanionPair(E, F, next(iter(F.all_points())))
        check_inverse(other, next(iter(E.all_points())), expected)
        if p == 31:
            assert other.tangent_preimages((7, 30), (1, 2)) == ((6, 8), (18, 10))
    for invalid in (lambda: pair.tangent_labels(R, None),
                    lambda: pair.tangent_preimages((1, 1), None)):
        try:
            invalid()
        except ValueError:
            continue
        raise AssertionError("accepted the identity as a reference")


def diagram(E):
    """Draw both Voronoi cells in the E orientation, with exact lattice membership."""
    rho = E.annihilator()
    A, B = domains(E)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 548" role="img">',
           '<title>Labels 5 and 6 agree. After doubling their residues are 9 and 11.</title>',
           '<rect width="940" height="548" rx="12" fill="#f8fafc"/>',
           '<g font-family="DejaVu Sans,sans-serif" text-anchor="middle" fill="#192d46">']
    blue, teal, amber = "#314c78", "#00766c", "#bc520e"

    def text(x, y, value, size=16):
        out.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}">{value}</text>')

    def xy(z):
        return cx + 35*z.real, 260 - 35*z.imag

    def loc(z):
        return xy(z.a + z.b*complex(-.5, sqrt(3)/2))

    def dot(z, color, radius):
        x, y = loc(z)
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{color}"/>')

    def cell(m, color, dash):
        angle = phase(m.a + m.b*complex(-.5, sqrt(3)/2)) + pi/6
        corners = [xy(rect(sqrt(m.norm()/3), angle+i*pi/3)) for i in range(6)]
        coords = " ".join(f"{x:.1f},{y:.1f}" for x, y in corners)
        out.append(f'<polygon points="{coords}" fill="{color}" fill-opacity=".045" '
                   f'stroke="{color}" stroke-dasharray="{dash}" stroke-width="2"/>')

    for cx, factor in ((235, 1), (705, 2)):
        text(cx, 34, "Before doubling" if factor == 1 else "After doubling", 21)
        cell(rho, blue, "none")
        cell(E.pi, teal, "7 4")
        for z in sorted(A, key=lambda z: (z.a, z.b)):
            dot(z, "#96aac0" if z in B else amber, 3.5 if z in B else 4.5)
        z1, z2 = (Eis(factor*k) % rho for k in (5, 6))
        if factor == 1:
            x, y = loc(z1)
            X, Y = loc(z2)
            out.append(f'<line x1="{x:.1f}" y1="{y:.1f}" x2="{X:.1f}" y2="{Y:.1f}" '
                       f'stroke="{blue}" stroke-width="2"/>')
        for z, color, k in [(z1, amber, 5), (z2, teal, 6)]:
            x, y = loc(z)
            dot(z, "#fff", 10)
            dot(z, color, 7)
            out.append(f'<rect x="{x-21:.1f}" y="{y-40:.1f}" width="42" height="25" '
                       f'rx="5" fill="#fff" stroke="{color}"/>')
            text(x, y-22, factor*k)
        text(cx, 487, "5 and 6 both read 5" if factor == 1 else "10 reads 9     ·     12 reads 11", 18)
    text(470, 527, "Solid   group cell (97)       Dashed   field cell (79)       Orange rim   18 outer representatives")
    out.append("</g></svg>")
    Path(__file__).with_name("domains.svg").write_text("\n".join(out)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    parser.add_argument("--diagram", action="store_true")
    args = parser.parse_args()
    pair = CompanionPair(Curve.toy(79, 3), Curve.toy(97, 5), S)
    if args.diagram:
        diagram(pair.curve)
    if args.example:
        example(pair)
    if not (args.diagram or args.example):
        check(pair)
