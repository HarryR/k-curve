"""Note 42: the Moore determinant D(P) = x y^7 - x^7 y is a Frobenius-EQUIVARIANT frame
statistic that resolves CM orientation. Expert-resolved follow-up to note 41. Run:
python3 draft/notes/42_code/moore_determinant.py

Setup = notes 40/41: E: y^2 = x^3 + 3 over F_7, psi(x,y) = (2x, y); levels ell = 13, 19.

For an affine point P = (x, y),  D(P) = det[[x, y], [x^7, y^7]] = x y^7 - x^7 y.
Covariance (general, verified): D(pi P) = D(P)^7   (Frobenius-equivariant),
                                D(psi P) = 2 D(P)   (eta = 2 on this curve).
So where D(P) != 0 the three CM representatives take distinct values D, 2D, 4D -- it
resolves ORIENTATION, which no Frobenius-INVARIANT statistic can (note 41). D(P) = 0 iff
x, y are linearly dependent over F_7 (the rational line, where Frobenius fixes coords).

The determinant is a basis-INDEPENDENT contraction of the coefficient frames: for any
F_7-basis b_i of the coordinate field with x = sum u_i b_i, y = sum v_i b_i,
    D(P) = sum_{i<j} (u_i v_j - u_j v_i) (b_i b_j^7 - b_i^7 b_j),
minors of the coefficient pairs against basis contributions. We check this THROUGH the
frame constructor (lift + Frame.from_vector + recover each nonzero pair; zero marker for a
zero pair) and under a basis change (shear + reverse): same field element either way, while
Frobenius on the point gives the 7th power.

Dimension benchmark: on the level-19 lines psi = pi^6, so a nonzero value obeys
D^(7^6) = 2 D and D^(7^9) = D; Frobenius then has an order-9 eigenvalue on the span of the
iterates, and ord_9(7) = 3, so such a span needs >= 3 dimensions over F_7. The observed
values attain this bound (span dimension 3).
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from draft import Curve                                     # noqa: E402
from draft.extension import ExtensionCurve                  # noqa: E402
from draft.frame import Frame                               # noqa: E402

P7 = 7


def difference(ec, P, Q):
    return ec.add(P, (Q[0], -Q[1]) if Q else None)


def generator(ec, ell, eigen, other):
    cof = ec.order()
    while cof % ell == 0:
        cof //= ell
    for _ in range(200):
        P = ec.mul(cof, ec._random_point())
        if not P:
            continue
        P = difference(ec, tuple(z ** 7 for z in P), ec.mul(other, P))
        if not P:
            continue
        while (nxt := ec.mul(ell, P)) is not None:
            P = nxt
        assert tuple(z ** 7 for z in P) == ec.mul(eigen, P)
        return P
    raise ValueError("eigenvector sample failed")


def order_mod(r, ell):
    d, x = 1, r % ell
    while x != 1:
        x, d = x * r % ell, d + 1
    return d


def D(P):
    return P[0] * P[1] ** P7 - P[0] ** P7 * P[1]            # x y^7 - x^7 y


def f7_rank(vals):                                         # rank over F_7 of the .c vectors
    rows = [list(v.c) for v in vals]
    n = len(rows[0]) if rows else 0
    rk = 0
    for col in range(n):
        pr = next((i for i in range(rk, len(rows)) if rows[i][col] % P7), None)
        if pr is None:
            continue
        rows[rk], rows[pr] = rows[pr], rows[rk]
        iv = pow(rows[rk][col], -1, P7)
        rows[rk] = [(a * iv) % P7 for a in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][col] % P7:
                f = rows[i][col]
                rows[i] = [(a - f * b) % P7 for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def solve(A, rhs):                                         # A u = rhs over F_7
    n = len(rhs); M = [A[i][:] + [rhs[i]] for i in range(n)]; rk = 0
    for col in range(n):
        pr = next((i for i in range(rk, n) if M[i][col] % P7), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        iv = pow(M[rk][col], -1, P7); M[rk] = [(a * iv) % P7 for a in M[rk]]
        for i in range(n):
            if i != rk and M[i][col] % P7:
                f = M[i][col]; M[i] = [(a - f * b) % P7 for a, b in zip(M[i], M[rk])]
        rk += 1
    return [M[i][n] for i in range(n)]


def run(base, ell, degree, eigs):
    ec = ExtensionCurve(base, degree); F = ec.F
    Cls = type(F.embed(0)); n = F.n
    beta = F.embed(2)
    basis = [Cls(F, tuple(1 if i == k else 0 for i in range(n))) for k in range(n)]
    change = lambda bs: [list(reversed(bs))[k] + (list(reversed(bs))[k - 1] if k else F.zero())
                         for k in range(len(bs))]
    lines = [generator(ec, ell, r, s) for r, s in (eigs, eigs[::-1])]
    print(f"--- level {ell} ---")
    checks = 0
    for idx, r in enumerate(eigs):
        G = lines[idx]
        vals, zeros = [], 0
        for a in range(1, ell):
            P = ec.mul(a, G); d = D(P); vals.append(d)
            zeros += (d == F.zero())
            assert D((P[0] ** P7, P[1] ** P7)) == d ** P7          # D(pi P) = D(P)^7
            assert D((beta * P[0], P[1])) == beta * d              # D(psi P) = 2 D(P)
        distinct = len(set(vals))
        dim = f7_rank([v for v in vals if v != F.zero()]) if distinct > 1 else 0
        tag = "rational line (negative control)" if order_mod(r, ell) == 1 else \
              f"injective, span dim {dim}"
        print(f" r={r:2d}: pts {ell-1:2d}  distinct D {distinct:2d}  D=0 {zeros:2d}  -> {tag}")

        # basis-independent coefficient-frame contraction (identity + shear/reverse)
        for bset in (basis, change(basis)):
            A = [[bset[k].c[i] for k in range(n)] for i in range(n)]
            contrib = [[bset[i] * bset[j] ** P7 - bset[i] ** P7 * bset[j] for j in range(n)]
                       for i in range(n)]
            for a in range(1, ell):
                P = ec.mul(a, G)
                u, v = solve(A, list(P[0].c)), solve(A, list(P[1].c))
                uu, vv = [], []
                for ui, vi in zip(u, v):
                    if ui % P7 == 0 and vi % P7 == 0:                 # zero marker
                        uu.append(0); vv.append(0); continue
                    rv = Frame.from_vector(base, base.lift(ui), base.lift(vi)).vector
                    uu.append(base.ev(rv[0])); vv.append(base.ev(rv[1]))
                total = F.zero()
                for i in range(n):
                    for j in range(i + 1, n):
                        total = total + F.embed((uu[i] * vv[j] - uu[j] * vv[i]) % P7) * contrib[i][j]
                assert total == D(P)
                checks += 1
    print(f" coefficient-frame contraction == x y^7 - x^7 y at {checks} inputs "
          f"(two F_7-bases, through Frame.from_vector)")


def main() -> None:
    random.seed(42)
    base = Curve.toy(7, 3)
    run(base, 13, 12, (1, 7))
    run(base, 19, 9, (5, 9))
    print(f"ord_9(7) = {order_mod(7, 9)}  =>  a nonzero Frobenius-equivariant output carrying "
          f"psi = pi^6 needs >= 3 dims over F_7 (attained on the level-19 lines)")
    print("OK: the Moore determinant is a basis-independent, Frobenius-equivariant frame "
          "readout that resolves CM orientation (D, 2D, 4D on an orbit)")


if __name__ == "__main__":
    main()
