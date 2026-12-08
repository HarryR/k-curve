"""Note 43: CF WORDS alone (no content scalar) and the orientation law. Expert-resolved
closure of note 42. Run: python3 draft/notes/43_code/mixed_row_words.py

Setup = notes 41/42: E: y^2=x^3+3 over F_7, psi(x,y)=(2x,y); extension lines of ell=13,19.
For P=(x,y) expand x = sum u_i b_i, y = sum v_i b_i over an F_7-basis b_i; row i = (u_i,v_i).
The CF WORD of a nonzero row determines its reduced projective direction [u_i:v_i] in
P^1(F_7) (its content is a unit mod pi), with a zero marker for a zero row.

(1) One word per row is INSUFFICIENT. In the adapted basis b1=x, b2=y (same for the whole
    orbit), the only nonzero rows of P, psiP, psi^2P are (1,0),(0,1) / (2,0),(0,1) /
    (4,0),(0,1): directions infinity and 0 for all three, zero markers equal -> the
    words-only tuple is identical while D = D,2D,4D. No basis-independent decoder from that
    interface can resolve it. (Verified on 48 nonzero extension-line inputs.)

(2) Adding the word of the ROW-SUM restores orientation. In that basis the summed rows are
    (1,1),(2,1),(4,1): distinct directions, separating the three representatives. (48.)

(3) General: from the directions of the nonzero rows and their pairwise sums, the rows are
    reconstructed UP TO ONE COMMON F_7^* factor (two independent anchor rows fixed by a
    sum direction; each other row aligned by one sum with an anchor). The common scale
    cancels in z = x/y, so z is recovered exactly from WORDS alone -- no content scalar, no
    discrete log -- in a generic basis, and obeys z(pi P)=z(P)^7, z(psi P)=2 z(P). (48.)
    What is lost by dropping each row's content independently is the inter-row ALIGNMENT;
    dropping only one COMMON scale preserves the orientation phase (not the Moore value
    itself, since D(cx,cy)=c^2 D).
"""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from draft import Curve                                     # noqa: E402
from draft.extension import ExtensionCurve                  # noqa: E402
from draft.frame import Frame                               # noqa: E402

P7 = 7
base = Curve.toy(7, 3)
cross = lambda a, b: (a[0] * b[1] - a[1] * b[0]) % P7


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
    return P[0] * P[1] ** P7 - P[0] ** P7 * P[1]


def row_dir(u, v):
    """projective direction [u:v] in P^1(F_7) read from the CF WORD (content dropped)."""
    if u % P7 == 0 and v % P7 == 0:
        return None                                        # zero marker
    fr = Frame.from_vector(base, base.lift(u % P7), base.lift(v % P7))
    a, c = base.ev(fr.slope[0]), base.ev(fr.slope[1])
    return (1, (c * pow(a, -1, P7)) % P7) if a % P7 else (0, 1)


def coords_solver(bset, n):
    A = [[bset[k].c[i] for k in range(n)] for i in range(n)]

    def solve(zc):
        M = [A[i][:] + [zc[i]] for i in range(n)]; rk = 0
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
        return [M[i][n] % P7 for i in range(n)]
    return solve


def rows_of(P, solve):
    return list(zip(solve(list(P[0].c)), solve(list(P[1].c))))


def reconstruct_xy(rows, F, bset, n):
    """A representative (X, Y) of (x, y) from WORDS of rows + pairwise sums, determined up
    to ONE common F_7^* scale (not the whole field): X = x/c, Y = y/c for some c in F_7^*."""
    nz = [i for i in range(n) if not (rows[i][0] % P7 == 0 and rows[i][1] % P7 == 0)]
    d = {i: row_dir(*rows[i]) for i in nz}
    i0 = nz[0]
    j0 = next(j for j in nz[1:] if cross(d[i0], d[j]))     # independent anchor
    tsum = row_dir((rows[i0][0] + rows[j0][0]) % P7, (rows[i0][1] + rows[j0][1]) % P7)
    beta = (-cross(d[i0], tsum)) * pow(cross(d[j0], tsum), -1, P7) % P7
    R = {i0: d[i0], j0: (beta * d[j0][0] % P7, beta * d[j0][1] % P7)}
    for k in nz:
        if k in R:
            continue
        m = i0 if cross(d[k], d[i0]) else j0               # anchor independent from row k
        t = row_dir((rows[k][0] + rows[m][0]) % P7, (rows[k][1] + rows[m][1]) % P7)
        lam = (-cross(R[m], t)) * pow(cross(d[k], t), -1, P7) % P7
        R[k] = (lam * d[k][0] % P7, lam * d[k][1] % P7)
    xr = sum((F.embed(R.get(i, (0, 0))[0]) * bset[i] for i in range(n)), F.zero())
    yr = sum((F.embed(R.get(i, (0, 0))[1]) * bset[i] for i in range(n)), F.zero())
    return xr, yr


def main() -> None:
    random.seed(43)
    collide = separate = recon = whole = 0
    for ell, degree, eigs in ((13, 12, (1, 7)), (19, 9, (5, 9))):
        ec = ExtensionCurve(base, degree); F = ec.F
        Cls = type(F.embed(0)); n = F.n; beta = F.embed(2)
        poly_basis = [Cls(F, tuple(1 if i == k else 0 for i in range(n))) for k in range(n)]
        lines = [generator(ec, ell, r, s) for r, s in (eigs, eigs[::-1])]
        for idx, r in enumerate(eigs):
            if order_mod(r, ell) == 1:
                continue                                   # rational line: D = 0
            G = lines[idx]
            poly_solve = coords_solver(poly_basis, n)
            for a in range(1, ell):
                P = ec.mul(a, G)
                orbit = [P, (beta * P[0], P[1]), (beta * beta * P[0], P[1])]
                Ds = [D(Q) for Q in orbit]
                assert len({str(x) for x in Ds}) == 3      # D, 2D, 4D distinct

                # --- adapted basis b1=x, b2=y (fixed across the orbit), completed ---
                bset = [P[0], P[1]]
                for e in range(n):
                    if len(bset) == n:
                        break
                    trial = bset + [Cls(F, tuple(1 if i == e else 0 for i in range(n)))]
                    M = [list(b.c) for b in trial]; rk = 0
                    for col in range(n):
                        pr = next((i for i in range(rk, len(M)) if M[i][col] % P7), None)
                        if pr is None:
                            continue
                        M[rk], M[pr] = M[pr], M[rk]
                        iv = pow(M[rk][col], -1, P7); M[rk] = [(z * iv) % P7 for z in M[rk]]
                        for i in range(len(M)):
                            if i != rk and M[i][col] % P7:
                                f = M[i][col]; M[i] = [(z - f * w) % P7 for z, w in zip(M[i], M[rk])]
                        rk += 1
                    if rk == len(trial):
                        bset = trial
                asolve = coords_solver(bset, n)
                wo, ws = [], []
                for Q in orbit:
                    rw = rows_of(Q, asolve)
                    wo.append(tuple(row_dir(u, v) for u, v in rw))               # words only
                    ws.append(tuple(row_dir(u, v) for u, v in rw)
                              + (row_dir((rw[0][0] + rw[1][0]) % P7,
                                         (rw[0][1] + rw[1][1]) % P7),))           # + row-sum
                assert wo[0] == wo[1] == wo[2]              # (1) words-only COLLIDES
                assert len(set(ws)) == 3                    # (2) with row-sum SEPARATES
                collide += 1; separate += 1

                # --- (3) reconstruct z = x/y from mixed-row words (generic basis) ---
                rows = rows_of(P, poly_solve)
                X, Y = reconstruct_xy(rows, F, poly_basis, n)
                zrec = X * Y.inv()
                assert zrec == P[0] * P[1].inv()           # exact x/y, words only, no content
                assert (beta * P[0]) * P[1].inv() == beta * zrec     # z(psi P) = 2 z
                assert (P[0] ** P7) * (P[1] ** P7).inv() == zrec ** P7  # z(pi P) = z^7
                recon += 1

                # --- (4) the curve equation fixes the one common scale -> whole point + exact D
                # (X,Y) is (x,y) up to a single c in F_7^*; if both (x,y),(cx,cy) are on
                # y^2=x^3+3 then (c-1)(c^2 x^3 - 3(c+1))=0, so c!=1 forces x^3,y^2 in F_7,
                # i.e. P over F_{7^6}. The tested lines have minimal degree 12,9,9 (> 6).
                on = [c for c in range(1, P7)
                      if (F.embed(c) * Y) ** 2 == (F.embed(c) * X) ** 3 + F.embed(3)]
                assert len(on) == 1                        # exactly one scale lands on the curve
                c = F.embed(on[0])
                assert (c * X, c * Y) == P and D((c * X, c * Y)) == D(P)   # whole point + exact D
                whole += 1
    print(f"(1) words-only tuple collides while D=D,2D,4D separates:      {collide} inputs")
    print(f"(2) adding the row-sum word separates the orbit:              {separate} inputs")
    print(f"(3) mixed-row words reconstruct z=x/y (no content scalar):    {recon} inputs")
    print(f"(4) + curve equation fixes the scale -> whole point & exact D: {whole} inputs")
    print("OK: one word per row loses the inter-row ALIGNMENT (orientation); words of row "
          "SUMS recover [x:y] up to ONE common F_7^* scale -> z=x/y with z(piP)=z^7, "
          "z(psiP)=2z; the curve equation then pins that scale (deg > 6) for the whole point "
          "and the exact Moore determinant")


if __name__ == "__main__":
    main()
