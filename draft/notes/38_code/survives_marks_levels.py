r"""Note 38: three tests on the CM-orbit trace, after the expert's framing --
what survives on the quotient, what needs a chosen representative, what persists
across torsion levels.

Curve E: y^2 = x^3 + 3 over F_7 (toy(7,3)), #E = ell = 13, k = 12, q = p^2.
S(P) = Tr_{F_p^12/F_p^4} e(P,Q) (fixed nonzero Q in G2); sigma(t) = t^{p^4}; eta a
primitive cube root of 1 in F_p.  The three Fourier modes are the Lagrange resolvents
of the trace cubic:
    A_j(t) = t + eta^{-j} sigma(t) + eta^{-2j} sigma^2(t),   j = 0,1,2   (A_0 = trace).

Q1 (quotient survival): unmarked two-input addition on the trace is IMPOSSIBLE.
    P=G, R in {G, psiG, psi^2 G} give identical trace inputs, but S(P+R) takes two
    values (the sums 2,4,10 fall in two different CM orbits).  So no A solves
    A(S(P),S(R)) = S(P+R).  Only the SUM over the orbit is well-defined (= S(P)S(R),
    the note-35 product identity).  The known-scalar recurrence S(P)->S([m]P) survives
    (note 37); binary addition needs a marking -- the relative alignment of two orbits.

Q2 (representative choice): the resolvents A_1,A_2 carry ORIENTATION, the trace cannot.
    A_j(sigma t) = eta^j A_j(t) (a cube-root phase that distinguishes the three
    representatives within an orbit) and A_j^3 in F_{p^4} (the cube forgets it).  A_1 is
    injective on mu_ell (13 values) while the trace A_0 takes 5.  So orientation is
    recoverable from the MARKED point t = e(P,Q), never from the trace alone.

Q3 (level persistence): psi = [omega] and integer [lambda] agree on G1[ell] but the
    identification is a LEVEL-13 ACCIDENT.  Discriminators: (a) same level, other line --
    on G2 psi acts by lambda^{-1} != lambda (order 3), one point separates; (b) cross
    level -- psi = [a] can hold only at primes dividing N(omega-a) = a^2+a+1; for a=3
    that is exactly 13, so psi=[3] holds ONLY at level 13 (and 3 is a primitive cube root
    of 1 only mod 13).  A second split prime off that list falsifies the identification.

Run:  python3 draft/notes/38_code/survives_marks_levels.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, TorsionNavigator                   # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)
    p, ell = E.p, E.order
    nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)
    g1 = nav.G
    g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); eta = F.embed(z3)
    psi = lambda P: None if P is None else (eta * P[0], P[1])
    scal = lambda T, P: next(t for t in range(ell) if EC.mul(t, P) == T)
    lam1 = scal(psi(g1), g1)
    Q = g2
    sig = lambda t: t ** (p ** 4)                           # Frobenius F_{p^12}/F_{p^4}
    t_of = lambda a: nav.weil(EC.mul(a % ell, g1), Q) if a % ell else F.one()
    Aj = lambda j, t: t + eta ** ((-j) % 3) * sig(t) + eta ** ((-2 * j) % 3) * sig(sig(t))
    S = lambda a: Aj(0, t_of(a))                            # trace = A_0

    # --- Q1: unmarked two-input addition on the trace is impossible -----------
    reps = (1, lam1, lam1 * lam1 % ell)                     # scalars of G, psiG, psi^2 G
    assert S(reps[0]) == S(reps[1]) == S(reps[2])           # S(R) identical across the orbit
    outs = {S((1 + r) % ell) for r in reps}                 # S(G+R), sums 2,4,10
    assert len(outs) == 2
    assert S(1) * S(1) == sum((S((1 + r) % ell) for r in reps), F.zero())   # product identity
    print(f"Q1 addition: S(G)=S(psiG)=S(psi^2G); S(G+R) takes {len(outs)} values "
          f"(sums {sorted((1 + r) % ell for r in reps)}) -> NO A with A(S(P),S(R))=S(P+R);"
          f" only the orbit SUM = S(P)S(R) is well-defined")

    # --- Q2: resolvents carry orientation; trace cannot ----------------------
    for j in (0, 1, 2):
        for a in range(1, ell):
            t = t_of(a)
            assert Aj(j, sig(t)) == eta ** (j % 3) * Aj(j, t)     # cube-root phase
            assert sig(Aj(j, t) ** 3) == Aj(j, t) ** 3           # A_j^3 in F_{p^4}
    n_tr = len({S(a) for a in range(ell)})
    n_a1 = len({Aj(1, t_of(a)) for a in range(ell)})
    assert n_tr == 5 and n_a1 == ell
    print(f"Q2 orientation: A_j(sigma t)=eta^j A_j(t), A_j^3 in F_p^4; trace A_0 -> {n_tr} values,"
          f" resolvent A_1 -> {n_a1} (injective) => orientation needs the marked point, not the trace")

    # --- Q3: psi=[omega] vs integer [lambda] -- a level-13 accident ----------
    lam2 = scal(psi(g2), g2)
    assert lam1 != lam2 and (lam1 * lam2) % ell == 1 and (lam1 + lam2) % ell == ell - 1
    norm = lam1 * lam1 + lam1 + 1                            # N(omega - lam1) = a^2+a+1
    assert norm == ell and (lam1 ** 3 - 1) % ell == 0
    E2 = Curve.toy(13, 7); nav2 = TorsionNavigator(E2); EC2, F2 = nav2.EC, nav2.EC.F
    p2, ell2 = E2.p, E2.order
    z3b = next(r for r in range(2, p2) if (r * r + r + 1) % p2 == 0)
    psi2 = lambda P: (F2.embed(z3b) * P[0], P[1])
    lam2p = next(t for t in range(ell2) if EC2.mul(t, nav2.G) == psi2(nav2.G))
    assert lam2p != lam1 and pow(lam1, 3, ell2) != 1
    print(f"Q3 level: G1 psi=[{lam1}], G2 psi=[{lam2}] (prod 1, sum -1 mod {ell}); same-level other"
          f" line separates. N(omega-{lam1})={norm}: psi=[{lam1}] holds ONLY at level {ell}.")
    print(f"   second split prime (toy(13,7), ell'={ell2}): CM eigenvalue [{lam2p}] != [{lam1}] "
          f"(3^3 mod {ell2} = {pow(3, 3, ell2)} != 1) -> off the N(omega-3) list, identification fails")

    print("OK: addition dies on the quotient; orientation lives in the resolvents (needs the "
          "point); psi=[3] is a level-13 accident, falsified on the other line and other level")


if __name__ == "__main__":
    main()
