"""Note 32: the common kernel and the antilinear boundary (reviewer-corrected).

E[ell] is a rank-1 O_K-module splitting along the two primes over a split ell:
    ell = (pi-1)(pibar-1),   E[ell] = G1 (+) G2,   G1=O_K/(pi-1), G2=O_K/(pibar-1).
Everything dlog-free is O_K-LINEAR (stays within a prime = the Cartan). The one
orthogonal direction is complex conjugation c: the Weil-pairing adjoint (Rosati)
of the CM action [omega] is [c(omega)]=[omega-bar]  (verified: e([w]P,Q)=e(P,[w^2]Q)).

BUT (reviewer): antilinearity does NOT single out c. At a split ell every additive
map f:G1->G2 is antilinear, and there are ell-1 nonzero ones -- Hom_{O_K-linear}=0,
but the antilinear maps form a torsor under (O/l)^*. A NORMALIZATION is needed to
pick c; End(E)=O_K and the two eigenspaces alone do not. And an efficient nonzero c
gives a DDH test inside G1:  e([a]g1, c([b]g1)) = e([d]g1, c(g1))  iff  ab=d mod ell.

Run:  python3 notes/32_code/antilinear.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, TorsionNavigator                   # noqa: E402
from draft.eisenstein import Eis                            # noqa: E402
from draft.extension import FqPoint                         # noqa: E402


def check_matched_anchors(nav: TorsionNavigator, g1: FqPoint, g2: FqPoint) -> None:
    ell = nav.ell
    lam = nav.curve.glv_lambda()
    # Compare the lines through their anchors. Exponents only supply the
    # expected labels in this toy check.
    left = [nav.weil(nav.EC.mul(a, g1), g2) for a in range(ell)]
    right = [nav.weil(g1, nav.EC.mul(b, g2)) for b in range(ell)]
    units = {sign * pow(lam, j, ell) % ell for sign in (1, -1) for j in range(3)}
    assert len(units) == 6 and len(set(left)) == len(set(right)) == ell
    for a, value in enumerate(left):
        orbit = {value**unit for unit in units}
        indices = {a * unit % ell for unit in units}
        assert orbit == {left[i] for i in indices}
        for b, candidate in enumerate(right):
            assert (value == candidate) == (a == b)
            assert (candidate in orbit) == (b in indices)
    print(f"  paired anchors: exact and sextic-orbit tests agree on all cross-line pairs of order {ell}")


def main() -> None:
    E = Curve.toy(13, 7)
    p, pi, ell = E.p, E.pi, E.order
    one = Eis(1, 0)
    print(f"toy(13,7): p={p}, pi={pi}, #E=ell={ell}")

    # --- split kernel: ell = (pi-1)(pibar-1), conj swaps the primes --------
    d = pi - one
    assert d * d.conj() == Eis(ell, 0) and d.conj() == (pi.conj() - one)
    assert d.norm() == ell and d.conj().norm() == ell
    print(f"  ell = (pi-1)(pibar-1); conj(pi-1)={d.conj()} swaps 𝔩<->𝔩-bar")

    nav = TorsionNavigator(E)
    EC, G, R = nav.EC, nav.G, nav.R
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0)
    C3 = EC.F.embed(z3)
    psi = lambda P: None if P is None else (C3 * P[0], P[1])      # [omega]
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)  # Frobenius
    e = nav.weil

    g1 = G                                                       # G1 eigenvector (phi=1)
    g2 = EC.add(phi(R), EC.mul(ell - 1, R))                      # (phi-1)R: pure G2 (phi=p)
    assert phi(g1) == g1 and phi(g2) == EC.mul(p % ell, g2)

    # --- Rosati = conjugation: e([w]P,Q) = e(P,[w-bar]Q) = e(P,[w^2]Q) -----
    for P, Q in [(g1, g2), (g2, g1), (nav.point(2, 3), nav.point(1, 5))]:
        assert e(psi(P), Q) == e(P, psi(psi(Q)))                 # conjugate (antilinear)
    assert e(psi(g1), g2) != e(g1, psi(g2))                     # opposite-line witness
    print("  Rosati adjoint of [omega] is [omega-bar]: e([w]P,Q)=e(P,[w^2]Q)  (verified)")

    # --- [omega] acts as DISTINCT scalars; every additive map is antilinear -
    scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
    t1, t2 = scal(psi(g1), g1), scal(psi(g2), g2)
    assert t1 != t2                                              # no nonzero O_K-linear map
    assert t1 == (t2 * t2) % ell                                # f(wP)=w-bar f(P) forced
    antilin = []
    for s in range(1, ell):                                     # the ell-1 nonzero maps
        f = lambda P, s=s: EC.mul((s * scal(P, g1)) % ell, g2)
        antilin.append(f(psi(g1)) == psi(psi(f(g1))))
    assert all(antilin) and len(antilin) == ell - 1
    print(f"  [omega]: scalar {t1} on G1 vs {t2} on G2 (t1=t2^2); "
          f"all {ell-1} nonzero maps antilinear -> c needs a normalization")

    check_matched_anchors(nav, g1, g2)
    other = TorsionNavigator(Curve.toy(7, 3))
    dual = other.EC.add(other.EC.frobenius(other.R), other.EC.mul(-1, other.R))
    assert dual is not None and other.EC.frobenius(dual) == other.EC.mul(other.curve.p, dual)
    check_matched_anchors(other, other.G, dual)

    # --- a nonzero crossing c (c(g1)=g2) yields a DDH test inside G1 --------
    for a, b, dd in [(2, 3, 6), (2, 3, 5), (4, 5, 6)]:
        A, B, C = EC.mul(a, g1), EC.mul(b, g1), EC.mul(dd, g1)
        test = e(A, EC.mul(b, g2)) == e(C, g2)                   # c([b]g1)=[b]g2 (b integer)
        assert test == (a * b % ell == dd % ell)
    print("  nonzero c => DDH test in G1: e([a]g1,c([b]g1))=e([d]g1,c(g1)) iff ab=d")

    print("OK: common kernel verified; crossing c is antilinear but NOT canonical, "
          "and realizing it reduces to ECDLP only given a matched generator pair")


if __name__ == "__main__":
    main()
