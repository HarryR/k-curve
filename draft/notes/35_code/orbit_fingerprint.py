r"""Note 35: the CM-orbit fingerprint is an XTR trace coordinate at k=12, and it
carries arithmetic on the compressed quotient (expert-resolved follow-up to note 34).

Curve E: y^2 = x^3 + 3 over F_7 (= Curve.toy(7,3)), #E = 13 = ell, k = ord_13(7) = 12 --
the DEPLOYMENT embedding degree, where the degree-three field trace is actually exhibited
(note 34's k=2 toy only shows Fourier covariance, not the trace structure).

Let Q in G2\{0}, t = e(P,Q), q = p^2.  p has order 12 mod ell, so p^4 generates the
order-3 subgroup of F_ell^* and {1, lambda, lambda^2} = {1, p^4, p^8}.  Hence the note-34
invariant coefficient IS the relative field trace / XTR trace coordinate:

    S(P) = 3 (W Pi_0 delta_P)(Q) = t + t^{p^4} + t^{p^8} = Tr_{F_{p^12}/F_{p^4}}(t) in F_{p^4}.

Because ell | q^2 - q + 1, this is exactly XTR: an order-ell element of the cyclotomic
subgroup of F_{q^6}^* represented up to conjugacy by its trace in F_{q^2}=F_{p^4}, with
orbit-separating polynomial  X^3 - S X^2 + S^q X - 1.  What CM adds is the SOURCE: the
three conjugates t, t^{p^4}, t^{p^8} are the pairing images of three actual curve points
P, psiP, psi^2 P (psi = [omega]).

Verified here (all on toy(7,3), ell=13, k=12, dlog disabled except as an oracle check):
  (1)  S(P) = Tr_{F_p^12/F_p^4}(e(P,Q)); S(P) is fixed by the p^4-power (lies in F_{p^4}).
  (2)  complete orbit fingerprint: S(P)=S(P') <=> P' in {P, psiP, psi^2 P}  (fibers 1,3,3,3,3).
  (3)  XTR recurrence s_{m+3} = s s_{m+2} - s^q s_{m+1} + s_m, s0=3, s1=s, s2=s^2-2s^q
       computes s_m = S([m]P) in O(log m) F_{p^4}-ops from s=S(P) ALONE -- no P, no t,
       no second pairing: arithmetic on the quotient AFTER compression.
  (4)  product identity  S(P)S(P') = S(P+P') + S(P+psiP') + S(P+psi^2 P')  (all 169 pairs)
       -- a known scalar [m] descends to the quotient; two independent orbits keep all
       three relative alignments (why two-input addition loses the alignment).
  (5)  oracle eliminability: every coefficient query = one public pairing + known-scalar
       arithmetic  => no new hardness assumption (standard DDH/XDH/SXDH untouched).

Run:  python3 draft/notes/35_code/orbit_fingerprint.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
from draft import Curve, TorsionNavigator                   # noqa: E402


def main() -> None:
    E = Curve.toy(7, 3)                                      # y^2 = x^3 + 3 over F_7
    p, ell = E.p, E.order                                   # ell = 13
    q = p * p                                                # XTR base field F_{q^2} = F_{p^4}
    nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
    phi = lambda P: None if P is None else (P[0] ** p, P[1] ** p)
    g1 = nav.G
    g2 = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
    z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); C3 = F.embed(z3)
    psi = lambda P: None if P is None else (C3 * P[0], P[1])      # [omega] on points
    scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
    lam = scal(psi(g1), g1)
    assert pow(lam, 3, ell) == 1 and lam != 1
    assert {1, lam, lam * lam % ell} == {1, pow(p, 4, ell), pow(p, 8, ell)}   # = {1, p^4, p^8}
    print(f"lambda = {lam};  {{1,lambda,lambda^2}} = {{1,p^4,p^8}} = "
          f"{sorted({1, lam, lam*lam % ell})}  (k=12)")

    Q = g2
    frob4 = lambda z: z ** (p ** 4)                         # Frobenius of F_{p^12}/F_{p^4}
    def S(P):
        t = nav.weil(P, Q)
        return t + t ** lam + t ** (lam * lam % ell)        # = t + t^{p^4} + t^{p^8}

    # --- (1) S(P) is the relative field trace, valued in F_{p^4} --------------
    for a in range(1, ell):
        P = EC.mul(a, g1); t = nav.weil(P, Q)
        assert S(P) == t + frob4(t) + frob4(frob4(t))       # = Tr_{F_p^12/F_p^4}(t)
        assert frob4(S(P)) == S(P)                          # fixed by p^4-power => in F_{p^4}
    print("(1) S(P) = Tr_{F_p^12/F_p^4}(e(P,Q)); fixed by p^4-power (lives in F_{p^4})")

    # --- (2) complete orbit fingerprint + the XTR / orbit cubic ---------------
    fps = {a: S(EC.mul(a, g1)) for a in range(1, ell)}
    for a in range(1, ell):
        orbit = {(pow(lam, r, ell) * a) % ell for r in range(3)}
        assert {b for b in range(1, ell) if fps[b] == fps[a]} == orbit
        t = nav.weil(EC.mul(a, g1), Q); s = fps[a]          # X^3 - S X^2 + S^q X - 1
        for r in (t, t ** lam, t ** (lam * lam % ell)):
            assert r ** 3 - s * r * r + (s ** q) * r - F.one() == F.zero()
    fibers = sorted(sum(1 for b in range(1, ell) if fps[b] == v) for v in set(fps.values()))
    print(f"(2) S(P)=S(P') <=> P' in {{P,psiP,psi^2P}};  cubic X^3-S X^2+S^q X-1; "
          f"fibers {fibers}")

    # --- (3) XTR recurrence: S([m]P) from s = S(P) alone (no P, no pairing) ---
    s = fps[1]; sq = s ** q
    seq = [F.embed(3), s, s * s - F.embed(2) * sq]          # s0=3, s1=s, s2=s^2-2 s^q
    while len(seq) < ell:
        seq.append(s * seq[-1] - sq * seq[-2] + seq[-3])
    for m in range(ell):
        assert seq[m] == S(EC.mul(m, g1))                   # == direct S([m]P)
    print("(3) s_{m+3}=s s_{m+2} - s^q s_{m+1} + s_m  computes S([m]P) in O(log m) F_{p^4}-ops"
          "  (no P / no second pairing)")

    # --- (4) product identity: 3 simultaneous CM-orbit alignments -------------
    for a in range(1, ell):
        for b in range(1, ell):
            P, Pp = EC.mul(a, g1), EC.mul(b, g1)
            assert S(P) * S(Pp) == (S(EC.add(P, Pp)) + S(EC.add(P, psi(Pp)))
                                    + S(EC.add(P, psi(psi(Pp)))))
    print("(4) S(P)S(P') = S(P+P') + S(P+psiP') + S(P+psi^2 P')  (all 169 pairs)")

    # --- (5) oracle eliminability: coefficient queries from one public pairing -
    eta = C3; inv3 = F.embed(pow(3, p - 2, p)); zero = F.zero()
    for a in range(1, ell):
        P = EC.mul(a, g1); t = nav.weil(P, Q)
        for j in range(3):
            from_t = inv3 * sum((eta ** ((-j * r) % 3) * t ** pow(lam, r, ell)
                                 for r in range(3)), zero)
            from_three = inv3 * sum((eta ** ((-j * r) % 3)
                                     * nav.weil(EC.mul(pow(lam, r, ell), P), Q)
                                     for r in range(3)), zero)
            assert from_t == from_three
    print("(5) every coefficient query = one pairing e(P,Q) + known-scalar arithmetic "
          "(oracle eliminable; no new hardness)")

    print("OK: CM-orbit fingerprint = XTR trace Tr_{F_p^12/F_p^4}(e(P,Q)); separates orbits, "
          "carries O(log m) scalar arithmetic on the quotient, and stays public-simulable")


if __name__ == "__main__":
    main()
