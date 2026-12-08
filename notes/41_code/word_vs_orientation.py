"""Note 41: does the CF WORD carry point-level information within a line, and can it
detect ORIENTATION? Expert-resolved follow-up to note 40. Run:
python3 draft/notes/41_code/word_vs_orientation.py

Setup = notes 39/40: E: y^2=x^3+3 over F_7, psi(x,y)=(2x,y); levels ell=13, 19.

Frame.line_frame(curve, ell, r) has inputs (ell, pi-r) independent of P, so its WORD is
constant on the whole line. To probe point-level information the integral pair fed to the
fold must depend on P. A basis-INDEPENDENT point-dependent construction (the expert's):
for P=(x,y) on the r-eigenline with minimal field F_{7^d}, d=ord_ell(r), take the field
norms N(x),N(y) in F_7 (from the MINIMAL field -- a larger ambient field raises both to an
extra power and erases distinctions), Eisenstein-lift each, and Frame.from_vector the pair.

Two results:
  (A) point-level info: counts of distinct words / contents / (word,scalar) pairs per line.
      On the rational level-13 line (d=1, = the ordinary base-field frame) the WORD adds
      information beyond the content (4 contents -> 12 distinct pairs). On every extension
      line the word is no finer than the content.
  (B) orientation obstruction: the norm pair is a FROBENIUS-INVARIANT statistic, so it is
      capped at the number of Frobenius orbits on the line. On a line where psi=[lambda_r]
      with lambda_r=r^b, we have psi=pi^b, hence f(psi P)=f(P) for ANY Frobenius-invariant
      f -- it cannot distinguish P, psi P, psi^2 P. The norm pair already attains the cap
      (orbit counts 12,1,2,2 = distinct (W,s)). Only the rational line (r=1, Frobenius
      trivial) escapes, and there orientation is detectable. => the right object is a
      Frobenius-EQUIVARIANT frame (like x: x(pi P)=x(P)^7, or the resolvents), which does
      NOT identify conjugates. Collapsing to Frobenius invariants before the fold discards
      the orientation.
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


def run(base, ell, degree, eigs):
    ec = ExtensionCurve(base, degree); F = ec.F
    lines = [generator(ec, ell, r, s) for r, s in (eigs, eigs[::-1])]
    print(f"--- level {ell} (ambient degree {degree}) ---")
    for idx, r in enumerate(eigs):
        G, d = lines[idx], order_mod(r, ell)
        norm = lambda z: z ** ((P7 ** d - 1) // (P7 - 1))   # N_{F_{7^d}/F_7}, minimal field
        to_f7 = lambda v: next(k for k in range(P7) if v == F.embed(k))
        words, conts, pairs, orbits = set(), set(), set(), set()
        for a in range(1, ell):
            P = ec.mul(a, G)
            fr = Frame.from_vector(base, base.lift(to_f7(norm(P[0]))),
                                   base.lift(to_f7(norm(P[1]))))
            w = tuple(fr.word) if fr.word is not None else None
            words.add(w); conts.add(fr.s); pairs.add((w, fr.s))
            orbits.add(frozenset((a * pow(r, i, ell)) % ell for i in range(d)))
        # the norm pair (a Frobenius-invariant) attains the orbit-count cap:
        assert len(pairs) == len(orbits)
        print(f" r={r:2d} d={d:2d}: points {ell-1:2d}  words {len(words):2d}  contents "
              f"{len(conts):2d}  (W,s) {len(pairs):2d}  = Frobenius-orbits {len(orbits):2d}"
              + ("   <- rational line: WORD adds info beyond content" if d == 1 else ""))


def obstruction(eigs_by_level):
    print("--- why orientation fails: psi = pi^b on a line => Frobenius-invariant f is blind ---")
    for ell, eigs in eigs_by_level:
        for r in eigs:
            lam = (r + 2) % ell                             # pi = omega - 2
            b = next((bb for bb in range(1, order_mod(r, ell) + 1)
                      if pow(r, bb, ell) == lam), None)
            if b is None:
                print(f" ell={ell} r={r}: lambda_r={lam}, Frobenius trivial (r=1) -> orientation "
                      f"DETECTABLE on the rational line")
            else:
                print(f" ell={ell} r={r}: lambda_r={lam}=r^{b} => psi=pi^{b}; f(psiP)=f(P) for any "
                      f"Frobenius-invariant f -> orientation BLIND")


def main() -> None:
    random.seed(41)
    base = Curve.toy(7, 3)
    run(base, 13, 12, (1, 7))
    run(base, 19, 9, (5, 9))
    obstruction([(13, (1, 7)), (19, (5, 9))])
    print("OK: the CF word adds point-level info where Frobenius is non-transitive, but any "
          "Frobenius-INVARIANT statistic is capped at the orbit count and cannot see "
          "orientation; a Frobenius-EQUIVARIANT frame is required")


if __name__ == "__main__":
    main()
