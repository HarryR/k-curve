# The quarter-turn twist is the coupling (expert resolution of note 28)

> **Resolved** (expert + reviewer confirmed; arithmetic verified on toy `p=79`).
> Resolves [28_missing-half-expert-question.md](28_missing-half-expert-question.md).
> Touches `torus.py` (`Torus`, `Z12`, `fix_structure`), `curve.py` (`torus()`),
> `eisenstein.py` (`Eis.mul_matrix`, NEW). Corpus touchpoints:
> `tmp/statements_only` (`ArtinHolomorphy` determinant viewpoint,
> `SkolemPositivity` period-`4` recurrence, `SerreUniformityQuestion` — see
> [30](30_serre-uniformity-is-the-cm-complement.md)). Runnable:
> [29_code/quarter_turn.py](29_code/quarter_turn.py).

## The one correction that reorders everything

Note 28's prior ("A is invertible and polylog") was **wrong**. The costly crossing
is common to all three options and is the **discrete log**:

> If an encoder `Φ: points → R/δ_nR` (`R = Z[ω]`, `δ_n = 1−π^n`) respects addition,
> then for `P = [k]G` it gives `Φ(P) = k·Φ(G)`. Recovering `k mod ord(G)` from two
> known residues (in Smith coordinates) is linear-congruence solving — so the
> **forward encoder alone would be an efficient ECDLP algorithm**. On a large
> prime-order subgroup the generic lower bound is √-order (Shoup).

So no option supplies a polylog **point → explicit additive lattice coordinate**.
The *easy* directions are: `lattice → point` given an `R`-module generator `G_n`
(evaluate `a+bω ↦ [a]G_n + [b][ω]G_n` by scalar-mult + CM action, then Smith
reduce — all efficient *once residues are in hand*), and geometric
point ↔ geometric point. A Tate module, an abelian surface, and its finite group
of rational points are three different objects; the hard step is reading the
lattice label off an unlabeled geometric point.

## The corrected ranking

| Option | Point-level correspondence | Cost for geometric points |
|---|---|---|
| **B** (`π`, rank 2) | one copy of `E(F_{p^n})` after a compatible module identification (`R` is a PID → pick a generator, `≅ R/δ_nR`) | `lattice→point` efficient given a generator; `point→lattice` = ECDLP |
| **A** (`π`, rank 4) | two copies of B; the `i`-action is the quarter-turn `(P,Q)↦(−Q,P)`. Serre tensor `O_L⊗_R E ≅ E²` in basis `1,i`. A pairing is **unnecessary** for the splitting and **cannot** encode an arbitrary pair (`e_m(P,0)=1 ∀P`) | same obstruction as B, already on the first copy |
| **C, `iπ`** | rational points of a **quartic twist of `E²`** with genuinely coupled Frobenius | geometric realization exists; still no general polylog lattice extraction |
| **C, `1+ζ₁₂`** | fixed points of a real toral automorphism only | **excluded** as a finite-field Frobenius (`N=1≠q²`, Weil) |

**For the two goals:** use **B** to model a single original curve point; **C with
`iπ`** to study what the quarter-turn adds to Frobenius; **A** when the inputs
really are two independent curve points and you want the commuting `O_L`-action.

## Why `iπ` is the rich one (verified)

On `E²` the `F_p`-defined automorphism `J(P,Q) = (−Q,P)` has `J² = −1` and commutes
with Frobenius `π·I`. Twisting `E²` by the order-4 descent datum gives a surface
`A/F_p` that becomes `E²` over `F_{p⁴}`, with twisted Frobenius `Jπ` — which in the
basis `1,i` of `O_L = Z[ζ₁₂]` over `R = Z[ω]` is exactly multiplication by `iπ`.

- **Char poly** `= (X²+π²)(X²+π̄²) = X⁴ + (π²+π̄²)X² + p²`. For `p=79`:
  `X⁴ + 131X² + 6241`, `det = p² = 6241` (a genuine surface Frobenius; all four
  roots on `|X| = √p`).
- **Level-1 fixed points** solve `P = −πQ, Q = πP`, i.e. `(P, πP)` with `(1+π²)P=0`.
  Source `E[1+π²]` — in general **different** from `E(F_p) = E[1−π]`:
  `#A(F_p) = N_L(1−iπ) = N_K(1+π²) = 6373` (vs `#E² = 9409`).
- **Invertible *geometric* description:** project to `P`, or append `πP`. This is
  the efficient crossing C offers — between two geometric descriptions, not down to
  a lattice coordinate.
- **Tower.** `J² = −1` is scalar, so **even `n`** give `±π²` → two identical copies
  (square `Fix`); **odd `n`** are genuinely coupled; at `4 | n`, `J^n = 1` and the
  original two-copy description fully returns. Verified:
  `n=1 (6373,)`, `n=2 (6373,6373)`, `n=3 (130, 1869901930)`,
  `n=4 (3,3,12981801,12981801)`.

`1+ζ₁₂` fails decisively: `N(1+ζ₁₂) = 1`, but a surface Frobenius over `F_q` has
determinant `q²`; its expanding/contracting conjugates also break the Weil
absolute-value condition. It stays a valid *toral* unit (note 24's entropy/`log ε`),
not a Frobenius.

## A simpler model (reviewer): the Weil restriction

The descent-datum surface above has a cleaner avatar in the **same isogeny class**.
Let `E'/F_{p²}` be the **quadratic twist** of `E` over `F_{p²}` (whose Frobenius,
under the geometric identification with `E`, is `−π²`), and set

```
B = Res_{F_{p²}/F_p} E'.
```

Then `P_B(X) = P_{E'}(X²) = (X²+π²)(X²+π̄²)` — the `iπ` characteristic polynomial —
and, by the defining property of Weil restriction,

```
#B(F_p) = #E'(F_{p²}) = N(1 − (−π²)) = N(1 + π²) = 6373   (verified).
```

This is the honest point model: **one elliptic point over `F_{p²}` ↔ one surface
point over `F_p`**, with no pairing and no additive coordinate extraction. It is
why "one point suffices" at the base level (and odd levels below).

### The base-level point API

`Curve.quarter_turn_twist(d)` constructs `E': y² = x³ + b d³` over the
standard quadratic field. The optional `d` is a nonsquare given as two
coefficients in that field's basis. For `p=79`, `d=(4,1)` means `4+I` and
gives `b d³=77+62I`. If omitted, the library chooses a reproducible nonsquare.

The splitting field uses a generator `u` with `u²=d`, so the chosen
quadratic basis has an explicit embedding. `to_kernel` divides the point
coordinates by `u²` and `u³`, and `from_kernel` multiplies them back and
descends to the quadratic field. `to_fixed_pair` appends Frobenius to the
kernel point, and `from_fixed_pair` checks and inverts that map. The
identity corresponds to `(None, None)`.

In the Gaussian model, the same twist point also round-trips through
`gauss_frame` and `from_gauss_frame`. The runnable example checks the
geometric round trips, addition, point count, and invariant factors.
[Reproducible example](29_code/quarter_turn.py)

## The tower, organized by `n mod 4` (reviewer)

`(Jπ)^n = J^n π^n` with `J⁴ = 1`, `J² = −1`, so the fixed-point *source* — order
**and** `Z[ω]`-module structure — is periodic mod 4. Verified against
`fix_structure` for `n = 1..6`:

| `n mod 4` | fixed points | geometric source | `#` |
|---|---|---|---|
| `0` | `(P,Q)`, `FP=P, FQ=Q` | **two** points of `E(F_{p^n})` | `N(1−π^n)²` |
| `1` | `(P, F P)`, `F²P=−P` | **one** point of `ker(1+π^{2n})` | `N(1+π^{2n})` |
| `2` | `(P,Q)`, `FP=−P, FQ=−Q` | **two** points of `ker(1+π^n)` | `N(1+π^n)²` |
| `3` | `(P, −F P)`, `F²P=−P` | **one** point of `ker(1+π^{2n})` | `N(1+π^{2n})` |

(`F = π^n`.) The module structure matches too: at `n=3` the source is the single
`Z[ω]`-module `Z[ω]/(1+π⁶) = (130, 1869901930)` — one geometric point, not a pair.

**Sharpened conclusion.** At **odd** levels `C` gives an efficient, invertible
*one-point* geometric roundtrip: the inverse projects to the first component, the
forward map appends `±π^n P` — **provided the source is the twist group
`ker(1+π^{2n})`**. What these formulas do *not* do, and what A/B still cannot do in
polylog, is convert to the original `E(F_{p^n})` or to an explicit additive residue
in `O_L/(1−(iπ)^n)` — that step is the discrete log. The distinction is visible
right in the "geometric source" column: C's cheap roundtrip is between two
*geometric* descriptions, never down to a lattice label.

## Background

Deligne's ordinary abelian-variety ↔ lattice equivalence underlies B's
identification; see [Marseglia, CIRM notes](https://www.cirm-math.fr/ProgWeebly/Renc1608/marseglia.pdf)
and [Abelian varieties over finite fields and their groups of rational points](https://msp.org/ant/2025/19-3/ant-v19-n3-p.pdf).
The Weil-restriction model and its point bijection:
[Weil restrictions of elliptic curves over finite fields](https://www.i2m.univ-amu.fr/perso/yves.aubry/FFA_2021_ABHP.pdf#page=16).
The encoder-is-DLP reduction bottoms out at
[Shoup, *Lower Bounds for Discrete Logarithms*](https://www.shoup.net/papers/dlbounds1.pdf);
Honda–Tate admissibility (why `1+ζ₁₂` is not a Frobenius) in
[Poonen et al.](https://math.mit.edu/~poonen/papers/allorders.pdf).

## Reproducible example

```python
from draft import Curve
from draft.eisenstein import Eis
from draft.torus import Torus, Z12, ONE12, ZETA12, _det4

E = Curve.toy(79, 3); p, pi = E.p, E.pi
conj = lambda e: Eis(e.a - e.b, -e.b)                 # omega-bar = -1-omega

iPi = Z12(0, 0, 0, 1) * Z12.from_omega(pi.a, pi.b)    # J*pi = i*pi  (i = zeta_12^3)
pi2 = pi * pi
assert (pi2 + conj(pi) * conj(pi)).b == 0             # pi^2 + pibar^2 is rational
assert _det4(iPi.mul_matrix()) == p * p               # det = p^2: a surface Frobenius

T = Torus(iPi)
assert T.fix_order(1) == (Eis(1, 0) + pi2).norm()     # #A(F_p) = N_K(1 + pi^2)
assert T.fix_order(1) != E.order ** 2                 # genuinely coupled, not (#E)^2
# even n -> two-copy (scalar +-pi^2); odd n coupled; 4|n returns to two-copy
assert all((all(T.fix_structure(n).count(d) % 2 == 0 for d in set(T.fix_structure(n))))
           == (n % 2 == 0) for n in (1, 2, 3, 4, 8))
assert (ONE12 + ZETA12).norm() == 1                   # 1+zeta_12: not a Frobenius (N != q^2)
print("i*pi: coupled quartic-twist Frobenius of E^2; point->lattice extraction = DLP")
```
