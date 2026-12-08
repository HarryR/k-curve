# The ℓ-adic mode digits (a cross-family invariant) and the vanishing classifier

> **Verified** (advisor-supplied; `ℓ=13,19`, and the note-39 recovery; no curve/pairing;
> [57_code/mode_arithmetic.py](57_code/mode_arithmetic.py)). Follows the note
> [56](56_mode-dynamics-under-m.md) thread: the one live additive strand (`ℓ`-adic Gauss
> periods over the index field `F_ℓ`). Settles strand 1 as a point oracle (**closed**) and
> opens it as an arithmetic classification (**the vanishing-mode / exceptional-prime
> computation**). Relates to notes [35](35_decisional-orbit-fingerprint.md),
> [39](39_same-curve-resolvent-phases.md).

## A cross-family invariant on the ℓ-adic side

At the prime `ϖ=ζ_ℓ−1` above `ℓ` (residue field `F_ℓ`), write
`B_j(a)=Σ_{r=0}^2 η^{−jr} ζ_ℓ^{a h^r}` (`h=p^{k/3} mod ℓ`, `η` the lift with `η≡h`). The
**valuation** of each nontrivial mode is constant across all `a≠0`; the **leading
residue** remembers `a`, `a²`, or `a³`:

```
B_1(a)/ϖ ≡ 3a,    B_2(a)/ϖ² ≡ (3/2)a²,    (B_0(a)−3)/ϖ³ ≡ (1/2)a³   (mod ϖ).
```

(The proof is an elementary period version of Stickelberger: expand `ζ_ℓ^b=(1+ϖ)^b`; the
weight `η^{−jr}` selects the coefficient of degree `≡ j (mod 3)` in `a`, so the first
surviving powers are `1,2,3`. The lower `ℓ`-divisible coefficients don't interfere since
`v_ϖ(ℓ)=ℓ−1`.) Verified for all `a` at `ℓ=13,19`.

The **trace's** first nonconstant digit `a³` is a **complete CM-orbit label**: since
`ker(a↦a³)=⟨h⟩`, `a³=b³ ⟺ b∈{a,ha,h²a}` — the CM orbit. This is the same equivalence as
note 35's XTR fingerprint, obtained by a different mechanism (there: the cubic whose roots
are the conjugates; here: the leading ramified digit of the period). Two fingerprints,
same orbits, different inputs.

## Why it is not a new point oracle (strand 1 closed)

These statements live at a place above **`ℓ`**. The implemented pairing supplies the
mode's reduction at a **different** place, above **`p`** (`A_j∈F_{p^k}`). A residue at `p`
does **not** carry the `ϖ`-adic (ramified-at-`ℓ`) leading digit, and nothing in
Gross–Koblitz/Stickelberger supplies the change of place. An efficient routine returning
that first digit from a marked `t=ζ^a` would return `a/3` — the discrete log. So the
cross-family invariant is real but confined to the `ℓ`-adic side: **no new point oracle.**
(It also confirms note 56: `B_1(a)≠0` in char 0, valuation exactly 1.)

## What stays open: vanishing modes as reduction-prime divisibility

Note 39 observed `A_1` **vanishing** at some non-identity inputs at level 19 in
characteristic 7. The congruence above proves the characteristic-zero `B_1(a)` is nonzero
(valuation 1), so that zero records **divisibility at the reduction prime 7** — it cannot
come from the valuation above 19. This is a genuine, family-level arithmetic question, and
it has a clean classifier.

For fixed `ℓ, h, η, j`, form the **period polynomial** `F_j(X)=Σ_r η^{−jr} X^{h^r mod ℓ}`.
Since `A_j(ζ^a)=F_j(ζ^a)`, mode `j` vanishes exactly on the common roots of `F_j` and
`Φ_ℓ`: over a good reduction prime `p` (`p≠ℓ,3`),

```
deg gcd( F̄_j(X), Φ_ℓ(X) )  over F_p   =   3 · (# CM orbits on which mode j vanishes),
```

and the exceptional primes are the prime divisors of `Res(Φ_ℓ, F_j) ∈ Z[η]`. **Recovery
of note 39** (verified, no curve/pairing): at `ℓ=19`, `j=1`, the *only* exceptional
reduction prime below 400 is **`p=7`**, with gcd-degree **3** — exactly one vanishing CM
orbit, reproducing note 39's char-7 `A_1` zero from the polynomial gcd alone. Every other
`p` with `3∣ord_ℓ(p)` gives gcd `1` (generic: no vanishing).

## Verdict (advisor call)

- **Strand 1 as a point oracle: closed.** The `ℓ`-adic leading digit is a complete orbit
  label (and `a`, `a²` labels for the nontrivial modes), but it is the *wrong place* —
  the pairing gives the `p`-reduction, and recovering the `ℓ`-adic digit is the dlog.
- **Strand 1 as arithmetic classification: open and computable (toy `ℓ`).** The
  vanishing-mode / exceptional-prime computation `gcd(F̄_j,Φ_ℓ)` / `Res(Φ_ℓ,F_j)` is a
  genuine family-level fact (a degree-`(ℓ−1)` polynomial calculation, **no** polylog
  claim) that *explains in advance* which primes and how many orbits show mode zeros —
  which direct per-point evaluation cannot. Nothing shipped to `draft/` (it is
  classification, not a point operator).

This closes the additive line opened after note 56: the cross-family invariant exists, is
exactly the CM-orbit label (not an index handle), and the only computation it newly
enables is the reduction-prime classification of vanishing modes.

## Reproducible code

[57_code/mode_arithmetic.py](57_code/mode_arithmetic.py) — the leading-digit congruences
and `a³` orbit label (`ℓ=13,19`), and the vanishing classifier recovering note 39's
level-19 / char-7 `A_1` pattern (`exceptional_primes(19,1,400)==[(7,3)]`).
