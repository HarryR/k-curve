# The common kernel, and why the antilinear crossing is not canonical

> **Bounded** (reviewer-corrected; verified on the `k=2` navigator `toy(13,7)`).
> Unifies the navigation `G₁/G₂` (notes [26](26_tate-pairing-navigation.md)–[27](27_symplectic-navigator.md))
> and the torus "missing half" (notes [28](28_missing-half-expert-question.md)–[31](31_isize-verdict-nothing-new.md))
> as one object. Touches `symplectic.py`, `extension.py` (`weil_pairing`),
> `eisenstein.py`. Runnable: [32_code/antilinear.py](32_code/antilinear.py).

## The common kernel

Both threads study one object: `E[ℓ]` as a **rank-1 `O_K`-module split along the
two primes over a split `ℓ`**. For a `j=0` CM curve, `ℓ = (π−1)(π̄−1)` in `O_K=Z[ω]`
and

```
E[ℓ] = O_K/(ℓ) = O_K/(π−1) ⊕ O_K/(π̄−1) = G₁ ⊕ G₂,
```

- `G₁ = O_K/(π−1) = E(F_p)` — our points, Frobenius eigenvalue `1`;
- `G₂ = O_K/(π̄−1)` — the "missing half," Frobenius eigenvalue `p`;
- complex conjugation `ω↔ω̄` swaps the primes `𝔩↔𝔩̄`, hence `G₁↔G₂`.

(Verified: `(π−1)(π̄−1)=ℓ`, `conj(π−1)=π̄−1`, eigenvalues `1` and `p`.) This is the
same `G₁/G₂` as the symplectic navigator, the same two copies as `Fix(π)=E×E`
(note 28, now via the `O_K` prime-splitting), and the same Cartan eigenspaces
(note 30). Everything dlog-free is **`O_K`-linear** — it stays *within* a prime
component (the Cartan, the CM action, the frame). The one orthogonal direction is
complex conjugation `c`, and its Weil-pairing adjoint (Rosati) realization is
verified:

```
e([ω]P, Q) = e(P, [ω̄]Q) = e(P, [ω²]Q)     (and ≠ e(P, [ω]Q): not linear).
```

So `c` is simultaneously the missing half (`G₂ = c(G₁)`), the pairing's adjoint, and
the `𝔩↔𝔩̄` crossing.

## Why `c` is not canonical (reviewer correction)

The tempting next step — "`c` is *the* canonical crossing, so realizing it is the
discrete log" — is **wrong**, in two ways.

**1. Antilinearity does not single out `c`.** At a split `ℓ` the two lines carry
*conjugate* characters of `O_K`, so **every** additive map `f: G₁→G₂` is antilinear,
`f(αP)=ᾱ f(P)` — there are `ℓ−1` nonzero ones. Thus `Hom_{O_K-linear}(G₁,G₂)=0`
rules out a nonzero *linear* crossing, but the antilinear maps form a torsor under
`(O/𝔩)^×`; antilinearity allows *any* nonzero value of `f(g₁)`. A marked CM lattice
or other **normalization** must select one — `End(E)=O_K` and the two eigenspaces
alone do not. (Verified: `[ω]` acts as `2` on `G₁` and `4` on `G₂`, `2≡4² mod 7`, so
all `6` nonzero maps are antilinear.) Note too that `End(E)=O_K` is *self*-isogenies;
an isogeny to another curve requires specifying the CM action on its target.

**2. Realizing `c` on points is not known to be ECDLP-equivalent.** Three distinct
tasks, only the middle one classically reducible:

| task | status |
|---|---|
| produce `c(g₁)` for one fixed public `g₁` | once identified, `g₂` is a public parameter; gives **no** procedure for arbitrary `P` |
| given `g₁,g₂,P=[a]g₁`, compute `c(P)` | an **ECDLP oracle suffices** (recover `a`, return `[a]g₂`) — exponent transfer |
| given an oracle for `c`, recover `a` | oracle returns `[a]g₂`; pairing gives `e(g₁,g₂)^a`; neither output is the integer `a`, and **no efficient reduction is known** on these curves |

So `c → ECDLP` is unproved; only `ECDLP → evaluate c (given a matched generator
pair)` holds.

**3. A cheap `c` would still change the decisional landscape.** An efficient nonzero
crossing gives a **DDH test inside `G₁`** (verified): for `A=[a]g₁, B=[b]g₁,
C=[d]g₁`,

```
e(A, c(B)) = e(C, c(g₁))   ⟺   ab ≡ d (mod ℓ).
```

So a cheap crossing would alter the available decisional assumptions even without an
ECDLP algorithm. Pairing theory treats an efficient inter-group homomorphism as a
*separate* property for exactly this reason
([Galbraith–Paterson–Smart](https://eprint.iacr.org/2006/165.pdf)).

## Defensible boundary (for the notes)

> **CM proves that no endomorphism of `E` realizes the crossing** (`Hom_{O_K}=0`
> between the conjugate lines). For a *separately normalized* conjugation, **no
> efficient general point evaluator is known** on BN254/BLS12-381. Its evaluation
> **reduces to ECDLP given a matched generator pair**; **ECDLP-equivalence is
> unproved**. If the task is specifically to *discover* the matched generator, the
> normalization must say what distinguishes the correct `g₂` from its other `ℓ−2`
> nonzero alternatives before a complexity claim has definite meaning.

This supersedes the earlier "`c`'s antilinearity is the single irreducible
obstruction = the dlog" phrasing: the antilinearity is real and the crossing is
genuinely outside the `O_K`-linear toolkit, but it is neither canonical nor proven
ECDLP-equivalent. The one firm, unifying statement is structural: **navigation and
the torus "missing half" are the mod-`ℓ` and lattice shadows of a single rank-1
`O_K`-module whose conjugate prime is reachable only off the `O_K`-linear subalgebra.**

## Cross-line verification and the search tree

Fix a matched generator pair $(G,H)\in G_1\times G_2$ with
$z=e(G,H)$ of prime order $\ell$. For $P=[a]G$ and $Q=[b]H$,

$$
e(P,H)=z^a,\qquad e(G,Q)=z^b.
$$

Equality verifies $a=b$. Equality of sextic orbit labels
verifies $b\in\mu_6 a$. This detects a cross-line relation
between supplied points. It also verifies a proposed point on
one line against a given point on the other. The matching
depends on the chosen anchors.

On either prime-order line, pairing against a nonzero point of
the opposite line gives an injective character. Probes on the
same opposite line only power the first character. In the
target subgroup, raising to an exponent coprime to $\ell$
permutes the values, and raising to a multiple of $\ell$
collapses them all. These operations supply no hierarchy of
smaller kernels. A supplied sextic label identifies an orbit
of at most six possible source points, but mapping the
target representatives back to source points still needs a
reverse map across the pairing.

A CF prefix tree has a short address for a known point.
To navigate it from a cross-line observation, a branch must
give a predicate on the available observation that tells
whether the unknown source point can lie below that branch.
The equality and orbit tests above apply to individual
candidates and do not construct such a predicate.

There is a restriction on a direct frequency implementation
of such a predicate. Let $C\subset\mathbb Z/\ell$ be a
nonempty candidate branch. If the exact membership indicator
of $C$ uses $s$ additive Fourier characters, then
$s|C|\ge\ell$. Indeed, the circulant matrix of its translates
has rank $s$. Each row is supported on $|C|$ columns, and the
supports of any row basis must cover all $\ell$ columns. The
argument works over a field supporting the pairing roots of
unity. As a candidate branch shrinks, exact membership can
require more Fourier modes. This bounds that particular
representation of the branch test.

## Reproducible example

```python
from draft import Curve, TorsionNavigator
from draft.eisenstein import Eis

E = Curve.toy(13, 7); p, pi, ell = E.p, E.pi, E.order
assert (pi - Eis(1, 0)) * (pi - Eis(1, 0)).conj() == Eis(ell, 0)   # ell = (pi-1)(pibar-1)

nav = TorsionNavigator(E); EC, G, R = nav.EC, nav.G, nav.R
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); C3 = EC.F.embed(z3)
psi = lambda P: (C3 * P[0], P[1])                                  # [omega]
phi = lambda P: (P[0] ** p, P[1] ** p)                            # Frobenius
g1, g2 = G, EC.add(phi(R), EC.mul(ell - 1, R))                    # G1, G2 eigenvectors
e = nav.weil

# Rosati adjoint of [omega] is conjugation (antilinear), not linear:
assert e(psi(g1), g2) == e(g1, psi(psi(g2))) != e(g1, psi(g2))
# every additive G1->G2 is antilinear (ell-1 of them): c needs a normalization
scal = lambda Q, P: next(t for t in range(ell) if EC.mul(t, P) == Q)
assert scal(psi(g1), g1) != scal(psi(g2), g2)                     # no O_K-linear map
# a nonzero crossing c(g1)=g2 gives a DDH test in G1:
assert (e(EC.mul(2, g1), EC.mul(3, g2)) == e(EC.mul(6, g1), g2)) == (2 * 3 % ell == 6)
print("common kernel verified; antilinear crossing is non-canonical, not proven ECDLP-equiv")
```
