# Serre uniformity is the CM complement of this project

> **Placement** (corpus bridge #4; witness verified on toy `p=79`). Bridges
> `tmp/statements_only/SerreUniformityQuestion.lean` to the mod-`ℓ` Galois-image
> thread (notes [15](15_point-ops-on-projection.md)–[19](19_torus-crossing-arrow.md),
> [26](26_tate-pairing-navigation.md)–[29](29_quarter-turn-twist-is-the-coupling.md)).
> Runnable: [30_code/cm_cartan.py](30_code/cm_cartan.py).

## The contact

`SerreUniformityQuestion.lean` is, in substance, the statement that an elliptic
curve `E/F` (number field) that is **`WithoutComplexMultiplication`** (lines 25–27)
has eventually **`Full`** mod-`p` Galois image — all of `GL₂(Z/p)`, containing
`SL₂` via `ContainsSpecialLinear` — for `p` past an explicit bound
(`LargeImageAbove`, `StrongUniformity`, `SerreUniformity`, lines 29–109). The Lean
encoder `e : (Fin 2 → ZMod p) →+ Points` with Galois acting by matrices
(`arithmeticAction`, lines 21–35) is exactly a symplectic basis of `E[p]` — the
object `TorsionNavigator` carries (note 27).

**Every one of those statements is gated on `WithoutComplexMultiplication`.** This
project's curves are `j=0` **with** CM by `Z[ω]` — precisely the hypothesis the
theorems set aside. So the file is the *generic pole*, and the project is the
systematic study of the measure-zero CM locus it excludes. On that locus the
conclusion inverts, and the inversion *is* this project's recurring mechanism:

> **CM ⇒ image is not `Full`; it lies in a Cartan** (abelian). `E[ℓ] ≅ O_K/ℓ`
> as an `O_K`-module and Galois acts through `(O_K/ℓ)^×` (Deuring/Serre, classical).
> (Over `F_p` the image is just `⟨Frobenius⟩`, cyclic — contained in the Cartan, not
> equal to it; equality would need a separate argument. We only use containment.)

The witness (verified, `ℓ = 5,7,11,13,97`): for every `ℓ`,
`|image| ≤ |(O_K/ℓ)^×| ≪ |GL₂(F_ℓ)| = (ℓ²−1)(ℓ²−ℓ)` —

| `ℓ` | class in `Z[ω]` | Frobenius on `E[ℓ]` | `|Cartan|` vs `|GL₂|` |
|---|---|---|---|
| `7` | split (`ℓ≡1 mod 3`) | `diag(6,5)`, `prod=2=p`, `sum=4=tr` | `36 ≪ 2016` |
| `13` | split | `diag(2,7)` | `144 ≪ 26208` |
| `5, 11` | inert (`ℓ≡2 mod 3`) | irreducible mod `ℓ` (acts in `F_{ℓ²}^×`) | `ℓ²−1 ≪ |GL₂|` |
| `97 = #E` | split | `diag(1,79)` — the `1` is the rational torsion `E(F_p)` | `9216 ≪ 8.76e7` |

The CM scalar `[ω]` and Frobenius `[π]` commute: Frobenius lies in the
**centralizer of `[ω]` = the Cartan**. That abelian image is the structural reason
for the project's null results:

- **notes 15–19** — the point↔scalar projection carries only `μ₆`: the Cartan is
  the image of the CM units, `μ₆ = (O_K)^×_{tors}`;
- **note 19** — the pairing deposits the scalar as a `μ_ℓ` exponent, constant under
  every efficiently-computable character except the order-`ℓ` one: an abelian image
  makes every such character a class function on it;
- **note 22** — the index-2 `[O_max^× : O^×] = 2` is the Cartan-vs-normalizer index
  appearing in the conductor;
- **notes 28–29** — the quarter-turn `J` (`J²=−1`) and coupled Frobenius `iπ` live
  on `E[ℓ]²`, a *different module* from the rank-2 Cartan `C` (which acts on `E[ℓ]`);
  on `E[ℓ]²`, `J` **commutes** with the diagonal copy of `C` (swapping coordinates
  commutes with applying the same operator to each). See the end-note — the earlier
  `iπ ∈ N(C)\C` reading conflated the two modules and is withdrawn.

## Caveat (reviewer): it is an exclusion, not an encoder

Two cautions keep this a *placement*, not a tool:

1. The Lean statement quantifies **existentially** over the basis `e`. Even with the
   CM hypothesis changed, an existential choice of torsion basis gives **no
   algorithm** for recovering the coordinates of an input point — so it offers
   nothing toward the geometric-point → lattice-coordinate step (the discrete log)
   left open for options A/B in [29](29_quarter-turn-twist-is-the-coupling.md).
2. The hypothesis is stated as "the complex period lattice has only integer scalar
   endomorphisms." The `j=0` curve has the **extra scalar `ω`**, so it fails the
   hypothesis directly — it is on the excluded side by construction.

## Why this is worth recording

Bridges #1–#3 (notes 22, 24, 21/23/25) are an analytic contact (CM Hecke `L` / ERH
/ Artin / Dedekind) and two near-misses (class group, regulator). This is a
**different axis** — the `ℓ`-adic Galois-image side — and a *clean dichotomy*
rather than a near-miss: `WithoutComplexMultiplication` is the exact dividing line,
and the project is the study of its `False` branch. The abelian image is why the
projection carries only `μ₆` and why pairing characters are class functions on it
(notes 15–19). It does **not**, by itself, prove a complexity bound — see the
end-note; Cartan membership is a structural fact, not a hardness argument.

> **End-note (reviewer corrections).** Two claims above were tightened:
>
> 1. **`iπ` is not a normalizer element of the rank-2 Cartan `C`.** `C` acts on
>    `E[ℓ]`; `Jπ = iπ` acts on `E[ℓ]²`, and there `J` *commutes* with the diagonal
>    copy of `C`. The withdrawn bullet conflated the two modules.
> 2. **"No efficient crossing past `μ₆` / discrete log is the unique exit" overreached.**
>    The project's own pairing `P ↦ e(P,Q)` already crosses efficiently into `μ_ℓ` —
>    it returns an *element*, not its exponent. Cartan membership proves neither a
>    complexity lower bound nor that the dlog is the only exit. The defensible scope
>    statement is:
>
>    > With explicit points, known endomorphisms, and standard subgroup
>    > representations, we can evaluate the specified actions, test Frobenius
>    > eigenspace membership, and verify pairing relations in time polynomial in the
>    > input length. A general encoder returning the additive scalar of an arbitrary
>    > `P = [a]G` solves ECDLP. Pairing can return a character value encoding `a`;
>    > recovering its *exponent* is a discrete log in the target group.
>
> The at-size consequences (which odd level supplies `G₂`, and the "nothing new to
> build" verdict) are in [31](31_isize-verdict-nothing-new.md).

## Reproducible example

```python
from draft import Curve

E = Curve.toy(79, 3); p, pi = E.p, E.pi
legendre = lambda a, q: pow(a % q, (q - 1) // 2, q)      # 1 iff QR (q odd prime, a!=0)

for ell in (5, 7, 11, 13, 97):
    split = legendre(-3, ell) == 1                        # ell splits in Q(omega)
    cartan = (ell - 1) ** 2 if split else ell * ell - 1   # |(O_K/ell)^*|
    gl2 = (ell * ell - 1) * (ell * ell - ell)
    assert cartan < gl2                                   # image <= Cartan, never Full
    if split:                                             # Frobenius diagonalises
        eigs = [(pi.a + pi.b * r) % ell for r in range(ell) if (r * r + r + 1) % ell == 0]
        assert len(eigs) == 2
        assert (eigs[0] * eigs[1]) % ell == p % ell       # det = p
        assert (eigs[0] + eigs[1]) % ell == pi.trace() % ell   # trace = tr(pi)
print("CM => mod-ell image is an abelian Cartan << GL_2: the Serre-uniformity excluded case")
```
