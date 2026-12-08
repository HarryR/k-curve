# Bridge #2: the torus entropy is the regulator — the height statements' elementary shadow

> **Verified** (computed). The regulator leg of the torus↔corpus bridges (notes 21, 23).
> Ties the Pell direction's dynamical invariant to an arithmetic one, and places it
> against the height statements in `tmp/statements_only` (`LangSilvermanConjecture`,
> `HeightConjecture`).

## The identity

The Pell direction `Z_U` (note 21) is the dynamical zeta of `×U` on `Z[ζ₁₂]`,
`U = 1+ζ`. Its topological entropy is the log-Mahler-measure:
$$h(\times U) = \sum_{|\sigma(U)|>1} \log|\sigma(U)| = \log(2+\sqrt3) = \operatorname{Reg}\,\mathbb Q(\sqrt3),$$
verified exactly (`1.316958…`): the two expanding embeddings each have `|\sigma(U)| =
1.9319`, and `1.9319² = 2+√3 = ε`, the fundamental unit. And `fix_order(n) = N(1-U^n)`
grows at rate `ε`. So the toral **entropy = the regulator** = `log ε` — a clean
dynamics↔arithmetic unification (the ergodic invariant of the toral automorphism is the
arithmetic regulator of the real quadratic subfield).

## Placing it against the height corpus

`LangSilvermanConjecture` / `HeightConjecture` bound **canonical (Néron–Tate) heights of
points** on abelian varieties — a *height gap* (smallest nonzero `ĥ(P) ≥ c`), i.e. the
shortest vector of a Mordell–Weil lattice under the height embedding. Our `log ε` is the
exact analog for the rank-1 **unit** lattice: the shortest vector / covolume of
`𝓞^×` under the log (Dirichlet) embedding. Same vocabulary — "shortest arithmetic height
in a lattice" — and `ε` *is* that height gap for the unit lattice.

But the match is a **near-miss**, like bridge #1: our lattice is the rank-1 unit lattice,
whose "gap" is a single fundamental unit (elementary, `log(2+√3)`), whereas the corpus
theorems are deep lower bounds for the far richer **Mordell–Weil** point-height lattices.
No theorem imports. What is genuinely gained is the identification itself —
**entropy = regulator = `log ε`** — which pins the Pell/"other-lift" direction (notes
17, 20, 21) to a concrete arithmetic invariant: it is neither a lift (note 20) nor an
L-function (note 21), but a toral automorphism whose invariant is the regulator.

## The three bridges, net

| bridge | object | corpus statement | verdict |
|---|---|---|---|
| #1 frame tower | `Pic(R⊗R)` | `ClassGroupsAndFields` | **near-miss** — Picard trivial; a conductor fact (note 22) |
| #3 torus Frobenius | CM Hecke L `L(ψ,s)` | `Artin`/`Dedekind`/`ERH` | **genuine** — the statements are *about* it (notes 21, 23) |
| #2 torus Pell | regulator `log ε` | `LangSilverman`/`Height` | **near-miss** — elementary unit lattice vs Mordell–Weil |

Only the Frobenius/Hecke direction is a real contact point; the frame and the Pell
directions share vocabulary with the corpus but reduce to elementary invariants here.

## Reproducible example

```python
import sympy, math
from draft.torus import Torus

U = Torus().U
mags = [abs(complex(r)) for r in sympy.nroots(sympy.Matrix(U.mul_matrix()).charpoly().as_expr())]
entropy = sum(math.log(m) for m in mags if m > 1)      # topological entropy of xU
assert abs(entropy - math.log(2 + math.sqrt(3))) < 1e-9  # == regulator of Q(sqrt3)
print(f"entropy(xU) = regulator Q(sqrt3) = log(2+sqrt3) = {entropy:.6f}")
```

## Scope

Exact. The dynamics↔arithmetic identity (entropy = regulator) is clean and useful; the
corpus's height theorems do not bite (they govern Mordell–Weil point-heights, not the
rank-1 unit regulator). With notes 22 and 21/23, the three bridges are resolved: one
genuine (Hecke L), two near-misses (class group, regulator).
