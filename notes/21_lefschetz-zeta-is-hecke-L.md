# The torus Lefschetz zeta: Frobenius = CM Hecke L; Pell = toral zeta

> **Verified** (toy `p=79`, `#E=97`). Supports `torus.py` (`fix_order`, the unit `U`),
> `curve.py` (`pi`). Settles bridge #3 to the `tmp/statements_only` Lean corpus: the
> Lefschetz zeta of note 08 is, in the Frobenius direction, a **CM Hecke L-function** —
> so `ArtinHolomorphy` / `DedekindConjecture` / `ExtendedRiemannHypothesis` govern it.

## Two directions of `Z_α = exp(Σ_{n≥1} N(1−αⁿ) tⁿ / n)`

**`α = π` (the Frobenius `π ∈ Z[ω]`, `|π|²=p`).** Then `N(π^n−1) = #E(F_{p^n})`, and
$$Z_\pi(t) = \frac{(1-\pi t)(1-\bar\pi t)}{(1-t)(1-pt)},\qquad \text{numerator } 1 - a_p t + p t^2,\ \ a_p = \operatorname{Tr}\pi = p+1-\#E,$$
which is **the curve's Weil zeta**. Its reciprocal zeros are `π, π̄` on the circle
`|z| = √p` (Weil numbers). By Deuring, for a CM curve the Euler factor `(1−πt)(1−π̄t)`
*is* the local factor of the **Hecke L-function** of a Grössencharacter `ψ` of `Q(ω)`,
factoring as `ψ · ψ̄`. So in this direction the torus zeta is a genuine number-field
L-function: the `Artin`/`Dedekind`/`ERH` statements apply verbatim (point-count error
terms and equidistribution up the `F_{p^n}` tower).

**`α = U = 1+ζ₁₂` (the Pell unit).** `N(U) = 1`: a unit. The eigenvalues of `×U` on
`Z[ζ₁₂]` have absolute values `{0.518, 1.932}` — **off** the `√p` circle, product `1` —
and `fix_order(n) = N(1−U^n)` grows like `ε^n` with `ε = 1.932² = 2+√3` (the Pell unit).
`Z_U` is therefore the dynamical zeta of a **hyperbolic toral automorphism**, with
topological entropy `log ε` = the regulator. It is **not** a number-field L-function —
its zeros are units, there is no `√p` Weil circle, and ERH-type statements do not apply.

## The dividing line

This is note 08's "Weil vs unit realization condition" made concrete, and it draws the
boundary for the Lean corpus:

| direction | object | invariant | corpus |
|---|---|---|---|
| `α = π` (Frobenius) | curve Weil zeta = **CM Hecke L** | zeros on `|z|=√p` | `Artin`, `Dedekind`, `ERH` |
| `α = U` (Pell unit) | **toral** dynamical zeta | entropy `log ε`, `ε=2+√3` (regulator) | ergodic theory, not an L-function |

So the corpus's analytic L-function machinery governs the **Frobenius/Hecke** side of the
torus — which lives over the tower `E(F_{p^n})`. The **Pell** side (the "other lift"
direction of notes 17/20) is dynamics/regulator, reaffirming that it is not arithmetic of
an L-function. Both halves of the torus are now placed: one in the Lean corpus's
territory, one squarely outside it.

## Reproducible example

```python
import sympy
from draft import Curve
from draft.eisenstein import Eis
from draft.torus import Torus

E = Curve.toy(79, 3)
pi, p, nE = E.pi, E.p, E.order
A = 2 * pi.a - pi.b                                   # Tr(pi) = a_p
assert A == p + 1 - nE and pi.norm() == p and (pi - Eis(1)).norm() == nE

def powe(z, n):
    r = Eis(1)
    for _ in range(n):
        r = r * z
    return r

# s_n = N(pi^n - 1) = #E(F_{p^n}) matches the Weil closed form p^n + 1 - Tr(pi^n)
s = [(powe(pi, n) - Eis(1)).norm() for n in range(1, 7)]
T = [2, A]
for n in range(2, 7):
    T.append(A * T[-1] - p * T[-2])
assert s == [p**n + 1 - T[n] for n in range(1, 7)]

# reciprocal zeros of the numerator x^2 - A x + p are pi, pibar with |.|^2 = p (Weil)
x = sympy.symbols('x')
assert all(abs(abs(complex(r))**2 - p) < 1e-6 for r in sympy.nroots(x**2 - A*x + p))

# Pell U = 1+zeta: a unit, eigenvalues off the sqrt(p) circle, growth rate eps = 2+sqrt3
U = Torus().U
assert U.norm() == 1
mags = sorted(abs(complex(r)) for r in sympy.nroots(sympy.Matrix(U.mul_matrix()).charpoly().as_expr()))
assert abs(mags[-1]**2 - (2 + 3**0.5)) < 1e-6          # dominant |eig|^2 = eps = 2+sqrt3
print("Z_pi = CM Hecke L (zeros on |z|=sqrt p); Z_U = toral zeta, entropy log(2+sqrt3)")
```

## Scope

Toy-verified; the identities are exact (Weil/Deuring for `Z_π`; the unit/entropy
computation for `Z_U`). The upshot for `tmp/statements_only`: the Frobenius/Hecke
direction of the torus is genuinely in the corpus's L-function world (so `ERH` etc.
would, e.g., give effective equidistribution of the `F_{p^n}` point counts / the Hecke
character), while the Pell direction is ergodic-dynamical and governed by the regulator,
not by any of those statements.
