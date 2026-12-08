# Exercising the draft/ transfers: the same CM-unit boundary, lift-intrinsic

> **Verified** (per-curve; harness `experiments/projection_ops.py` with the small
> endomorphisms in `RELATIONS` and the `--net` elliptic-net channels). Closes the
> point↔scalar sweep (notes 15–17) over the *existing* `draft/` representations.

Rather than invent new lifts, run the projection/coupling machinery through the
transfers `draft/` already implements — the small Eisenstein endomorphisms and the
elliptic net — to see whether any carries structure the plain coordinate lift does not.

## Small Eisenstein endomorphisms `τ=[1−ω], ρ=[2−ω], σ=[3−ω]`

Real curve endomorphisms (`curve.py`), dlog-free, acting on `E(F_p)=Z[ω]/(π−1)` as
multiplication by `n−λ`. They are **non-units** (`N(n−ω)=n²+n+1 = 3, 7, 13`). Result:

| coupling | `τ`, `ρ`, `σ` |
|---|---|
| `proj→proj` | **none** (non-unit → scrambles the projection) |
| `proj→k` | **none** |
| `k→k` | **couples** (`×(n−λ)` is multiplicative → characters shift) |

So the full endomorphism ring `Z[ω]` acts multiplicatively on the **scalar's**
characters, but only its **unit** part `μ₆` reaches the projection — the non-unit endos
(the primes `3, 7, 13`) are projection-invisible, exactly like the non-unit multipliers
of note 17.

## The elliptic-net encoding

The point's net values `W₂..W₅` (`draft/net.py`) projected `scalar_ev(lift(W_k))` and
destructured — a structurally different dlog-free transfer. Result:

- under the CM units (`neg`, `φ`) the net channels transform predictably (unit-equivariant,
  like the coordinate channels);
- **`proj→k` is null for every relation** even with the net channels in the corpus
  (≈1000–1800 features). The net is coordinate-derived through the *same* `lift`, so it
  carries the same obstruction.

## Conclusion

The projection↔scalar decoupling is **invariant across every `draft/` transfer** tried —
coordinate lift, elliptic net, the endomorphism ring — and across every map shape
(group ops, 1- and 2-input field-maps, powmod, inversion). It is a property of the
**lift itself**: `ξ = minimal-norm representative mod π` is a ring hom only on
`Z[ω]* = μ₆` (finite), so *no* representation reached through it can carry more than the
CM-unit (automorphism) action. The scalar power-map control couples throughout, so these
are true negatives. Moving past `μ₆` would require a lift carrying a *non-torsion* unit —
but [20_equivariant-lift-theorem.md](20_equivariant-lift-theorem.md) proves **no such
faithful lift exists** (an `H`-equivariant section exists iff `H → F_p^×` is injective,
so only finite torsion units qualify). The Pell unit is dynamics, not a lift. So this
boundary is not merely empirical — it is the maximal admissible group, full stop.

## Reproducible example

```python
from draft import Curve, Eis, Net
E = Curve.j0(65539, 11)                        # #E = 65287 prime
ell, lam = E.order, E.glv_lambda()
gx = next(x for x in range(1, E.p)
          if pow((x**3 + E.b) % E.p, (E.p - 1)//2, E.p) == 1)
import sympy
G = (gx, sympy.ntheory.residue_ntheory.sqrt_mod((gx**3 + E.b) % E.p, E.p))

# small endos act as x(n - lambda) on the scalar, and are NON-units in Z[omega]
for fn, n in ((E.tau, 1), (E.rho, 2), (E.sigma, 3)):
    mul = (n - lam) % ell
    assert all(fn(E.mul(k, G)) == E.mul(mul * k % ell, G) for k in range(1, 60))
    assert Eis(n, -1).norm() == n*n + n + 1 > 1

# compare net-derived multiples with the independent curve group law
for a in range(1, 60):
    P = E.mul(a, G)
    net = Net.from_xy(E, P)
    for k in range(2, 6):
        assert net.point_multiple(k) == E.mul(k, P)
print("small endomorphisms and net-derived multiples agree with the curve group law")
```
