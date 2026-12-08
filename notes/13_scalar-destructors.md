# Destructuring the scalar field: the many decompositions of F_ell

> **Built** (toy + mid-size curves). Supports `draft/scalar/` (`ScalarField`,
> `destructors`). Continues [12_shared-reference-frame.md](12_shared-reference-frame.md):
> a point and a scalar both land in the one shared frame, and the scalar side is
> where the decompositions live.

## Why the scalar side

`F_ell = Z/#E` (with `ell = #E` prime) carries **two group laws at once** -- additive
`Z/ell` and multiplicative `F_ell^*` of order `ell-1` -- plus their interaction on
`P^1(F_ell)` (the anharmonic / Moebius structure). A point's coordinate lifts have
only the one field; the scalar field has this whole stack, so the *same* element admits
many independent destructurings. Because every destructor takes a single element of
`Z/ell`, it applies identically to a scalar `k` and to a point's labels `(s_x, s_y)` --
one representation for both sides, no per-coordinate topograph.

## The set (grouped by the structure each one uses)

| group | destructor | what it extracts |
|---|---|---|
| additive / CM-lattice | `glv_digits` | short GLV pair `(k1,k2)`, `x = k1 + k2*lambda` |
| | `cf_address` | Stern-Brocot / Euclid CF partial quotients of `x/ell` |
| multiplicative (`F_ell^*`) | `characters` | power-residue `chi_m` for `m \| ell-1` (sector labels) |
| | `tower_digits` | Pohlig-Hellman CRT digits of `dlog_g(x)` across `ell-1 = prod q^e`, + order |
| two laws meet (`P^1`) | `involutions` | the `S_3` orbit `{x,1-x,1/x,...}` + its `j`-invariant label |
| | `psl2_cycle` | orbit length (period) + regime of `x` under a fixed `PSL2(F_ell)` move |

**`blind_ops` places the skeleton.** Every dlog-blind point op is affine `q = a*p + r`
with `a` in `<lambda>*{+-1}`, so the additive group (`glv_digits`, `cf_address`, and the
`<lambda>` part of the multiplicative structure) is exactly what blind ops move within.
The multiplicative and Moebius destructors (`characters`, `tower_digits`, `involutions`,
`psl2_cycle`) reach **past** that affine skeleton -- the richer feature/target families
for the coupling explorer.

## The `S_3` involution orbits and CM `j=0`

`involutions` walks the anharmonic group `<1-t, 1/t>` on `P^1(F_ell)`. A generic orbit
has six values; the three degenerate orbits are exactly the `j`-special fibres, and the
smallest of them is the Eisenstein / CM pair:

| orbit | `j = 256 (t^2-t+1)^3 / (t^2 (t-1)^2)` |
|---|---|
| `{0, 1, inf}` | `inf` (the group-law breakpoints) |
| `{-1, 1/2, 2}` | `1728` |
| roots of `t^2 - t + 1` | `0` -- the CM point |

So the `j=0` locus of the whole project reappears as the smallest `S_3` orbit on the
scalar line (the fixed points of `-omega` acting as a Moebius map; cf. note 09).

## Reproducible example

```python
from draft import Curve, ScalarField, destructure
from draft.scalar import tower_digits, involutions, characters
from draft.scalar.field import _crt

E = Curve.toy(79, 3)                         # #E = 97 prime, lambda exists
F = ScalarField.from_curve(E)
g, ell = F.generator, F.ell

# Pohlig-Hellman dlog round-trips, and the CRT tower digits reconstruct it
assert all(pow(g, F.log(x), ell) == x for x in range(1, ell))
for x in (2, 7, 42, ell - 1):
    tw = tower_digits(F, x)
    assert _crt(list(tw.digits.values()), list(tw.digits.keys())) == tw.log % (ell - 1)
    assert pow(x, tw.order, ell) == 1                       # multiplicative order

# power-residue characters are multiplicative: chi_m(ab) = chi_m(a)+chi_m(b) mod m
for m in F.factors:
    assert characters(F, (3 * 7) % ell)[m] == (characters(F, 3)[m] + characters(F, 7)[m]) % m

# the j-invariant is constant on each S_3 orbit, and the CM pair gives j = 0
rt = next(t for t in range(ell) if (t * t - t + 1) % ell == 0)
assert involutions(F, rt).j == 0

# ONE destructor set, applied identically to a scalar and to a point's labels
P = E.all_points()[0]
sx, sy = E.scalar_ev(E.lift(P[0])), E.scalar_ev(E.lift(P[1]))
row_scalar = destructure(F, 7)
row_point  = (destructure(F, sx), destructure(F, sy))
assert set(row_scalar) == set(row_point[0]) == set(row_point[1])   # same feature schema
print("scalar and point labels share one destructor schema:", sorted(row_scalar))
```

## Scope

`ell = #E` must be **prime** (so `F_ell` is a field and Pohlig-Hellman applies); the
scalar side also needs `lambda = glv_lambda` (`gcd(pi.b, #E) = 1`). `tower_digits`
is cheap when `ell-1` is smooth; the Moebius / character / CF destructors are all
`O(polylog ell)` regardless. These are the uniform scalar-field feature families that
replace building a topograph per coordinate in the coupling explorer
(`experiments/coupling_gbt.py`).
