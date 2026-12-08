# The CM-orbit quotient is the `y`-line, and the XTR trace is a second coordinate on it

> **Verified** (`toy(7,3)`: `E: y²=x³+3` over `F_7`, `#E=ℓ=13`, `k=12`). Follows the
> `P↦(y(P),S(P))` observation in note [35](35_decisional-orbit-fingerprint.md); unifies
> the geometric μ₆/Kummer picture (notes [15](15_point-ops-on-projection.md),
> [33](33_frame-reaches-kummer-not-squaring.md)) with the XTR trace. Runnable:
> [36_code/orbit_quotient.py](36_code/orbit_quotient.py).

## The point

The CM-orbit fingerprint of note 35 has a purely geometric shadow: on a `j=0` curve the
CM automorphism `ψ=[ω]` acts as `(x,y)↦(βx,y)` (`β` a primitive cube root of unity mod
`p`), so it **fixes `y`**. Hence the CM-orbit quotient `E/⟨ψ⟩` is the genus-0 **`y`-line
`P¹`**, and the `y`-coordinate is already a *complete, pairing-free* coordinate on it. The
XTR trace `S(P)` is a **second coordinate on the same `P¹`**, realized in `F_{p⁴}` through
one pairing. Both carry the descended `[m]`-action; both hide the scalar.

## The three CM-unit quotients

The CM units act on affine coordinates as
```
[−1] : (x,y) ↦ (x, −y)     fixes x   ⇒   E/⟨−1⟩ = x-line P¹   (Kummer)
[ω]  : (x,y) ↦ (βx, y)     fixes y   ⇒   E/⟨ω⟩  = y-line P¹   (the CM-orbit quotient)
μ₆ = ⟨−1, ω⟩  (order 6)              ⇒   E/μ₆   = u-line P¹,  u = x³ = y²−b
```
On `G₁\{0}` (prime order `ℓ=13`, 12 points) the coordinate fibers match the subgroup
orders exactly (verified): `x` gives `6` classes with fibers `2,…` (`⟨−1⟩` orbits
`{P,−P}`); `y` gives `4` classes with fibers `3,3,3,3` (`⟨ω⟩` orbits `{P,ψP,ψ²P}`); and
`u=x³=y²−b` gives `2` classes with fibers `6,6` (full μ₆ orbits). This is the geometric
home of notes 15/33: the coordinate projection "sees only the CM units" because the only
`G₁`-coordinates invariant under a CM unit are exactly these quotient coordinates —
`x` is the Kummer (`⟨−1⟩`) coordinate note 33 reached, `y` is the `⟨ω⟩` coordinate, and
`u` is the μ₆ coordinate note 15 isolated.

## `y` is a pairing-free orbit fingerprint

Two `G₁`-points share a `y` iff they share `x³=y²−b`, i.e. their `x` differ by a cube root
of unity, i.e. they lie in one CM orbit. So
```
y(P) = y(P')   ⟺   P' ∈ {P, ψP, ψ²P}        (verified: fibers 3,3,3,3)
```
— a **complete CM-orbit fingerprint computable on the curve with no pairing at all**. This
sharpens note 35's decisional reading: CM-orbit equality of two public points is already
decidable by comparing `y`-coordinates; the XTR trace is not needed to see the relation,
which is one more reason the capability introduces no new hardness.

## `S` is the second coordinate — a cubic Gaussian period

With `t=e(P,Q)` and `λ≡p⁴ mod ℓ`, `S(P)=t+t^λ+t^{λ²}=Tr_{F_{p¹²}/F_{p⁴}}(t)` is a second
coordinate on the same `P¹`, valued in `F_{p⁴}`. Writing `P=[a]g₁` and `ζ=e(g₁,Q)`, it is
the **cubic Gaussian period** of the `⟨λ⟩`-coset of `a`:
```
S([a]g₁) = Σ_{j ∈ a·⟨λ⟩} ζ^j ,      λ⟨λ⟩ = {1, p⁴, p⁸}   (verified)
```
The 4 orbit classes are the 4 cosets of the order-3 subgroup `⟨p⁴⟩={1,3,9}` in `F_ℓ^×`
(`{1,3,9}, {2,5,6}, {4,10,12}, {7,8,11}`), and `S` distinguishes them — the pairing-side
realization of the same 4-class quotient the `y`-coordinate gives on the curve.

## `[m]` descends to both coordinates

Because `[m]` commutes with `[ω]`, it descends to a self-map of `E/⟨ω⟩=P¹` in **both**
coordinates:
- **on `S`:** the XTR 3-term recurrence `s_{m+3}=s·s_{m+2}−s^q·s_{m+1}+s_m` of note 35 —
  `O(log m)` in `F_{p⁴}`;
- **on `y`:** a rational self-map of the `y`-line of degree `m²` (verified
  orbit-well-defined: `y([m]P)=y([m]ψP)`).

So there are **two Lenstra–Verheul-style compressions of the same quotient**: the XTR
trace (efficient, via the linear recurrence) and the geometric `y`-line (degree-`m²`
rational map, the `⟨ω⟩` analogue of `x`-only Montgomery arithmetic on the Kummer line).

## What stays hidden (the wall, unchanged)

Both coordinates are functions on the **orbit**, not the point: their fiber is the
3-element CM orbit, so reading the scalar `a` from `y` or from `S` is ECDLP, and the two
coordinates index the same 4 classes but crossing faithfully between the representations
is the usual obstruction — `y→S` is one pairing (easy), while `S→y` is pairing inversion
at fixed `Q` (hard). The genus-0 quotient has no group law of its own; the group structure
(and the scalar) lives upstairs on `E`, reached only by lifting past the 3:1 cover.

## Reproducible example

```python
from draft import Curve, TorsionNavigator

E = Curve.toy(7, 3); p, ell, b = E.p, E.order, E.b    # y^2=x^3+3 /F_7, #E=ell=13, k=12
nav = TorsionNavigator(E); EC, F = nav.EC, nav.EC.F
phi = lambda P: (P[0] ** p, P[1] ** p)
g1 = nav.G; Q = EC.add(phi(nav.R), EC.mul(ell - 1, nav.R))
z3 = next(r for r in range(2, p) if (r * r + r + 1) % p == 0); beta = F.embed(z3)
psi = lambda P: (beta * P[0], P[1])                   # [omega]: fixes y, scales x
scal = lambda T, P: next(t for t in range(ell) if EC.mul(t, P) == T)
lam = scal(psi(g1), g1); zeta = nav.weil(g1, Q)
S = lambda P: (lambda t: t + t**lam + t**(lam*lam % ell))(nav.weil(P, Q))
pts = {a: EC.mul(a, g1) for a in range(1, ell)}

# three CM-unit quotients: x=<-1> (Kummer), y=<w> (CM orbit), u=x^3=y^2-b (mu6)
fib = lambda c: sorted(sum(1 for a in range(1, ell) if c(pts[a]) == v)
                       for v in {c(pts[a]) for a in range(1, ell)})
assert fib(lambda P: P[0]) == [2]*6 and fib(lambda P: P[1]) == [3]*4 and fib(lambda P: P[0]**3) == [6, 6]
for a in range(1, ell):
    assert pts[a][0]**3 == pts[a][1]**2 - F.embed(b)  # u = x^3 = y^2 - b

# y is a pairing-free complete orbit fingerprint; S is the cubic Gaussian period, same P^1
for a in range(1, ell):
    coset = {(pow(lam, r, ell) * a) % ell for r in range(3)}
    assert {c for c in range(1, ell) if pts[c][1] == pts[a][1]} == coset
    assert S(pts[a]) == sum((zeta**(j % ell) for j in coset), F.zero())

# [m] descends to the y-line (commutes with [w])
for m in range(1, ell):
    for a in range(1, ell):
        assert EC.mul(m, pts[a])[1] == EC.mul(m, psi(pts[a]))[1]
print("E/<w> = y-line P^1 is the CM-orbit quotient; XTR trace S is a 2nd coordinate on it")
```
