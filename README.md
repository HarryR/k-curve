# `kcurve/` — one $j=0$ curve point, in three dlog-free encodings

A small object-oriented interface for $j=0$ CM elliptic curves
($y^2 = x^3 + b$ over $\mathbb F_p$, $p \equiv 1 \pmod 3$, $\mathrm{End}(E) = \mathbb Z[\omega]$).

The one invariant that governs everything here: **no discrete log, no scalar, no
group position anywhere.** Every representation encodes a point by its
*coordinates*, lifted into the field side $\mathbb F_p \cong \mathbb Z[\omega]/(\pi_E)$.
Conversions go through the coordinates, never through an index. The field side
(radial: norms, shells, characters) is representable; the scalar/position side
(angular: the discrete log) is deliberately excluded — that exclusion is the point.

## The point representations

Each wraps the same point and converts to the others, dlog-free.

| Representation | Encodes the point as | Native operations |
|---|---|---|
| `Coordinate` | the lift $(\xi x, \xi y)$ of the coordinates into $\mathbb Z[\omega]$ | `glv` (limb rotation $\xi(\beta x)=\omega\cdot\xi x$), `negate`, `chi(m)` |
| `Net` | the point's own elliptic net $W_k$ (algebraic $\sigma$) | `W(k)`, `point_multiple(k)`, `endomorphism(a,c)=[a+c\omega]$, `eisenstein_divide` |
| `AffineTopograph` | the lift placed in the Eisenstein **CF slope tree** (on $(\pi_E)$) | `parent`/`child`/`address`, `shell`, `fold_matrix`/`relative_to`, `frame`, `glv`, `negate` |
| `Topograph2D` | the $x$-only $\pi_E$-descent node | `parent`, `shell`, `fan`/`siblings` ($\mu_6$), `lca`/`join_path`, `to_point(y)` |
| `Frame` | the **faithful frame** one step up: canonical direction word $W$ + exact scalar $s$, $v=s\,p(W)$ | `vector`/`matrix`/`coeffs` (8 ints, $\det=s$), `parent`/`child` (prefix), $D_6$ star `tau`/`sigma1..3`/`neg`, `glv`, `negate` |

**How the edges work.** `Coordinate`, `AffineTopograph`, `Topograph2D`, and `Frame` all hold
the same Eisenstein lift $\xi$ (`Frame.vector == slope == limbs`), so they convert
**natively** — no round-trip through $\mathbb F_p$. `Topograph2D` is the **forgetful** x-only
projection (the $\pm P$ class); reach it via `.topograph2d()` and exit it via `.to_point(y)`.
`Frame` is the **faithful** structure one step up from the projective slope: it keeps the
exact scalar the slope's address drops, so $(W,s)$ is a rooted-forest coordinate (one
direction tree per scalar; prefix moves fix $s$, the $D_6$ star twists it by a unit). See
[notes/04_faithful-frame-resolution.md](notes/04_faithful-frame-resolution.md). `Net` is the one
field-mediated node (its $W_k\in\mathbb F_p$), so its edges evaluate the point via `xy()`.

Shared CM symmetries that need no scalar: `glv` ($\varphi = [\omega]$, $(x,y)\mapsto(\beta x,y)$)
and `negate` ($(x,y)\mapsto(x,-y)$).

**Navigation** (`navigation.py`). The moves between slope nodes form the Bianchi group
$\mathrm{GL}_2(\mathbb Z[\omega])$. A `Move` (`AffineTopograph.move_to(other)`) classifies by the
normalized trace $\hat t = \mathrm{tr}^2/\det$ into **elliptic** (the $D_6$ star), **parabolic**
(CF digits) and **hyperbolic** (geodesics — where the torus unit $1+\zeta$ lives), and powers by
Cayley–Hamilton in $O(\log j)$: `node.apply(move.power(j))` fast-forwards $j$ steps along a
geodesic, dlog-free. See [notes/09_navigation-group.md](notes/09_navigation-group.md).

```python
from draft import Curve
E = Curve.named("secp256k1")
P = E.generator()
P.net().xy() == P.xy() == P.topograph().xy()   # True, dlog-free
P.glv().xy()                                   # (beta x, y), same in every rep
```

## The `Curve` context

`Curve(p, b, order)` derives the canonical Frobenius $\pi_E = a + f\omega$ from the
trace ($4p = t^2 + 3f^2$). It owns the lift/eval (`lift`, `ev`, `lift_carry`), the
forward group law (`add`, `mul`, `phi`), the field zero-test (`is_field_zero`),
closed-form small endomorphisms (`tau`/`rho`/`sigma` $= [1-\omega]/[2-\omega]/[3-\omega]$),
and the power-residue characters `chi(e, m)` ($m = 2,3,6$).

## Fixed-point counting over extensions (no scan, no dlog)

Points over $\mathbb F_{p^n}$ are $\ker(1 - \pi_E^n)$, so counting is "power $\pi$,
subtract from $1$, take the norm" — all in $\mathbb Z[\omega]$ at the $\pi$ level,
cheap at any curve size, never touching a coordinate.

| Method | Returns |
|---|---|
| `Curve.order_over(n)` | $\#E(\mathbb F_{p^n}) = N(1 - \pi_E^n)$ |
| `Curve.group_structure(n)` | the abelian group as invariant factors $(d_1, d_2)$, $d_1 \mid d_2$, $d_1 d_2 = \#E$ (Lenstra/Smith; $d_1 = \gcd$ of $1-\pi^n$). Cyclic iff $d_1 = 1$. |
| `Curve.twists()` | the six sextic twists as `Twist(curve, u)`, $u \in \mu_6$ |

A `Twist` carries the Frobenius $u\pi_E$ (norm still $p$), with `order`,
`order_over(n)`, `group_structure(n)`. It is the **Frobenius-level** twist — the
arithmetic (counts, structure), not a constructed Weierstrass equation. The six
twists have $6/\gcd(n,6)$ distinct orders over $\mathbb F_{p^n}$: the $\mu_6$ twist
phase advanced by the extension degree.

`Twist.common(other, n)` gives the points fixed by **both** twists over
$\mathbb F_{p^n}$ — $\ker(1-u^n\pi^n)\cap\ker(u^n-v^n) = N(\gcd(1-u^n\pi^n,\,u^n-v^n))$
in $\mathbb Z[\omega]$ (their shared torsion; 1 for adjacent phases, 3 or 4 for
$120^\circ/180^\circ$ when the congruence holds). The twist units are the *same*
$\mu_6$ as `Topograph2D.fan()`: `twists()[k]` and `fan()[k]` share the unit
`UNITS[k]` — the Frobenius-side and point-side faces of one group action.

## The rank-4 sibling: `Torus`

`torus.py` holds the cyclotomic 4-torus $T = (\mathbb Z[\zeta_{12}] \otimes \mathbb R)/\mathbb Z[\zeta_{12}]$,
a standalone parallel of the curve that counts fixed points by the **same law**.
$\mathbb Z[\zeta_{12}] = \mathbb Z[\omega]\cdot\mathbb Z[i]$ ($12 = \mathrm{lcm}(4,6)$) is
the rank-4 home where the hexagonal ($\mu_6$) and square ($\mu_4$) symmetries sit
together inside $\mu_{12}$. The automorphism is $U = 1 + \zeta$:

```python
from draft import Torus
T = Torus()
T.fix_order(n)       # #Fix(U^n) = N(1 - U^n)      -- the SAME (1 - map^n).norm()
T.fix_structure(n)   # Smith normal form (rank 4; several factors may be nontrivial)
```

`Curve.order_over(n)` (rank 2) and `Torus.fix_order(n)` (rank 4) are the same
construction in two lattices, and `Curve.torus()` ties them: it returns the torus
with `U = π_E` (embedded via Z[ω] ⊂ Z[ζ₁₂]), whose fixed-point group is the curve's
point group *doubled* — `fix_order(n) = (#E(F_{pⁿ}))²`, the [Q(ζ₁₂):Q(ω)] = 2
norm-tower made into a graph edge.

## Realizing coordinates over F_{p^n} (the transfer made concrete)

`extension.py` pushes the counting through to actual points, but never by scanning
(the order is the theorem, not a count):

| Method | Returns | Cost |
|---|---|---|
| `Curve.over(n)` → `ExtensionCurve` | the same $y^2=x^3+b$ over $\mathbb F_{p^n}$ | — |
| `.embed(P)` | a base point's image $E(\mathbb F_p)\hookrightarrow E(\mathbb F_{p^n})$ | O(1) |
| `.point_from_x(x)` | one point from an abscissa (one Tonelli sqrt) | O(log q) |
| `.rational_torsion_x_count(m)` | how many of $E[m]$'s abscissae are $\mathbb F_{p^n}$-rational, via $\gcd(\psi_m, X^{p^n}-X)$ in $\mathbb F_p[X]$ | scalable |
| `.torsion(m)` | the actual $E[m]$ points as coordinates (roots of $\psi_m$ over $\mathbb F_q$) | scalable in log q (bounded by $m$, $n$) |
| `division_polynomial(curve, m)` | the $\mathbb F_p$ polynomial $\psi_m$ whose roots are $E[m]$ abscissae | scalable |

This closes the loop: `group_structure(n)` predicts *which* torsion is rational (full
$E[m]$ iff $m \mid d_1(n)$); `rational_torsion_x_count` confirms it in $\mathbb F_p[X]$;
`torsion(m)` realizes the coordinates. All of it is poly-time in $\log q$ and runs at
cryptographic $p$ (SEA-style), bounded by the torsion index $m$ and extension degree
$n$, not by $q$ — no scan anywhere.

## Closed-form order (sextic character)

`j0_order(p, b)` gives $\#E(\mathbb F_p)$ for $y^2=x^3+b$ directly, via the
Ireland–Rosen sextic-residue formula $\#E = p+1+\mathrm{Tr}(\bar\chi\,\pi)$ with
$\chi=(4b/\pi)_6$ and $\pi$ primary (`eisenstein_prime(p)`). One modular sqrt + one
modexp — full cryptographic size. `Curve.j0(p, b)` builds a curve with it;
`Curve.toy(p, b)` keeps the $O(p)$ brute count as an independent cross-check. This
is what makes `Twist.weierstrass()` resolve all six twists to concrete $b'$ curves
at scale.

## The `Family` layer

`Family` is the generative layer above a single `Curve`: the polynomial
parameterization $p(z), t(z), r(z)$ of a pairing/CM family and its
$\mathbb Z[\omega][z]$ Frobenius factorization. Predefined: `BN254`, `BLS12_381`
(with `embedding_degree`, `pi_poly`, canonical `SEEDS`). See `family.py` for
references (BN SAC 2005, BLS SCN 2002, IACR ePrint 2026/2831 for the tower side).

## Running the self-test

```
python3 -m draft.demo
```

Exercises round-trips, every-rep-to-every-rep conversions, the CM symmetries, the
$\mathbb Z[\omega]$-endomorphism action, the norm rings / $\mu_6$ fan / base-$\pi$
carry, the extension counting + twists, and the torus table — with **no scalar and
no dlog anywhere**.

## Notes

Mathematical supporting documentation for these modules lives in
[`notes/`](notes/) — currently the proof and write-up behind the canonical
Eisenstein CF (`eis_canon.py` / `AffineTopograph`).
