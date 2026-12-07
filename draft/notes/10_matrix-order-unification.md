# The common order M_2(Z[omega]): torus as centraliser, and K + tau generate it

> **Resolved (expert; integral claims verified).** The one object behind the navigation
> operations. Ties together `navigation.py` (`Move`/`GL_2`), `frame.py`, `torus.py`
> (`Z[zeta_12]`), and the `D_6` star. Continues
> [09_navigation-group.md](09_navigation-group.md) and
> [06_torus-subfield-decomposition.md](06_torus-subfield-decomposition.md).

## The order

All the `R`-linear operations on the navigable frame `R^2` (`R = Z[omega]`) live in one
matrix order:
$$M_2(R)=\operatorname{End}_R(R^2),$$
`GL_2(R)` its units (the moves), `R` its centre (the CM scalars), `det` its reduced norm
(the content), `D_6` a finite subgroup.

**The torus is a centraliser.** Identify `R^2` with `S = R[i] = Z[zeta_12]` by
`(u,v) -> u + i v`; then the quarter-turn `K` is multiplication by `i`, and
$$C_{M_2(R)}(K)=\Big\{\begin{pmatrix}a&-b\\ b&a\end{pmatrix}:a,b\in R\Big\}=R[K]\cong\mathbb Z[\zeta_{12}].$$
So `Z[zeta_12]` is exactly the **centraliser of `K`**, and its units are the `GL_2(R)`
elements commuting with `K`. With `i=zeta^3`, `omega=zeta^4` (so `zeta=-i\,omega`), the toral
unit is `U = 1 + zeta = I - omega K`, `det U = 1 + omega^2 = -omega` (verified) -- the
hyperbolic toral unit sitting explicitly in `GL_2(R)`.

## The relation we were missing: K + tau = E_22

The star rotation `tau = [[0,1],[-1,1]]` and the quarter-turn `K = [[0,-1],[1,0]]` satisfy
(verified):
$$K+\tau=\begin{pmatrix}0&0\\0&1\end{pmatrix}=E_{22},\quad E_{11}=I-E_{22},\quad E_{21}=KE_{11},\quad E_{12}=-KE_{22},$$
so the matrix units are reached, and
$$\boxed{\;R[K,\tau]=M_2(R),\qquad R[K]=C_{M_2(R)}(K)\cong\mathbb Z[\zeta_{12}].\;}$$
**The star and the quarter-turn generate the whole endomorphism order** (as an `R`-algebra:
sums, `R`-scalars, products) -- with `Z[zeta_12]` the commutative subring. The star also
supplies the integral projection `E_22` *directly*: coefficient conjugation is
`J = I - 2E_{22}`, so recovering `E_22` from `J` needs a `1/2`, but `K + tau` gives it with no
denominator. (Caveat: this is *algebra* generation; it does **not** say products of the two
finite-order moves generate `GL_2(R)`.)

## The split cyclic-algebra presentation (det = N(z) - N(w))

Over `F = Q(omega)`, `L = F(i)`, with `sigma` fixing `F` and sending `i -> -i` -- this is
**`sigma_7`** (fixes `Q(omega)`), not complex conjugation. Every `F`-linear endomorphism of `L`
is uniquely
$$M(x)=z\,x+w\,\sigma(x),\qquad z,w\in L,\qquad \det{}_F M=N_{L/F}(z)-N_{L/F}(w),$$
the split presentation `M_2(F)=L\oplus LJ`, `J^2=1`, `Jz=\sigma(z)J`, with composition
`(z,w)(z',w')=(zz'+w\sigma(w'),\ zw'+w\sigma(z'))`. The first summand commutes with `K`, the
second anticommutes. Two cautions:

- `N_{L/F}(a+ib)=a^2+b^2` (`a,b in F`). Writing `|z|^2` risks swapping `sigma_7` for
  `sigma_11` (ordinary conjugation), which gives the *different* (real Pell) norm.
- **Integrally** `M in M_2(R)  <=>  z+w in S  and  z-w in S` (i.e. `M(1), M(i) in S`), so
  `z, w` may each carry a denominator `2` (e.g. `E_11 = (1/2, 1/2)`). With those conditions the
  decomposition holds for *every* word, and the `w = 0` units are exactly the toral units `S^x`.

## The two reductions are componentwise (barrier is at the cusp level)

By CRT (`pi - (pi-1) = 1`):
$$M_2\big(R/(\pi(\pi-1))\big)\cong M_2(R/\pi)\times M_2(R/(\pi-1)),$$
and products, trace, `det`, and `K` all reduce componentwise -- so every pair of residue
**matrices** has a common lift in `M_2(R)`, unique mod `pi(pi-1)`. The two moduli are therefore
*not* independent inputs at the operation level; what they do **not** do is select directions:
"moduli specify congruences, cusps specify directions in `P^1`." The barrier lives at the
cusp/direction level, not the matrix level. (A `GL_2(R)` lift needs both determinants to be
reductions of one global `mu_6` unit; and semilinear conjugation sends mod `I` to mod `\bar I`,
internal only when `I = \bar I`.)

## Corrections to the posing

- Coefficient conjugation is **semilinear** (`C(rv)=\bar r\,C(v)`); include it as
  `GL_2(R) \rtimes <C>`, not inside `GL_2(R)`.
- `tau` and the central scalar `(-omega)I` are **distinct** matrices over `R` (`tau e_1 = -e_2`);
  the "`x(-omega)` on a coordinate plane" reading does not identify them.
- The split norm uses `sigma_7` and `N_{L/F}=a^2+b^2`, not `|.|`.

## Upshot

`M_2(Z[omega])` is the common order; the `D_6` star, the CM `R`-action, the content/`det`, and
the torus `Z[zeta_12]` are its facets -- the torus being the centraliser `R[K]`, the content the
reduced norm, the star+quarter-turn its integral generators (`K+tau=E_22`), and composition read
off the split pair `(z,w)` with `det = N_{L/F}(z)-N_{L/F}(w)`. Navigation (non-commutative,
`GL_2(R)`) and the torus (commutative, `R[K]`) are the two faces of one order.
