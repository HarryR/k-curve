# A line and a parabola fix a marked placement

[Toolkit](../draft/conic_frame.py) · [Checks](188_code/rigidity.py) ·
[Tangent normalization](144_tangent-map.md) · [Paired jets](168_jet-lowering.md) ·
[Two registers](186_witt-gl2.md)

The two angles in note 186 came from supplied registers. Here the
measurements come directly from a signed affine point. We work in the
coordinate field of the given model, with the coordinate origin $(0,0)$
distinct from the elliptic identity $O$. The construction is algebraic.
It makes no choice of torus radii or Euclidean nearest site.

## Two independent constraints

On $y^2=x^3+b$ take $p>3$ and prime group order $N>3$. A finite
rational point cannot have $y=0$ (order two) or $x=0$ (a horizontal
flex of order three). For $P=(x,y)$ draw the line and parabola

$$y=ℓx,\qquad y=κx^2,\qquad ℓ=y/x,\quad κ=y/x^2.$$

The parabola coefficient is the earlier tangent reading divided by
$-2$. The two curves meet at the origin and exactly one nonzero point,

$$x=ℓ/κ,\qquad y=ℓ^2/κ.$$

Their slopes there are $ℓ$ and $2ℓ$, so the intersection is transverse.
Equivalently the exponents of $(x,y)$ in the two readings form the
unimodular matrix with rows $(-1,1)$ and $(-2,1)$. That determinant
of one explains why no square or cube root and no branch search is
needed. The curve equation adds the consistency condition
$ℓ^4κ-ℓ^3=bκ^3$.

## A scale convention with a change-of-mark law

Let $r=ℓκ=y^2/x^3=1+b/x^3$. This value is constant on the six CM
orientations. The other reading $κ$ changes sign under negation and
scales by $β$ under $(x,y)↦(βx,y)$. The line slope scales by
$β^{-1}$. Under a change of Weierstrass model
$(x,y)↦(u^2x,u^3y)$, $ℓ$ scales by $u$ and $κ$ by $u^{-1}$.
Their product is unchanged.

Fix a finite mark $G$. In $W_2(\mathbb F_p)=ℤ/p^2ℤ$, use
$T(a)=a^p\bmod p^2$. For finite points define

$$Z_G(P)=T(κ_P/κ_G)\left(1+p(r_P-r_G)\right)\pmod{p^2}.$$

Reserve 0 for $O$. The first factor is the tangent normalization of
note 144. The second factor uses a principal unit to store the relative
sixfold invariant. Both are computed from the affine coordinates.
This second digit is deliberately encoded. It is neither a measured
tangent history nor a higher digit inferred from the first digit.

* $Z_G(G)=1$ and simultaneous model scaling leaves $Z_G(P)$ fixed.
* $Z_G(-P)=-Z_G(P)$ and $Z_G(φP)=T(β)Z_G(P)$.
* For any finite mark $H$, $Z_G(P)=Z_G(H) Z_H(P)$ since principal
  units multiply by adding their coefficients modulo $p$.

The last identity makes changes of reference exact at this depth.
It is a change-of-mark law. In particular it says nothing about the
sum of two elliptic points. The scale of the second reading still
requires a convention. Multiplying all $r_P-r_G$ by the same nonzero
field constant preserves these three properties. We use coefficient
one, so the second reading is the unscaled difference of slope products.

For a unit $z$ set $a=z\bmod p$, $κ=κ_G a$ and

$$r=r_G+\frac{(z/T(a)\bmod p^2)-1}{p}\pmod p.$$

The division by $p$ is exact. Recover $ℓ=r/κ$, intersect and verify on
the curve. Thus each valid code has exactly one inverse. The computation
uses a fixed number of inversions and modular powering with $O(\log p)$
multiplications. It fits the source formal kernel at jet level two.
The modulus for the code is $p^2$ and the raw jet model uses $p^3$.

## How much depth?

The counts below exclude infinity. The final column counts distinct
two-digit codes. The preceding columns count distinct field readings.

| Field | Order | Line | Parabola | Both |
|---|---|---|---|---|
| 13 | 7 | 6 | 6 | 6 |
| 7 | 13 | 6 | 6 | 12 |
| 79 | 97 | 48 | 54 | 96 |
| 97 | 79 | 66 | 54 | 78 |

Two field digits suffice on the entire stated family. If $N>p$ then
one field element cannot label every point injectively. When $N≤p$
this counting argument gives no obstruction. These claims concern
one field element per layer, without extra flags.

For $G=(50,5)$ on the 97-point group over $\mathbb F_{79}$:

| Point | $ℓ$ | $κ$ | $Z_G\bmod79$ | $Z_G\bmod6241$ |
|---|---|---|---|---|
| $(78,9)$ | 70 | 9 | 76 | 708 |
| $(28,25)$ | 15 | 9 | 76 | 5685 |

Both labels give the same companion point $(86,56)$ when applied to
the order-79 mark $(1,43)$. The second digit separates the placements
in the enlarged coordinate space. The bare companion loses it.

An alternative test simply evaluates $Y/X^2$ on the torsion lift.
On $y^2=x^3+3$ over $\mathbb F_{691}$, order 643, the points
$(118,640)$ and $(217,90)$ both give 157501 modulo $691^2$ on the
default lifted model. At $691^3$ they give 60797588 and 8274678.
This rules out a universal two-digit guarantee for that particular
single-parabola method.

## What rigidity remains missing?

The affine coordinates now choose a reproducible point on a marked
two-digit chart. On this chart $Z_G(2G)=708$ for the example above,
whereas $2Z_G(G)=2$. The chart does not linearize translation by $G$.
One can transport the group law by decoding, adding and re-encoding.
An additive embedding into the ordinary ring $ℤ/p^hℤ$ is impossible
for $N≠p$ by coprime orders. Likewise, lowering to a bare companion
point cannot provide an additive bijection. No scalar index or
particular visit to the common torus was recovered.

Run `python3 -Werror -m notes.188_code.rigidity`. The experiment checks
all input points and all possible two-digit codes on the small pairs,
including rejection outside the image. It tests selected inputs on
both sides of four named k1 pairs, CM actions, model scaling, changes
of mark, the jet register and the explicit collision above.
