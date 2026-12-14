# Which jet multipliers act on affine points?

[Product](169_jet-product.md) · [Charts](../draft/affine_jet.py) ·
[Cover](../draft/jet_cover.py) · [Algebra](../draft/jet_algebra.py) ·
[Checks](170_code/descent.py)

**The full group of additive automorphisms of the affine point pair
has a faithful multiplicative lift.** The larger group of all jet
units contains elements that do not act on the affine quotient.
We can decide the distinction exactly, including at the second jet.

## Which equivalence?

Write $N=E(\mathbb F_p)\times F(\mathbb F_q)$, of order $M=pq$.
Use ordinary addition on elliptic curve points, including infinity.
No nonzero homomorphism crosses between the two factors, since their
orders are distinct primes. Each additive endomorphism of a factor is
scalar multiplication. Thus every additive endomorphism of $N$ has
the form
$$
(P,R)\mapsto([k]P,[a]R),\quad
(k,a)\in\mathbb F_q\times\mathbb F_p.
$$
Invertible actions are exactly those with both scalars nonzero.
Composition multiplies the two scalars. Pointwise addition of actions
adds them. The common Eisenstein cover supplies every such pair.
Translations are separate since they move the identity.

## Actual second jets

Level $h=1,2$ uses coordinates modulo $p^{h+1}$ and $q^{h+1}$,
respectively on the two curves. At level two the formal parameter
$z=-X/Y=pt$ has $t\bmod p^2$. The formal group is additive through
this precision. Inversion negates $z$, ruling out a quadratic term,
and every cubic term vanishes modulo $p^3$. For a finite lift $(X,Y)$,
translation by $z$ gives
$$
(X+2Yz+3X^2z^2,\quad Y+3X^2z+6XYz^2)\pmod{p^3}.
$$
These are the linear and half the second directional derivatives
along $(2Y,3X^2)$, the vector field dual to $dX/(2Y)$. The formal
parameter agrees with its additive logarithm through quadratic order.
To invert, put $t_0=(X'-X)/(2Yp)$, cancelling $p$ first. Then
$t=t_0-3pX^2t_0^2/(2Y)\bmod p^2$. This also handles opposite finite
reductions by comparing the first lift with the negative of the second.

The local CM Frobenius acts on the kernel by a multiple of $p$,
so its square kills that kernel. On the base it is the identity.
This gives the torsion section and split of note 168 one level higher.
The toolkit supports these two levels only.

## Exact descent criterion

Let $R_h=\mathbb Z/q^h\times\mathbb Z/p^h$ and write $\bar x$ for
reduction of $x\in R_h$ to the two prime fields. With marks $G$,
a state $X=(x,U)$ lowers to $\ell(X)=\bar xG+U$. The residual
$U\in N$ is an actual point pair. The tangent components are ordered
as in note 169. The product, unit condition and powers are
$$
(x,U)(y,V)=(xy,\bar xV+\bar yU),\qquad
(x,U)^n=(x^n,n\bar x^{n-1}U).
$$
Units require $x\in R_h^\times$. Negative powers use the same formula
on units. The second jet enlarges the scalar ring. The residual still
squares to zero. Its additive order divides $M$.

For **any** multiplier $X$ and any input $Y=(y,V)$,
$$
\boxed{\ell(XY)=\bar x\ell(Y)+\bar y U.}
$$
Thus $U=0$ suffices for descent. It is also necessary. The unit inputs
$(1,0)$ and $(2,-G)$ both lower to $G$. Their products by $X$ differ
after lowering by $U$. This proves the criterion even if inputs are
restricted to units. It also shows why no product on lowered points
alone can reproduce this product for every pair of representatives.

The descending multipliers are exactly the marked address subring
$R_h\times\{0\}$. For the unmarked convention the same criterion
holds with $G=0$. For marked jets, $\ell$ is bijective on that
subring at level one. At level two the redundant digits disappear
under lowering. One can define $([i]G_E,[j]G_F)\star([k]G_E,[a]G_F)
=([ik]G_E,[ja]G_F)$ abstractly. The implementation takes a supplied
multiplier or retained marked state and applies it to arbitrary points.
It does not compute a product of two unknown affine labels.

| Group at level two | Size for 97/79 | Meaning |
|---|---:|---|
| All jet units | 439707108672 | Multiplication on the full paired state |
| Descending units | 57380544 | Preserve equivalence under lowering |
| Distinct affine automorphisms | 7488 | Faithful action on the point pair |

The counts are $M^2\varphi(M)$, $M\varphi(M)$ and $\varphi(M)$.
The first factor of $M$ removed is the normalized point residual.
The second is the principal-unit kernel of reduction.

## Two ways to lift a command

At level two `J.from_address(z)` keeps $z$ modulo $L^2$, with
$L=\pi(\pi-1)$. It preserves both addition and multiplication of
commands and realizes their full action on jets. In particular
$e(L)$ is a nonzero formal pair and $e(L)^2=0$. The hidden action
$e(1+L)$ has order $M$ by the binomial theorem and the two local
valuations of $L$. This realizes the depth-two command ring of note
169 using **ordinary addition one geometric level higher**.

By contrast `A.lift_action(z)` takes only the affine multipliers and
lifts them to $(k^q\bmod q^2,a^p\bmod p^2)$ with residual zero. It
preserves multiplication. For units this selects the unique local
roots of unity reducing to the given scalars, hence a faithful subgroup
of exactly $\varphi(M)$ elements. Its failure to preserve addition
is the Teichmüller carry. For example the canonical lift of doubling
need not equal adding the lifted identity to itself.

| Command on 97/79 | Affine labels | Retained command | Canonical multiplicative lift |
|---|---|---|---|
| $H=6+3\omega$ | (14,13) | (4961,5148) | (402,961) |
| $2$ | (2,2) | (2,2) | (1651,3004) |
| $2\pi-1$ | (1,78) | (486,4028) | (1,6240) |

The first-order projector $\pi$ reduces to $(1,0)$ but has level-two
labels $(4948,5135)$. The corrected common projector is
$e=\pi^2(3-2\pi)$ because this polynomial vanishes to order two
at zero and equals one to order two at one. Its labels are exactly
$(1,0)$, so $2e-1$ is again an involution. This differs from using
the two local Frobenius squares separately to project to torsion.

## Worked check

```python
from draft import Eis, JetAlgebra, JetCover, SeededWalk

C = SeededWalk(3).cover
J = JetCover(C, level=2)
A = JetAlgebra(J)
H = Eis(6, 3)
X = J.from_address(H)
T = A.lift_action(H)
Y = A.join((2, 3), C.marks)
assert X != T and A.descends(X) and A.descends(T)
assert A.product(X, Y) == J.act(H, Y)
assert J.lower(A.product(T, Y)) == A.act_on_points(X, J.lower(Y))
assert A.product(T, A.power(T, -1)) == A.one
assert not A.descends(Y)
```

Run `python3 -Werror -m notes.170_code.descent`. The test enumerates
all 1183 and 637 local points on the second jets of 13/7. It checks
selected ring identities, truncation, perturbed lifts, powers and
paired CM actions on both toy pairs and all four named k1 parameter
pairs. At fixed level a projection takes logarithmically many group
operations, and a retained multiplier can be applied without knowing
the target's scalar. There is no claim of a general affine label inverse.
