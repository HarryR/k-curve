# The raw tangent product retains six phases

[Checks](148_code/unit_product.py) · [Affine product and doubling identity](147_affine-phase.md#how-the-two-readings-are-linked) · [Shared phase](146_lockstep.md)

## Keep the root before exponentiating

Use the marked prime-order curve of note 147. Suppose $H$ acts by
a generator $h$ of the nonzero labels modulo $q$. Write $L=(q-1)/6$.
Fix compatible roots by $\phi(x,y)=(\beta x,y)$ and $\phi G=[\lambda]G$.
For $P=[k]G$ with $k\ne0$, define

$$
B_u(P)=\prod_{j=0}^{L-1}\frac{u(H^jP)}{u(H^jG)},\qquad
k^L=s\lambda^r\pmod q,\quad s\in\{1,-1\},\quad 0\le r<3.
$$

The split on the right is unique. In the coordinate field,

$$
\boxed{B_x(P)=\beta^r,\qquad B_y(P)=s,\qquad
B_{-2y/x^2}(P)=s\beta^r.}
$$

To prove it, write $h^L=s_0\lambda^{r_0}$. The map $H^L$ sends
every affine point to $(\beta^{r_0}x,s_0 y)$. Shifting each product
by one step cancels all interior factors. Its successive multiplier is
therefore $\beta^{r_0}$ for $x$, $s_0$ for $y$, and
$s_0\beta^{r_0}$ for the tangent. All three products start at one.
Every input is $H^nG$ for some $n$, so raising the multipliers to $n$
gives exactly the split of $(h^n)^L$. The proof uses $n$ only to
establish equality. The products themselves require no such input.

Thus the raw tangent ratio transfers the sixth root $k^L$ by replacing
$\lambda$ with $\beta$. Cubing it yields the quadratic character of
the scalar. Squaring it transfers $k^{(q-1)/3}$. No congruence modulo
nine is needed for this version. The sign is a character of the scalar,
not the choice of sign over a given abscissa. In particular $B_y(-P)=(-1)^L B_y(P)$, so opposite points agree when $L$ is even.

| $k$ on 97/79 | $P$ | $B_x$ | $B_y$ | Tangent ratio |
|---:|---|---:|---:|---:|
| 1 | (50,5) | 1 | 1 | 1 |
| 14 | (25,67) | 55 | −1 | 24 |
| 2 | (78,9) | 23 | 1 | 23 |
| 96 | (50,74) | 1 | 1 | 1 |

This is a reading of the **outer point**. It does not assert that the
inner endpoint in note 146 shares the sign. That note requires agreement
under every allowed paired command. Here we use a single transitive walk
to define a function on the outer group. Each of the six outputs still
has $L$ preimages. Evaluating the raw product directly still costs $L$
readings, even if the reference product is cached.

## What a norm computation would lose

The $L$ samples visit each orbit of the six CM units once. Consequently
$\prod_j x(H^jP)^3$ is independent of $P$, as is
$\prod_j y(H^jP)^2$. For example, forming the polynomial with roots
$x(H^jP)^3$ and taking its constant term gives the same result for
every starting point. To compress the product one has to retain the
choice of root that varied before taking these powers.

The [ABC statement](../stuff/math/lean/OAI/NumberTheory/ABC/Main.lean)
bounds integer triples. The [truncated Vojta statement](../stuff/math/lean/OAI/NumberTheory/Vojta/Main.lean)
controls heights of bounded-degree points over number fields outside
an exceptional set. Using either here would need a lift with controlled
height and a proof that the relevant root choice survives reduction.
The [trace test](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/TracePairing.lean)
uses characteristic zero. Its fiberwise viewpoint motivates the check
above. The [cubic reciprocity file](../stuff/math/lean/OAI/NumberTheory/CubicGauss/Reciprocity.lean)
exchanges primary Eisenstein arguments in a cubic symbol. Applying it
to a known argument still leaves the task of constructing a short
argument from the endpoint. These are source comparisons. The product
proof is independent of the Lean files.

Run `python3 -Werror -m notes.148_code.unit_product`. The script slides
the products through every nonzero starting point on five toy pairs
and checks selected raw products again directly.
