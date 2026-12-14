# Multiplying marked points and moving their graphs

[PointAction and ActionGraph](../draft/point_action.py) ·
[Tests](172_code/geometry.py) · [Evaluation at one](171_point-actions.md) ·
[Triangle transformations](164_triangle-identities.md)

Let $N=E(\mathbb F_p)\times F(\mathbb F_q)$ with component orders
$q,p$ and full mark $G=(G_E,G_F)$. With this fixed identity, write
$P\star_G Q$ for the image of $G$ under the composition of the two
actions represented by $P,Q$. Two operations are worth separating.
We can compute some products at the original mark, and we can change
the graph coordinates of any action without reading its slope.

## A product from complementary data

Given $P=(P_E,P_F)$ and $Q=(Q_E,Q_F)$, if $Q_E=[s]G_E$ and
$P_F=[t]G_F$, then
$$
\boxed{P\star_G Q=([s]P_E,[t]Q_F).}
$$
Neither complete scalar pair is needed. The other two choices of
using a single known operand on both sides are included, as is
exchanging the roles on each side. A common witness with residues
$(s,t)$ can be checked by multiplying the marks and comparing points.

For example, on 97/79 use $G=((50,5),(1,43))$. The outer component
of $Q$ is twice its mark and the inner component of $P$ is twice its
mark. The two other components below are arbitrary inputs to the rule.

```python
from draft import Eis, PointAction, SeededWalk

C = SeededWalk(3).cover
G = C.marks
P = PointAction(C.pair, G, ((25, 67), (59, 61)))
Q = PointAction(C.pair, G, ((78, 9), (27, 26)))
product = P.product(Q, witness=Eis(2))
assert product.image == ((31, 66), (11, 50))
```

The implementation tests zero, identity and minus identity first.
A witness is checked on each remaining component. If a component is
unresolved it raises an error. This is a partial evaluator of the
unique marked multiplication, with no scalar search or inference.

In particular every $P$ factors without any witness:
$$
P=(P_E,G_F)\star_G(G_E,P_F).
$$
If $P$ is invertible these factors belong to the two complementary
subgroups of units. Compare this with the additive decomposition
$P=(P_E,O)+(O,P_F)$. The additive components multiply to zero.
The multiplicative factors instead use the other side's identity.

## Where two graphs meet

For $f,g$ at the same mark, their graphs intersect above
$\ker(f-g)$. A nonzero endomorphism on a prime-order component is
invertible. On each side either the marked images agree and the entire
component belongs to the kernel, or only infinity does. With $\pi$
the common outer projector from note 170, the projector onto the
agreement domain is
$$
e=\mathbf 1_{f(G)_E=g(G)_E}\pi+
\mathbf 1_{f(G)_F=g(G)_F}(1-\pi).
$$
Thus `f.agreement(g)` determines the entire domain of agreement by
two comparisons. To get a generator of the intersection graph take
`f.sample(f.agreement(g))`. This argument requires a shared source.

| Comparison with $H$ | Projector labels | Intersection size on 97/79 |
|---|---|---:|
| $H$ | (1,1) | 7663 |
| $H+\pi$ | (0,1) | 79 |
| $H+1-\pi$ | (1,0) | 97 |
| $H+1$ | (0,0) | 1 |

## The projective space of graphs

On one component the input and output live in two copies of a
one-dimensional vector space over its scalar field. A nonzero pair
spans a line. Rescaling both entries by the same nonzero scalar
preserves the line. The nonvertical lines are exactly graphs of
additive maps. Adding the vertical line makes exchange of input and
output everywhere defined. On the full pair the space is
$$
\mathbb P^1(\mathbb F_q)\times\mathbb P^1(\mathbb F_p).
$$
These are scalar projective lines in the product of two point groups.
They are distinct from the chord lines in the affine Weierstrass plane.
On 97/79 there are $98\cdot80=7840$ classes. Of these 7663 are
functions, 79 are vertical only outside, 97 only inside and one on both.
A stored generator is a presentation of a line, so comparing arbitrary
presentations for equality of slopes is a separate task.

For a matrix invertible on both components, apply the two rows to
the ordered output and input by CM action and point addition:
$$
(G,P)\longmapsto(cP+dG,\ aP+bG),\qquad
r\longmapsto\frac{ar+b}{cr+d}.
$$
Here $r$ denotes the implicit local slope. The matrix acts without
division and the new source can be infinity. In that case the
corresponding component is vertical.

| Slope operation | New source | New image |
|---|---|---|
| $r+1$ | $G$ | $P+G$ |
| $2r$ | $G$ | $2P$ |
| $1/r$ | $P$ | $G$ |
| $-1-r$ | $G$ | $-G-P$ |
| $r/(1+r)$ | $G+P$ | $P$ |

This realizes the fractional transformations of notes 164–165
directly on graph presentations. It does not supply the normalized
Witt readings of their slopes. In particular the last row changes
the source. Reading $P$ against $G+P$ differs from producing the
new slope as a point at the original mark $G$.

```python
line = P.graph()
moved = line.transform(1, 0, 1, 1)
assert moved.source == C.pair.add(G, P.image)
assert moved.image == P.image
assert moved.transform(1, 0, -1, 1) == line
```

## A boundary for fixed compositions

Every fixed sequence of these invertible matrices is another
invertible matrix. On a field component, agreement of a fractional
linear transformation with $r^2$ would require
$$
cr^3+dr^2-ar-b=0
$$
at each nonpole input. An invertible matrix makes this polynomial
nonzero, so there are at most three matches. In particular no such
sequence produces the square of every unit on either toy component.
This bound concerns fixed linear changes of the two graph entries.
It is no lower bound for general nonlinear algorithms.

Run `python3 -Werror -m notes.172_code.geometry`. The experiment
visits every graph class of both toy pairs and verifies the fractional
move and its inverse even at poles. It checks the factorization,
mixed witnesses, distributivity and cubic rotation on every finite
slope, plus four full intersection tests per pair. The exhaustive
tables are confined to the experiment. A transform or witnessed
product uses a bounded number of point operations and scalar
multiplications, logarithmic in the field orders for reduced labels.
