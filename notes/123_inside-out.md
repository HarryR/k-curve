# Constructing both curves from the third torus

[Toolkit](../draft/cover.py) · [Experiment](123_code/inside_out.py) ·
[Common cover](117_difference-torus.md)

Start with one oriented Eisenstein lattice. The state of the walk is an
address $z$ on the common cover. The two curves are projections of that
state. We choose where one step lands on each curve at construction time.

## When does a common period work?

Write $\mathcal O=\mathbb Z[\omega]$. A general pair of coprime periods
$\rho,\Pi$ gives a common cover with period $L=\rho\Pi$. Normalize the
three addresses to phases in $\mathbb C/\mathcal O$.

$$
d=z/L,\qquad x=z/\rho=\Pi d,\qquad y=z/\Pi=\rho d.
$$

The relative phase is $x-y=(\Pi-\rho)d$. Asking for **one copy of the
original phase** on the continuous cover, in the same oriented axes,
forces $\Pi-\rho=1$. If a common rotation of the difference is allowed,
a unit difference works as well. For the exact convention we can design
the whole geometry by picking two adjacent lattice sites $\Pi-1,\Pi$.

Conversely, given a marked $L$, solve the quadratic in the lattice.

$$
L=\Pi(\Pi-1),\qquad 1+4L=(2\Pi-1)^2.
$$

The square root must be odd modulo $2\mathcal O$. Choose the sign
giving a positive $\omega$ coefficient for $\Pi$, as in the toolkit.
The constructor uses integer square roots and verifies the product.
This criterion is for the marked period. Multiplying $L$ by a unit
keeps its ideal fixed but changes the normalized axes. For an unmarked
ideal one can test its six associates.

For this project's two prime-order $j=0$ groups we also require
$p=|\Pi|^2$ and $N=|\Pi-1|^2$ to be distinct split primes above 3.
The two ideals are coprime automatically. No factorization of $|L|^2$
or enumeration of the cover is needed.

## Building actual curve models

For $L=47-54\omega$ the discriminant is $189-216\omega=(-15+6\omega)^2$.
It gives $\Pi=-7+3\omega$, $\rho=-8+3\omega$. The orientation of
[note 110](110_companion-curves.md) gives these data.

| Property | Source | Companion |
|---|---:|---:|
| Field size | 79 | 97 |
| Group order | 97 | 79 |
| Frobenius | $\Pi$ | $-\bar\rho$ |
| Group period in common axes | $\rho$ | $\Pi$ |
| Action of a common turn $\omega$ | $\phi_E$ | $\phi_F^2$ |
| Point multiplier of that turn | 35 | 55 |

For each field the constructor tries representatives of the six sextic
twist classes using the toolkit's CM order formula. It accepts models
with the requested orders and checks their Frobenius compatibility.
Here it selects $y^2=x^3+3$ over $\mathbb F_{79}$ and $y^2=x^3+5$
over $\mathbb F_{97}$. Other coefficients in the same classes also work.

Choose any nonidentity $R,S$ on these curves as the two images of 1.
Their prime orders guarantee that they generate their groups. By default
the constructor takes the first affine point found on each model, using
modular square roots. Here that gives $(1,2),(1,43)$. We specify the
earlier marks below to keep the same affine coordinates.

## What the projection preserves

For $z=a+b\omega$ define the map by the action of the lattice on the marks.

$$
\Phi(z)=\left([a]R+[b]\phi_E R,\ [a]S+[b]\phi_F^2 S\right).
$$

Each component is additive and onto. Its kernel is the corresponding
period ideal. Their intersection is $(L)$ by coprimality. Thus
$\mathcal O/(L)$ maps bijectively onto the product of the two rational
point groups. The two field actions are crossed as well. The multiplier
on the source tangent is the companion point multiplier, and conversely.

| Choice or operation | Consequence |
|---|---|
| Origin $0$ | Both curve identities |
| Add a unit $u$ | Add the corresponding marked neighbour on both curves |
| Multiply by $-1$, $2$ or $\omega$ | Negate, double or rotate both projections in common axes |
| Multiply by $\Pi$ or $1-\Pi$ | Keep only the source or only the companion |
| Move by $z\mapsto\alpha z+b$ | Apply the paired CM action and add $\Phi(b)$ |
| Read the three turns $s,t,s-t$ | Subtract companion from source to recover the common turns |

The six unit directions fix the flat metric in lattice coordinates.
Changing the two marks defines the unit steps on the newly marked
curves. If comparing to a previously fixed grid, only the six unit
rotations preserve its original neighbour ring as in [note 122](122_choosing-the-reference.md).
The construction preserves group and CM operations. The affine field
equations and chord coordinates live on their respective curves.
The torus drawing supplies no Euclidean distance law for affine points.

## Following two motions

```python
from draft import Eis, EisensteinCover

cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
H = Eis(6, 3)
z = cover.move(Eis(1), linear=H)
assert cover.points(z) == ((25, 67), (27, 26))
assert cover.points(z % cover.rho) == ((25, 67), (82, 92))
assert cover.labels(cover.move(z, linear=H)) == (2, 11)
assert cover.labels(Eis(2)) == (2, 2)
```

**Reduce the evolving state modulo $L$.** Reducing modulo $\rho$ alone
selects the nearest companion. It changes the sheet and discards the
previous companion history. This is why both visits to the same source
point arise from the forward construction.

For two successive actions $(\alpha,b)$ then $(\gamma,c)$, retain
$(\gamma\alpha,\gamma b+c)$ modulo $L$. This is associative. A motion
is reversible on the finite grid exactly when both residues of the
linear part are nonzero. The corresponding callable on the curve pair
is `cover.motion(linear, offset)`. Repetitions use its binary powering.

## Checks and cost

```sh
python3 -Werror -m notes.123_code.inside_out --example
python3 -Werror -m notes.123_code.inside_out
```

The full test checks all 7,663 addresses of the main example, including
six neighbouring additions at every site. It also checks selected
addresses on eight more oriented pairs, alternative marks and twists,
and invalid inputs. Enumeration is only for testing. Each address
update uses a fixed number of lattice operations. Projecting to the two
curves uses $O(\log N+\log p)$ group operations. Initial model and mark
selection are separate searches. No calibration table is built.
