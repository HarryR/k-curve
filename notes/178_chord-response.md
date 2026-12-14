# What fibre action does a chord determine?

[Toolkit](../draft/chord_response.py) · [Checks](178_code/response.py) ·
[Controlled starts](177_controlled-starts.md) · [Jets](167_affine-jets.md)

Fix a finite anchor $Q$ and move $P$ on $y^2=x^3+b$. Write $R=-(P+Q)$
for the third intersection. The group operation and the slope observation
have different responses. In the invariant coordinate $dz=dx/(2y)$,
translation carries a displacement unchanged, reflection negates it,
and the slope records the **signed horizontal separation** of $P$ and $R$.

## The oriented line

For a nonvertical line $y=mx+c$, define $D=dm/dz$ with $Q$ fixed.
The vector field is $(2y,3x^2)$. Differentiating the slope gives

$$D=\frac{3x_P^2-2m y_P}{x_P-x_Q}=x_P-x_R.$$

The last equality follows by differentiating
$x^3+b-(mx+c)^2=(x-x_P)(x-x_Q)(x-x_R)$ in $x$ at $x_P$.
At $P=Q$ the cancelled expression extends via the regular slope
$(x_P^2+x_P x_Q+x_Q^2)/(y_P+y_Q)$. This varies one endpoint only.
If both move the two partial derivatives add.

Vieta gives $x_P+x_R=m^2-x_Q$. Hence

$$x_P=(m^2-x_Q+D)/2,\qquad y_P=y_Q+m(x_P-x_Q).$$

The slope determines $D^2$ as the discriminant of the remaining quadratic
after removing the anchor root. Choosing the sign of $D$ selects the
oriented endpoint. Computing $D$ from $P$ and $Q$ assumes that choice.
A line alone does not provide the sign. At the vertical chord through
$P=-Q$ use $1/m=(x_P-x_Q)/(y_P-y_Q)$, whose derivative is 1 there.

## What happens at the fold?

Since $dR/dz=-1$ in invariant coordinates, differentiating $D$ again
gives $2(y_P+y_R)$. For torsion lifts in the fixed model and $z=pt$,

$$m(z)=m(0)+(X_P-X_R)z+(Y_P+Y_R)z^2\pmod{p^3}.$$

Capitals denote lifted coordinates. The linear coefficient needs two
digits and the quadratic coefficient needs one. The reciprocal at a
vertical torsion chord is $z$ through quadratic order by direct expansion.

For finite $P,R$, equal abscissas imply $P=R$ or $P=-R$. The latter
would force $Q=O$. Thus the sole rational zero of $D$ on these odd
prime-order groups is $P=-Q/2$. In the centred chart $U=P+Q/2$ this is
$U=O$. Reflection sends $U$ to $-U$ and preserves the whole line.
At that centre the torsion lifts also coincide, so the leading change
is $2y_P z^2$. It records a displacement but cannot distinguish its sign.
The exact symmetry persists at higher orders for opposite group shifts.

On $y^2=x^3+3$ over $\mathbb F_{79}$ take $Q=(50,5)$ of order 97.

| Moving point | Coordinates | Slope | Linear | Quadratic |
|---|---|---:|---:|---:|
| $2Q$ | $(78,9)$ | 34 | 77 | 7 |
| $-3Q$ | $(1,77)$ | 34 | 2 | 7 |
| $48Q$ | $(40,31)$ | 29 | 0 | 62 |

The first two rows exchange branches since $77=-2$ in the field.
The last row is the reflection centre.

## Which response is intrinsic?

Use the formal digits of the torsion splitting from note 167 on a
specified lifted model. Through the two implemented levels the following
rules hold for input digits $t,s$ modulo $p^h$.

| Specified operation | Output digit |
|---|---|
| Addition | $t+s$ |
| Translation by a torsion lift | $t$ |
| Third intersection with a fixed torsion anchor | $-t$ |
| Doubling | $2t$ |
| CM command $a+bω$ | $(a+bT(β))t$ |

Here $T(β)$ is the lifted cube root used by the curve's CM action.
The addition rule follows from the additive formal parameter through
quadratic order, and the CM rule follows from $(x,y)↦(T(β)x,y)$.
Changing the lift of the anchor adds an offset. The derivative of a
translation remains 1. In particular a translation by an unknown point
does not automatically write its scalar into the opposite kernel as
the marked translation of note 177 does.

A specified geometric map therefore supplies a fibre response. Even
the entire permutation of rational points need not specify that map.
On a single curve of order $q$, multiplication by $1+q$ agrees with
the identity on every rational point and its torsion lift, yet acts
by $1+q$ on the formal digit, distinct from 1 modulo $p$. On the paired
system the analogous ambiguity from adding the common period $L$ to
a command first appears at level two (note 177).

For a known nonvertical chord the response and endpoint formulas cost
a constant number of field operations. They solve a local branch choice
given the signed reading. They give no global winding coordinate.

Run `python3 -Werror -m notes.178_code.response`. For each side the
anchor is the mark. The checks vary the moving endpoint over every
finite point on 13/7 and 97/79 and five starts per side on each named
k1 pair, at both jet levels. They compare slopes computed directly
from shifted coordinates with the expansion, including tangent,
vertical and reflection-centre cases, and check the group and CM rules.
