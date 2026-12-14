# Reading the cubic phase from an affine point

[Experiment](147_code/affine_phase.py) · [Lock-step criterion](146_lockstep.md) ·
[Tangent](144_tangent-map.md) · [Orbit periods](129_k1-common-phase.md)

There is an exact product using only the input point, the mark and the
curve operations. It needs one circuit of the six-point orbits. The
result reads a phase of the scalar. It cannot identify a historical visit.

## A product whose endpoints determine the change

Use the orientation of note 146. Assume $p,q\equiv7\pmod9$ and that
$H=6+3\phi$ acts transitively on the $q-1$ nonzero points. Put
$L=(q-1)/6$ and $h=6+3\lambda\bmod q$. For nonzero $z$ let
$[z]_p$ be the exponent in $z^{(p-1)/3}=\beta^{[z]_p}$, valued in
$\mathbb F_3$. Define $[k]_q$ with $\lambda$ in the same way.
Thus $[\beta]_p=[\lambda]_q=2$ and both characters kill signs.

Choose $u(P)=x(P)$ or $d(P)=-2y(P)/x(P)^2$. On the curves here these
values never vanish on affine points. A zero coordinate would give
2- or 3-torsion. Both readings obey $u(\phi P)=\beta u(P)$ and
$u(-P)=\pm u(P)$. Form

$$
A_u(P)=\prod_{j=0}^{L-1}u(H^jP),\qquad
I(P)=L^{-1}\left[A_u(P)/A_u(G)\right]_p\pmod3.
$$

Shifting the product one step cancels everything except the endpoints,

$$
A_u(HP)/A_u(P)=u(H^LP)/u(P).
$$

Since $h$ generates the nonzero labels, $h^L=\pm\lambda^r$ for
some $r$. The right side is therefore $\pm\beta^r$. Its phase is
$2r=L[h]_q$ modulo three. Thus $I(HP)-I(P)=[h]_q$. Since $I(G)=0$
and the walk is transitive, **$I([k]G)=[k]_q$**. In note 146's notation
$F(x(P))=\lambda^{I(P)}$. The sign of $P$ cancels in the character.

The proof also applies to the toolkit orientation on secp256k1 by
note 129 and the prime residues. No large orbit was enumerated.
The mark product can be cached as one field element. Computing either
product directly takes $L$ readings, constant working storage and one
final character evaluation for the normalized query. The code uses
$HP=3(2P+\phi P)$. It needs no scalar index or companion point.

## Example with the original mark

For $q=97,p=79$, $L=16$, $\beta=55$, $\lambda=35$, use $u=d$.

| Point | Product | Ratio to mark | Ratio raised to 26 mod 79 | Phase |
|---|---:|---:|---:|---:|
| $G=(50,5)$ | 3 | 1 | 1 | 0 |
| $HG=(25,67)$ | 72 | 24 | 23 | 2 |
| $2G=(78,9)$ | 69 | 23 | 55 | 1 |

The single tangent gave the wrong phase at $2G$. The product corrects
it. The simpler abscissa product gives the same phases.

## Can the multiplication be shortened?

Allow arbitrary fixed powers of the two readings at $P,HP,\ldots,H^{w-1}P$.
Normalize each product by the same product at $G$ and take the cubic
character. Powers reduce modulo three. For $u=d,x$ define

$$
e_u(i)=[u(H^iG)]_p-i[h]_q.
$$

Each error has period $L$ by the same unit calculation. A weighted
product is exact precisely when its weights sum to one modulo three
and the corresponding sum of shifted errors is constant in $i$.
Necessity of the weight sum follows by comparing $i$ and $i+L$,
since $L[h]_q$ is nonzero. Subtracting row zero removes the constant.
The experiment solves these linear equations over $\mathbb F_3$ by
adding one column per reading until the target lies in the span.
The widths below are minima for consecutive positions in this model.

| $q$ | $p$ | $L$ | Tangent only | Abscissa only | Both |
|---:|---:|---:|---:|---:|---:|
| 97 | 79 | 16 | 16 | 16 | 9 |
| 1231 | 1213 | 205 | 205 | 205 | 137 |
| 1447 | 1483 | 241 | 241 | 241 | 161 |
| 4021 | 3931 | 670 | 669 | 669 | 370 |
| 7477 | 7603 | 1246 | 1245 | 1246 | 831 |

There is a stronger check for $x$ on four of the five examples. The
polynomial with coefficients $e_x(i)$ is coprime to $z^L-1$ except
at $q=4021$. Thus convolution by the error is invertible on cyclic
sequences. The unique weight vector producing a given constant is
itself constant by shift invariance. Normalization forces every
weight to equal $L^{-1}$. Even scattered positions cannot shorten
this particular product on those four examples.

## How the two readings are linked

Write $T=1-\phi$. Substituting the [toolkit](../draft/curve.py)
formula for $y(TP)$ into doubling gives the field identity

$$
4\frac{x(2P)}{x(P)}
= y(TP)\left(\frac{(1-\beta)x(P)}{y(P)}\right)^3.
$$

Both sides simplify to $(x^3-8b)/y^2$. The cube disappears when
taking the phase. Since $[d]_p=[-2]_p+[y]_p+[x]_p$, we get

$$
[d(TP)]_p=[-8]_p+[x(TP)]_p+[x(2P)]_p-[x(P)]_p.
$$

Here $[-8]_p=0$. This explains how mixing readings accesses distant
positions in the abscissa sequence. Each tangent phase can be replaced
by at most three abscissa phases using $T^{-1}$ on the group.
Consequently on the four examples with invertible abscissa error,
even an arbitrary set of mixed samples needs at least $\lceil L/3\rceil$
individual readings in this fixed-power model. The experiments do
not bound other circuits for evaluating the product or establish
the same rank property on larger curves.

Run `python3 -Werror -m notes.147_code.affine_phase`. It checks both
products at every nonzero point by sliding the window, evaluates the
standalone query at every point on 97/79 and selected points on the
larger pairs, and checks the field identity at every affine point.
The compression analysis uses labeled test data. The product query
uses none.
