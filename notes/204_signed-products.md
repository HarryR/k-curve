# Where the six products act

[Point-register checks](204_code/actions.py) · [Three laws](200_three-laws.md) ·
[Marked products](171_point-actions.md) · [Transfer fibres](203_transfer-fibres.md)

There are four factors and six ways of choosing two. The choice of
**which points are held together** determines the group structure.
Let $E/\mathbb F_p$ have order $q$ and $F/\mathbb F_q$ have order $p$.
Write $A_p=F(\mathbb F_q)$ and $A_q=E(\mathbb F_p)$, so the subscript
always denotes the point order. Assume distinct odd primes.

## Two points of the same order

For $A_r$ cyclic of order $r$, choose a nonsquare $D$ modulo $r$.
On two points of this same group define

$$M(a,b)(X,Y)=([a]X+[Db]Y,\ [b]X+[a]Y).$$

This uses ordinary curve operations for supplied coefficients.
Matrix multiplication agrees with multiplication of $a+bj$ with
$j^2=D$, and the determinant is $a^2-Db^2$. Thus the nonzero
coefficients realize a cyclic group of order $(r-1)(r+1)$.
Its action on nonzero pairs is free and transitive. Indeed, choosing
a mark identifies the pair with one quadratic scalar, and multiplication
by any nonzero quadratic scalar is invertible. These are two points
on the original curve over its base field. The quadratic extension
here is of the **scalar field**.

There are two different ways to see $r+1$.

1. Quotient the full multiplier group by scalar matrices. This cyclic
   quotient acts regularly on the $r+1$ projective directions.
2. Restrict to determinant one. This cyclic subgroup has $r+1$
   elements, but scalar matrices $I,-I$ both survive. On directions
   each orbit therefore has only $(r+1)/2$ sites.

The isomorphism from the first group to the second sends the class of
$z$ to $z/\bar z$. Restricted to norm-one elements that formula is
squaring. Equivalently the norm class modulo squares of a representative
is well defined on each direction and separates the two determinant-one
orbits. This is the sign issue from [note 158](158_norm-one.md).

The split scalars and norm-one elements inside the extension intersect
in $\{1,-1\}$. Multiplying the two subgroups reaches only half the
extension units. The full group is cyclic, whereas the direct product
$C_{r-1}\times C_{r+1}$ has maximum order $(r^2-1)/2$.

## Two different point orders

Use one copy of $A_r$ for a minus factor (ordinary nonzero scalars)
and two for a plus factor (the determinant-one action above).
Taking the two independent actions gives the four cross-prime products.
One can hold all the actions on $A_p^2\times A_q^2$ by letting
ordinary scalars act diagonally. On the original $A_p\times A_q$
alone every additive automorphism acts separately, since a homomorphism
between the distinct prime groups is zero.

| Factors | Realization | Size for 79/97 | Maximum element order |
|---|---|---:|---:|
| $(p-1)(q-1)$ | Split × split | 7488 | 1248 |
| $(p-1)(q+1)$ | Split × norm one | 7644 | 3822 |
| $(p+1)(q-1)$ | Norm one × split | 7680 | 480 |
| $(p+1)(q+1)$ | Norm one × norm one | 7840 | 3920 |
| $(p-1)(p+1)$ | Full quadratic units at p | 6240 | 6240 |
| $(q-1)(q+1)$ | Full quadratic units at q | 9408 | 9408 |

The first four rows have exponent equal to the least common multiple
of their two factors. Neither their sizes nor their exponents count
independent observations of an unknown point. The six rows share
factors. On these split CM curves $r\equiv1\pmod 6$, so the order-three
CM action lies among the split scalars. It cannot be an element of
the norm-one subgroup of order $r+1$. The matrix construction itself
works for any cyclic prime-order group.

## Which data does a Cheon-type argument require?

In [Cheon's original paper](https://www.math.snu.ac.kr/~jhcheon/publications/2010/StrongDH_JoC_Final2.pdf)
the prime is the order of the group holding the unknown scalar.
So for $P=[k]G$ on E the relevant prime is $q$. In additive notation
the minus case assumes an extra $[k^d]G$ for $d\mid q-1$.
The plus case in that paper assumes $[k^i]G$ through $i=2d$ for
$d\mid q+1$. All these readings concern the same unknown and mark.

For example, apply the displayed matrix to $(G,P)$. The two outputs
have coefficients $a+Dbk$ and $b+ak$. Composing supplied matrices
keeps both coefficients affine in $k$. Even though the induced
projective coordinate is fractional linear, the point operations
have not produced a square of the unknown. The same closure holds
for a fixed sequence of additions and known linear CM operations.
It does not classify arbitrary coordinate-dependent algorithms.

[CMTransfer](../draft/cm_transfer.py) does use nonlinear coordinate
operations, so the linear closure argument does not settle that case.
But its target scalar is relative to an independently chosen mark
on the other curve. Changing that mark rescales the target label
while leaving the encoded point fixed. The collision in note 203
already shows why keeping the six CM orientations alone does not
establish a common exponent law. For a proposed bridge, specify the
mark on each side and prove the relation between their hidden labels.

Run `python3 -Werror -m notes.204_code.actions`. With $D=7$ it checks
all nonzero coefficients at both orders on one nonzero pair per group.
The known toy labels provide independent checks on projective directions.
