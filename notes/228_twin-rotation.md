# Which permutation gives a geometric rotation?

There are two different pairs of registers in the
[AUTOS rectangle](../AUTOS.md#the-four-points). The two rows carry
the same types of points. The two columns carry different scalar
fields. This distinction decides which rotation survives pairing.

## A rotation on the rows

Write a formal row vector in the Eisenstein basis as $C+\omega D$.
Multiplication by $\omega$ gives the integral matrix

$$R=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},
\qquad R(C,D)=(-D,C-D).$$

Since $R^2+R+I=0$, three turns restore the input. On scalar labels
the preserved form is $c^2-cd+d^2$. This is a 120-degree rotation
in the Eisenstein plane. Over the scalar fields the form splits, so
this rotation differs from the nonsplit norm-one action in AUTOS.

For the row swap $J$, $JRJ=R^{-1}$. The same holds for a single
column swap on that column, reversing just its turn. Exchanging the
two towers with their marks commutes with simultaneous turns.
A swap alone is a reflection. The difference operation supplies the
remaining part of the rotation.

## The pairing transports the turn

For a fixed second-line mark $Q$, let $X=e(C,Q)$ and $Y=e(D,Q)$
in one column. Bilinearity gives

$$R_T(X,Y)=(Y^{-1},XY^{-1}).$$

Its exponent matrix has determinant one over the integers. Thus this
particular action extends to every pair of nonzero field elements in
either tower, including each subfield, without the cofactor correction
of [note 227](227_cover-tower-action.md). It commutes with Frobenius.

For two first-line points $C,D$ and two second-line points $U,V$ in
one curve, the alternating expression $e(C,V)/e(D,U)$ is unchanged
when both ordered pairs turn by $R$. Expanding the two pairings
cancels the common factor $e(D,V)$. This is a determinant identity.

## When the row turn really is the curve CM turn

Let $\Phi=(\phi_A,\phi_B^2)$ be the common CM turn on a paired row
and define $L(C)=(C,-\Phi C)$. Because $1+\Phi+\Phi^2=0$,

$$R L(C)=(\Phi C,C+\Phi C)=(\Phi C,-\Phi^2 C)=L(\Phi C).$$

Consequently, on this graph the multiplicative turn implements the
actual CM rotation in the projected representation. Arbitrary rows
still rotate as a pair. Their first output is $-D$, which equals
$\Phi C$ precisely on the graph. The auxiliary register already carries
the CM orientation.

## A different action on the twin scalar units

For the 79/97 example, $96=3\cdot32$ and $78=3\cdot26$.
Both scalar unit groups split off an order-three factor. Choose cube
roots 61 modulo 97 and 55 modulo 79. Write the two **known scalar
multipliers** as $(u\,61^i,v\,55^j)$, where $u^{32}=v^{26}=1$ in
the respective fields. The same matrix on the phase labels gives

$$(i,j)\longmapsto(-j,i-j)\pmod 3.$$

Keeping $u,v$ fixed gives a multiplicative automorphism of the 7,488
unit pairs, for example

$$(61,1)\to(1,55)\to(35,23)\to(61,1).$$

This is an order-three permutation in characteristic three. It has
fixed phases $i=-j$ and is not a semisimple CM action. The splitting
used here requires exactly one factor of three in each unit order.

It cannot be the restriction of an additive endomorphism of the
paired row group. Such a map preserves the two prime components
separately. Here changing only the first input from 1 to 61 changes
the second output from 1 to 55. In particular the pairing target
multiplication law adds point labels and does not supply the two
scalar characters.

## Worked check

For $c=14,d=15$ the new ticks are $(-15,-1)$ modulo 7663.
The first output row is $((53,26),(75,30))$ and the second is
$((50,74),(1,54))$. [Run the checks](228_code/rotation.py) with
`python3 -Werror -m notes.228_code.rotation` to verify both Tate
pairing columns, the CM graph, the alternating expression, and all
7,488 scalar-unit inputs.
