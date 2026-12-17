# Automorphisms of paired curves and the A, B, C, D rectangle

[Project overview](README.md) · [Research index](notes/README.md) · [Transposition formulas](#explicit-transposition-formulas) · [Row rotation](#row-rotation-and-pairing-targets) · [Scalar relations](#follow-the-scalar-through-a-transposition) · [Worked example](#worked-example) · [Checks](#checks)

Two marks $A,B$ and two integers $c,d$ give four points. **Read across a
row to follow one integer on two curves. Read down a column to act on
two points with the same scalar field.** The row view explains the
common torus. The column view explains where the factors $p-1,p+1,q-1,q+1$
act and what survives adding the rows.

## The four points

Take two $j=0$ curves with exchanged field sizes and group orders. Assume
$p,q>3$ are distinct primes congruent to 1 modulo 3. Write $E_p$ and
$E_q$ for their groups of rational points. Fix nonidentity marks $A,B$.

| | First column | Second column |
|---|---|---|
| Coordinate field | $\mathbb F_p$ | $\mathbb F_q$ |
| Point group | $E_p$ of order $q$ | $E_q$ of order $p$ |
| Scalar field | $\mathbb F_q$ | $\mathbb F_p$ |
| Mark $G=(A,B)$ | $A$ | $B$ |
| Row $C=[c]G$ | $C_A=[c]A$ | $C_B=[c]B$ |
| Row $D=[d]G$ | $D_A=[d]A$ | $D_B=[d]B$ |

Thus $C,D$ each denote a **pair**. Use $O$ for a curve identity and
$\mathbf 0=(O,O)$ for the paired identity. Arithmetic within a column
uses the point order in that column. The notation $[c]$ means scalar
multiplication, including for negative or zero integers.

### What can be computed from which inputs?

A **tick** is the scalar label of a paired row relative to $G$, taken
modulo $pq$. The table lists sufficient inputs for each calculation.

| To compute | Inputs that suffice |
|---|---|
| The point row $C=[c]G$ | The mark $G$ and tick $c$ |
| The tick of $C$ | Its scalar labels relative to $A$ and $B$, combined by [CRT](#rows-and-the-common-tick) |
| A sum, difference, [column swap](#exchange-one-column-while-keeping-the-marks-fixed) or [row turn](#row-rotation-and-pairing-targets) | The point rows $C,D$ alone |
| The [marked product](#sum-and-product-do-not-order-the-rows) $[cd]G$ | One factor's tick and the other factor's point row, e.g. $c$ and $D$ |
| The [projected difference](#project-the-rectangle) $(u^{c-d},v^{c-d})$ | The pairing values of both rows with the same pairing marks, divided column by column |
| The [signed displacement](#lift-rotate-and-measure-the-displacement) $s-h$ as an integer | Chosen integer representatives of the total and reference ticks $s,h$ |

## Rows and the common tick

Put $M=pq$, $R=\mathbb Z/M\mathbb Z$ and $N=E_p\times E_q$. The map

$$
L_G:R\longrightarrow N,\qquad k\longmapsto([k]A,[k]B)
$$

is an additive isomorphism since $G$ has order $M$. Any pair of scalar
labels $(i,j)$ has a unique common tick modulo $M$ by the Chinese
remainder theorem (CRT). Define

$$
e_q=p(p^{-1}\bmod q),\qquad e_p=q(q^{-1}\bmod p).
$$

Their residues in **column order** $(q,p)$ are $(1,0)$ and $(0,1)$.
Hence $k=e_q i+e_p j\pmod M$. Also $e_q+e_p=1$ and $e_q e_p=0$
in $R$. The operators $[e_q]$ and $[e_p]$ isolate the two components.

| Operation | Point identity | Tick modulo $M$ |
|---|---|---|
| Sum | $S=C+D$ | $c+d$ |
| Difference | $U=C-D$ | $c-d$ |
| Scale | $[u]C$ | $uc$ |
| Linear combination | $[u]C+[v]D$ | $uc+vd$ |
| Marked product | $C\star_G D=[d]C=[c]D$ | $cd$ |
| First diagonal | $(C_A,D_B)=[e_q]C+[e_p]D$ | $e_qc+e_pd$ |
| Second diagonal | $(D_A,C_B)=[e_q]D+[e_p]C$ | $e_qd+e_pc$ |

A tick exists for every pair. Computing it from arbitrary point
coordinates requires recovering the scalar labels. The forward map
uses only two ordinary scalar multiplications.

### Automorphisms and relative motion

Here $\operatorname{Aut}$ refers to the finite **additive group**.
Every endomorphism of $N$ is multiplication by one element of $R$.
Its two prime components act independently because a homomorphism
between groups of distinct prime orders has trivial image. Therefore

$$
\operatorname{Aut}(N)\simeq R^\times
\simeq\mathbb F_q^\times\times\mathbb F_p^\times.
$$

If $c$ is a unit, $C$ is itself a full mark. The unique multiplier
sending $C$ to $D$ is $u=dc^{-1}\pmod M$. It is invertible exactly
when $d$ is also a unit. If a component of $C$ is zero it can reach
only zero there, and that component cannot determine the multiplier.
The identity $[d]C=[c]D$ needs no invertibility.

Changing the mark to $G'=[v]G$ with $v$ a unit rescales the labels of
the same physical points by $v^{-1}$. Their relative multiplier stays
fixed. The marked product changes since its multiplicative identity
is the chosen mark. See [note 171](notes/171_point-actions.md).

### Sum and product do not order the rows

The product $\star_G$ transports scalar multiplication in $R$ to
points. With known $c$ or $d$ it is immediate. A known factor on each
column also suffices, even if the factors come from different rows
([note 172](notes/172_graph-geometry.md)). With just two unlabelled
points, evaluating the general product is a computational Diffie–Hellman
problem on each component.

Suppose we know only the residues $s=(c+d)\bmod M$ and $h=cd\bmod M$.
Exact integer values of the sum and product would determine the
unordered pair of integer roots uniquely. With residues, we solve
$X^2-sX+h=0$ separately in each scalar field. If the roots are
distinct on both sides the two local orderings are independent. There
are four ordered solutions modulo $M$, or two unordered pairs. One
pair is $C,D$ and the other consists of the two diagonals above.
Indeed, swapping the entries in just one column preserves both sum
and product. A repeated root on a side removes that side's choice.
By contrast, $S,U$ recover the ordered rows by halving $S+U,S-U$.

## Four clocks from two field generators

Choose primitive $a\in\mathbb F_p^\times$ and
$b\in\mathbb F_q^\times$. Neither choice singles out a curve mark.
These elements act as multipliers on the **opposite** curves.

| Reading at integer $k$ | Advance by one | Period |
|---|---|---:|
| $a^k$ | Multiply by $a$ | $p-1$ |
| $b^k$ | Multiply by $b$ | $q-1$ |
| $[k]A$ | Add $A$ | $q$ |
| $[k]B$ | Add $B$ | $p$ |

Thus $[b^k]A$ visits every nonidentity point of $E_p$ once per
$q-1$ steps. Likewise $[a^k]B$ has period $p-1$. These multiplicative
tours differ from the additive rows $[k]G$.

The four readings together have period
$\operatorname{lcm}(p-1,q-1,q,p)$. A synchronized pair of powers
has period $\operatorname{lcm}(p-1,q-1)$, while the full set of
independent unit actions has size $(p-1)(q-1)$. The two exponent
residues must agree modulo $\gcd(p-1,q-1)$ to come from one exponent.
See [note 145](notes/145_unit-factors.md).

## Columns and the six products

Work on either column $(X,Y)=([c]H,[d]H)$ of order $r$, where
$(H,r)=(A,q)$ or $(B,p)$. Choose a nonsquare $\delta$ in the
**scalar** field and write $j^2=\delta$. The element $z=c+dj$ of
$\mathbb F_{r^2}$ describes the column. Both points still live on
the original curve. Multiplication by $u+vj$ acts on them by

$$
(X,Y)\longmapsto
([u]X+[\delta v]Y,\ [v]X+[u]Y).
$$

The determinant is $u^2-\delta v^2$. Supplied coefficients suffice
to apply this map directly to the points. Reading $z$ numerically
from the points is a separate problem.

- **Scale** $S_r$ uses $v=0$ and $u\ne0$. Its order is $r-1$ and
  its orbits on nonzero columns are classified by the direction $[c:d]$.
- **Rotation** $T_r$ uses $u^2-\delta v^2=1$. Its order is $r+1$
  and its orbits are classified by the norm $n=c^2-\delta d^2$.
  Two nonzero elements of equal norm have a unique norm-one ratio.
- **Full quadratic multiplication** uses all $(u,v)\ne(0,0)$. Its
  cyclic group has order $r^2-1$ and acts freely and transitively on
  nonzero columns. The zero column is fixed by all three actions.

Here rotation means norm-one multiplication. It differs from the CM
rotation $\phi$ on a single point. For these primes $3$ divides
$r-1$ and does not divide $r+1$.

| Acting group | Where it acts | Order | Size for $q=97,p=79$ | Maximum period |
|---|---|---|---:|---:|
| $S_q\times S_p$ | Scale A and B columns | $(q-1)(p-1)$ | 7488 | 1248 |
| $S_q\times T_p$ | Scale A, rotate B | $(q-1)(p+1)$ | 7680 | 480 |
| $T_q\times S_p$ | Rotate A, scale B | $(q+1)(p-1)$ | 7644 | 3822 |
| $T_q\times T_p$ | Rotate A and B | $(q+1)(p+1)$ | 7840 | 3920 |
| $\mathbb F_{q^2}^\times$ | A column | $(q-1)(q+1)$ | 9408 | 9408 |
| $\mathbb F_{p^2}^\times$ | B column | $(p-1)(p+1)$ | 6240 | 6240 |

The first four rows act freely when neither column is zero. Their
maximum periods are the least common multiples of the factor orders.
A single command can visit fewer states than the full group.

### Why four factors do not give four independent actions

Within one quadratic field, $S_r\cap T_r=\{1,-1\}$. Composing the
two subgroups reaches only half the extension units. Projecting
norm-one multiplication onto directions also identifies opposite
multipliers, leaving orbits of size $(r+1)/2$.

There is nevertheless an exact **set** decomposition. For $z=c+dj\ne0$
retain the scale $s=c$ when $c\ne0$, otherwise $s=d$. Put
$w=z/\bar z=x+yj$. Recover $z=s(1+jy/(1+x))$ when $w\ne-1$ and
$z=sj$ at $w=-1$. Multiplication of two finite representatives with
parameters $t=d/c,t'=d'/c'$ introduces the scale factor
$1+\delta tt'$ when the product remains finite.

For two nonzero columns regroup these coordinates as

$$
(z_q,z_p)\longleftrightarrow ((s_q,w_p),(w_q,s_p)).
$$

This labels every rectangle in that domain once. Composing the two
mixed group actions from one rectangle reaches only a quarter of the
domain because the two column signs are shared. See
[notes 200](notes/200_three-laws.md), [204](notes/204_signed-products.md)
and [207](notes/207_point-rectangle.md).

## How the factors affect addition and multiplication

Use `EisensteinCover.named("secp256k1").order_factors` for the
[stored prime powers](notes/210_named-pairs.md). The attributes
`q_minus`, `q_plus`, `p_minus` and `p_plus` map each prime to its exponent.

The point orders $q,p$ govern additive motion. The factors of $r-1$
and $r+1$ govern automorphisms of one or two registers of order $r$.
A factor of an automorphism order need not divide the order of a point.

| Factor | Toy factorization | Acts on | Additive effect on a nonzero column |
|---|---|---|---|
| $q-1$ | $96=2^5\cdot3$ | A scales | Preserves its line |
| $p-1$ | $78=2\cdot3\cdot13$ | B scales | Preserves its line |
| $q+1$ | $98=2\cdot7^2$ | A rotations | Subgroups larger than two span the plane |
| $p+1$ | $80=2^4\cdot5$ | B rotations | Subgroups larger than two span the plane |

Each cyclic factor of order $n$ has one subgroup for every divisor
$m$ of $n$. A step of order $m$ partitions a full $n$-site orbit into
$n/m$ cycles. For two independent cyclic factors of orders $m,n$,
a step generating both projections has period $\operatorname{lcm}(m,n)$
and leaves $\gcd(m,n)$ cycles. Equivalently at each prime the group
size adds the two exponents, while the period takes their maximum.
The gcd counts the relative phases left by a synchronized walk.

| A and B actions | Shared factor | Maximum period | Cycles at that period |
|---|---:|---:|---:|
| Scale, scale | $2\cdot3$ | 1248 | 6 |
| Scale, rotate | $2^4$ | 480 | 16 |
| Rotate, scale | $2$ | 3822 | 2 |
| Rotate, rotate | $2$ | 3920 | 2 |

For split $j=0$ primes above three, the shared cubic phase can occur
only on the scale sides. On one prime, $\gcd(r-1,r+1)=2$, so the
only shared scalar rotations are the signs. The full quadratic group
is cyclic and supplies the extra factor of two missing from the
combined scale and norm-one subgroup.

There is also a direct effect on the sum $C+D$. For the worked example,
the rotation carrying the starting column to its sum-preserving
reflection has order 49 on A and 16 on B. A rotation subgroup that
excludes that element has no sum collisions on its orbit through the
start. At A the order-14 subgroup gives 14 different sums, while the
order-49 subgroup gives 25. At B the order-40 subgroup gives 40,
while the order-16 subgroup gives eight. **Divisibility matters more
than size here.** [Note 209](notes/209_factors-and-sums.md) proves the
count for any local start and the sharp paired bound of 560 states for
this example.

[Note 212](notes/212_cyclotomic-filter.md) tests a different reduction.
A cyclotomic polynomial of the abscissa can merge point orbits whose
next readings differ under doubling. Counting transitions detects
when the smaller set of readings fails to carry the motion.

[Note 213](notes/213_cyclotomic-tower.md) builds a prime-power tower
from a chosen abscissa reading and distinguishes exact subgroup
indices from the values of the projected roots of unity.

## What survives adding the rows?

For each column, multiplication by $1+j$ supplies both an ordinary
sum and a weighted sum.

$$
(1+j)(c+dj)=(c+\delta d)+(c+d)j=t+sj.
$$

On points put $S_H=X+Y$, $T_H=X+[\delta]Y$. The inverse uses
only point operations with the known coefficient.

$$
Y=[(\delta-1)^{-1}] (T_H-S_H),\qquad X=S_H-Y.
$$

Use the local scalar modulus for the inverse. If the two nonsquares
differ, CRT combines them into one coefficient for the paired formula.

On the full space the sum $S$ has $M$ ordered decompositions
$(C,S-C)$. Restricting to a fixed multiplicative orbit changes the answer.

| Orbit of one column | What the sum retains |
|---|---|
| Scale, starting sum nonzero | Each sum occurs once, since the starting sum generates the point group. |
| Scale, starting sum zero | Every multiplier gives the identity. |
| Norm one, fixed nonzero norm $n$ | Each attained sum has at most two sources since $t^2=\delta s^2+(1-\delta)n$. |

For the last row, hold $S_H$ fixed, negate $T_H$ and use the inverse
above. This exchanges the two decompositions and fixes the one with
$T_H=O$ when it exists. The operation starts from a decomposition.
The count alone gives no way to find the first one from a sum.

For the example below the four orbits have respectively 7488, 3840,
3900 and 2000 distinct paired sums, in the order of the first four
rows of the group table. [Note 208](notes/208_sum-projection.md)
gives the complete counts.

## Which swap?

| Operation | Effect | Preserved data |
|---|---|---|
| Exchange rows | $(C,D)\mapsto(D,C)$ | Sum and marked product |
| Exchange entries in one column | Replace the rows by the two diagonals | Sum and marked product |
| Exchange curves | $(C_A,C_B)\mapsto(C_B,C_A)$ and likewise for D | Both common ticks, with moduli exchanged |
| Reflect one norm-one orbit | $(S_H,T_H)\mapsto(S_H,-T_H)$ | Column sum and quadratic norm |

Under the curve exchange $S_q\times T_p$ becomes $T_p\times S_q$.
Its size stays 7680 in the example. Assigning the rotation to the
other prime instead gives $T_q\times S_p$, of size 7644.

In the [Eisenstein cover](notes/123_inside-out.md), write
$\rho=\pi-1$, $L=\pi\rho$, with norms $N(\pi)=p$, $N(\rho)=q$.
The common CM turn acts as $(\phi_{E_p},\phi_{E_q}^2)$. A common
address $z$ represents both projections. The [curve swap](notes/206_cover-swap.md)
acts on each row by

$$
(\pi,z;A,B)\longmapsto(1-\bar\pi,\bar z;B,A).
$$

Here the bar is Eisenstein conjugation. The normalized torus phases
$(z/L,z/\rho,z/\pi)$ become $(\overline{z/L},-\overline{z/\pi},-\overline{z/\rho})$.
This swaps a supplied pair. Selecting a partner for one point requires
a separate convention, such as [nearest transfer](notes/127_transfer-without-an-index.md)
or [CM transfer with a tag](notes/203_transfer-fibres.md).

## Explicit transposition formulas

Write the rectangle as $\mathcal R=\begin{pmatrix}C_A&C_B\\D_A&D_B\end{pmatrix}$.
There are three distinct permutations even before applying any group
operation. Let $J=\begin{pmatrix}0&1\\1&0\end{pmatrix}$. Here $J$ just
reorders entries, so it never adds points from different curves.

$$
\mathcal R^\top=\begin{pmatrix}C_A&D_A\\C_B&D_B\end{pmatrix},
\quad J\mathcal R=\begin{pmatrix}D_A&D_B\\C_A&C_B\end{pmatrix},
\quad \mathcal R J=\begin{pmatrix}C_B&C_A\\D_B&D_A\end{pmatrix}.
$$

The literal transpose groups the registers by curve. Left multiplication
exchanges the two ticks. Right multiplication exchanges the curves and
carries their moduli and marks with them. Each permutation is its own
inverse.

### Exchange one column while keeping the marks fixed

To exchange only $C_B,D_B$, use the same matrix on ticks or paired
points. A scalar coefficient on a point means repeated addition.

$$
K_B=e_q I+e_p J=
\begin{pmatrix}e_q&e_p\\e_p&e_q\end{pmatrix},\qquad
K_B\binom{C}{D}=\binom{(C_A,D_B)}{(D_A,C_B)}.
$$

It reduces to $I$ modulo $q$ and $J$ modulo $p$. The opposite swap is
$K_A=e_qJ+e_pI$. Both square to $I$, and $K_AK_B=J$. Equivalently
$K_B$ fixes $S=C+D$ and multiplies $U=C-D$ by $e_q-e_p$, which
has residues $(1,-1)$. For the toy pair $K_B$ sends $(14,15)$ to
$(2148,5544)$ and back.

In the address ring modulo $L=\pi(\pi-1)$ the same projectors are
$\pi$ and $1-\pi$. For row addresses $z_C,z_D$ the B exchange is

$$
(z_C',z_D')=
(\pi z_C+(1-\pi)z_D,\ (1-\pi)z_C+\pi z_D)\pmod L.
$$

This leaves the oriented cover fixed. Exchanging curves instead sends
both addresses to their conjugates **on the reversed cover**. In
Eisenstein coefficients the formulas are
$\pi=a+b\omega\mapsto(1-a+b)+b\omega$ and
$z=m+n\omega\mapsto(m-n)-n\omega$.

### Transpose independent column actions into one row update

Write $X=(C_A,D_A)^\top$, $Y=(C_B,D_B)^\top$. Let $M_q,M_p$ be
two invertible local matrices, acting respectively on $X,Y$. The
column permutation intertwines the actions exactly:

$$
\operatorname{swap}(M_qX,M_pY)=(M_pY,M_qX).
$$

To execute them directly on the original rows, join the entries by CRT.

$$
K=e_qM_q+e_pM_p\pmod M,\qquad
\binom{C'}{D'}=K\binom{C}{D},\qquad
K^{-1}=e_qM_q^{-1}+e_pM_p^{-1}\pmod M.
$$

The same $K$ sends $(c,d)^\top$ to the new ticks. Reduce $K$ modulo
$q,p$ to recover the two local actions. Define
$R_r(a,b)=\begin{pmatrix}a&\delta_r b\\b&a\end{pmatrix}$ for
$a^2-\delta_r b^2=1\bmod r$. Its inverse is $R_r(a,-b)$.

| Action in A, B order | $M_q$ | $M_p$ |
|---|---|---|
| Scale, scale | $uI$ | $vI$ |
| Scale, rotate | $uI$ | $R_p(a_p,b_p)$ |
| Rotate, scale | $R_q(a_q,b_q)$ | $vI$ |
| Rotate, rotate | $R_q(a_q,b_q)$ | $R_p(a_p,b_p)$ |

For example, take $u=2$, $R_p(18,1)$ and $\delta_p=7$ on the
97/79 pair. The joint operation and its two reductions give

$$
K=\begin{pmatrix}3494&7275\\2134&3494\end{pmatrix},\qquad
K\binom{14}{15}=\binom{4781}{5656}\pmod{7663}.
$$

The result reduces to $(28,30)$ modulo 97 and $(41,47)$ modulo 79.
Exchanging the curves reorders these two local results and leaves
the joint ticks unchanged.

### Convert between the two mixed coordinate pairs and the rows

Given the ticks, reduce $(c,d)$ to $(c_r,d_r)$ at each $r=q,p$.
On a nonzero column put $n_r=c_r^2-\delta_r d_r^2$ and choose
$s_r=c_r$ if $c_r\ne0$, otherwise $s_r=d_r$. The forward formula is

$$
x_r=\frac{c_r^2+\delta_r d_r^2}{n_r},\qquad
y_r=\frac{2c_rd_r}{n_r},\qquad
w_r=x_r+y_r j_r,\quad j_r^2=\delta_r.
$$

Send the rectangle to $((s_q,w_p),(w_q,s_p))$. To invert, reunite
each scale with the direction of the **same prime**, then use

$$
(c_r,d_r)=
\begin{cases}
(s_r,s_r y_r/(1+x_r)) & x_r\ne-1,\\
(0,s_r) & x_r=-1.
\end{cases}
\qquad
\binom c d=e_q\binom{c_q}{d_q}+e_p\binom{c_p}{d_p}\pmod M.
$$

Finally apply $L_G$ to each tick. For $(14,15)$ the mixed pairs are
$(14,32+41j_p)$ and $(45+77j_q,14)$ with $\delta_q=\delta_p=7$.
This coordinate conversion requires scalar inputs. The preceding
matrix update can operate on unlabelled points.

### Reflect a column without extracting its labels

The sum-preserving reflection above fixes $X+Y$ and negates
$X+[\delta]Y$. Substituting those values into the inverse gives

$$
\binom{X'}{Y'}=
\frac{1}{\delta-1}
\begin{pmatrix}\delta+1&2\delta\\-2&-(\delta+1)\end{pmatrix}
\binom X Y.
$$

The matrix squares to $I$ and has determinant $-1$. To reflect only
the B column, use it for $M_p$ and set $M_q=I$ in the CRT update.
At order 79 this takes $(14,15)$ to $(1,28)$, whereas $J$ gives
$(15,14)$.

## Row rotation and pairing targets

The row swap $J$ reverses the direction of a 120-degree turn. To see
the turn, write the rows in a formal Eisenstein basis $C+\omega D$.
Multiplication by $\omega$ gives

$$
W=\begin{pmatrix}0&-1\\1&-1\end{pmatrix},
\qquad W(C,D)=(-D,C-D),\qquad W^3=I,\quad JWJ=W^{-1}.
$$

The preserved form on the ticks is $c^2-cd+d^2$. It splits over
both scalar fields since each contains cube roots of unity. This
distinguishes $W$ from the nonsplit norm-one rotations $T_r$ above.
Exchanging just the B entries conjugates the turn to its inverse
in B alone. Exchanging whole columns with their marks commutes
with the simultaneous turn.

**When does this rotate a single curve point?** Let
$\Phi=(\phi_{E_p},\phi_{E_q}^2)$ be the common CM turn and store
$L(C)=(C,-\Phi C)$. Since $I+\Phi+\Phi^2=0$,

$$
W L(C)=(\Phi C,C+\Phi C)=(\Phi C,-\Phi^2 C)=L(\Phi C).
$$

The second row supplies the orientation. For arbitrary $D$, the first
output is $-D$ and agrees with $\Phi C$ exactly when $D=-\Phi C$.

### Project the rectangle

Fix second-line pairing marks $Q_A,Q_B$ with primitive pairing values
$u=\langle A,Q_A\rangle_q$ and $v=\langle B,Q_B\rangle_p$, where the pairing subscripts
denote subgroup orders. The embedding degrees are $k=\operatorname{ord}_q(p)$
and $\ell=\operatorname{ord}_p(q)$.

| | A column | B column |
|---|---|---|
| Target | $\mu_q\subset\mathbb F_{p^k}^\times$ | $\mu_p\subset\mathbb F_{q^\ell}^\times$ |
| Input rows $C,D$ | $(u^c,u^d)$ | $(v^c,v^d)$ |
| After $W$ | $(u^{-d},u^{c-d})$ | $(v^{-d},v^{c-d})$ |

In either column bilinearity carries the entire turn to
$(X,Y)\mapsto(Y^{-1},XY^{-1})$. Its determinant is one over the
integers, so the same formula permutes pairs of **all** nonzero
field elements and commutes with Frobenius. In general a matrix
acting on the order-$q$ image needs determinant coprime to $p^k-1$
to permute the whole A tower. The worked mixed matrix $K$ fails
this test in both towers. [Note 227](notes/227_cover-tower-action.md)
gives a lift that fixes the complementary factors.

Multiplication of two projected rows adds their ticks. To obtain
$u^{cd}$ by bilinearity one needs inputs such as $[c]A$ and
$[d]Q_A$. The second base point $[d]A$ does not supply that second-line
input. See the [toy pairings](notes/225_toy-pairings.md).

### Can the harmonics of a scalar separate its summands?

Suppose only the combined tick $s=x+ab\pmod M$ survives. Here $x$
is a scalar. The two target readings at frequencies $j,k$ are

$$
(u^{js},v^{ks})=(u^{jx}u^{jab},v^{kx}v^{kab}).
$$

They depend only on $s$. Even all frequencies together cannot
distinguish $(x,a,b)$ from $(x+tb,a-t,b)$ for any tick $t$.
For example $5+14\cdot15=20+13\cdot15=215$. Both decompositions
give the same residues $(21,57)$ modulo $(97,79)$.

If $b$ is known and $a$ is unrestricted, the possible values of $x$
form exactly the class $x\equiv s\pmod{\gcd(b,M)}$, since the
multiples of $b$ are precisely the multiples of that gcd. With
$b=15$ every tick is possible. With $b=79$ the B column retains
$x\bmod79$ because the product vanishes there. This statement
assumes the scalar $s$ is available. A pairing value represents its
exponent implicitly.

If the product contribution was retained separately, subtracting it
in tick coordinates or dividing it out in the pairing targets isolates
the corresponding representation of $x$. A single combined row has
lost that decomposition. [Check the scalar examples](notes/231_code/harmonics.py).

### Follow the scalar through a transposition

For this calculation let $a,b$ be arbitrary ticks. Put $h=ab$ and
$s=x+h$. The worked rectangle supplies the factors $a=c=14$ and
$b=d=15$. Distinguish **two different pairs of rows**:

| Input ticks | Sum | Difference | Second output of $W$ |
|---|---:|---:|---:|
| Factors $(14,15)$ | 29 | $-1$ | $-1$ |
| Total and product $(215,210)$ | 425 | 5 | 5 |

In the first row the product is 210. Forming the second row requires
that product separately as well as the total. Permuting the first pair
preserves its product and cannot supply the additional input 215.

For any ordered ticks $(s,h)$ use $\Sigma=s+h$ and $\Delta=s-h$.
Since $M$ is odd, $s=(\Sigma+\Delta)/2$ and
$h=(\Sigma-\Delta)/2$ modulo $M$. The second register of $W$ reads
$\Delta$. To track the effect of a permutation **before** that turn,
put $\epsilon=e_q-e_p$.

| Input to the turn | Second output tick | Residues in A, B order for $(215,210)$ | Tick modulo 7663 |
|---|---|---|---:|
| Original | $\Delta$ | $(5,5)$ | 5 |
| Swap B entries | $\epsilon\Delta$ | $(5,-5)$ | 1654 |
| Swap A entries | $-\epsilon\Delta$ | $(-5,5)$ | 6009 |
| Swap both rows | $-\Delta$ | $(-5,-5)$ | 7658 |

All four preserve $\Sigma$ and $sh$, so
$\Delta^2=\Sigma^2-4sh$ is invariant. Here $sh$ is the product of
the **second** pair, distinct from $h=ab$. The four outputs are the
four roots of $z^2=25\pmod{7663}$. They describe independent local
signs of one difference. They do not give four independent equations
for the original factors.

**Changing the reference.** Translating both inputs by $t$ preserves
$\Delta$. Changing the mark to $G'=[v]G$ for a unit $v$ rescales the labels
of the same physical rows by $v^{-1}$. For example the displacement
$[5]G$ has label $3834$ relative to $[2]G$, since $2\cdot3834\equiv5$
modulo 7663. A numerical distance in ticks must specify its mark.

For $h=ab$, distinguish keeping the product row from recomputing it.
The fixed row $[h]G$ has new label $h'=v^{-1}h$. The fixed factor
rows have new labels $a'=v^{-1}a$ and $b'=v^{-1}b$, so their product
under the new mark has label $a'b'=v^{-2}h$. With $s'=v^{-1}s$ and
$x'=v^{-1}x$, the original decomposition $s=x+ab$ therefore becomes
$s'=x'+h'=x'+v a'b'$ for the same point rows.

### Lift, rotate and measure the displacement

Keep the total tick $s=x+ab$ and the reference tick $h=ab$ separately.
Choose integer representatives. Use the two **row labels** as coefficients
of $z=s+\omega h$ and mark the diagonal direction $v=1+\omega$.
These are auxiliary lattice coordinates, distinct from a single address
modulo the common-cover period $L$.

1. **Lift** the two ticks to $(z,v)$.
2. **Rotate** both limbs by $\omega$. They become
   $(-h+(s-h)\omega,-1)$, so the reference is horizontal.
3. **Lower** by taking the oriented area in lattice units.
   The determinant of the rotated coefficient vectors is $s-h$.

The [Hurwitz readings](notes/82_oriented-metrics.md) implement this
measurement directly. With $z'=\omega z$ and $v'=\omega v$, put
$h_\pm=N_H(z'\mp v'i)$, so $h_+$ uses the minus sign. Then

$$
\frac{h_+-h_-}{2}
=\det\begin{pmatrix}-h&-1\\s-h&0\end{pmatrix}
=s-h\equiv x\pmod M.
$$

The reference has length one. The Euclidean distance to the diagonal
line is $\sqrt{3}\,|s-h|/2$ for the chosen lift. Exchanging the two
ticks reverses the signed reading. Changing representatives changes
the integer reading by a multiple of $M$. For a shortest distance
in ticks, take the absolute value of the centered residue modulo $M$.

| Total $s$ | Reference $h$ | $h_-$ | $h_+$ | Signed ticks |
|---:|---:|---:|---:|---:|
| 215 | 210 | 45171 | 45181 | 5 |
| 215 | 195 | 42306 | 42346 | 20 |

The scalar readout uses the lift of the **labels**. Applying $W$ to
the two point rows instead gives $[s-h]G$ in the second register.
With pairing values it gives $(u^{s-h},v^{s-h})$. Neither operation
supplies the two integer limbs used above. Applying the same metric
to lifted affine coordinates measures their determinant, which has
no established identification with the tick difference.

**Test on the actual points.** Let $H(P)$ be the
[four squared lengths](notes/229_four-readings.md) of the canonical
affine coordinate lift. For each of the following rows, subtract the
reference point row from the total point row before measuring.

| Total | Reference | Difference tick | A point | B point |
|---:|---:|---:|---|---|
| 215 | 210 | 5 | $(32,67)$ | $(57,92)$ |
| 215 | 5582 | 2296 | $(54,39)$ | $(57,92)$ |

The A points both have $H=(15,29,43,27)$ and the B points coincide.
Thus even both full affine profiles of the difference together cannot
determine its signed tick or its shortest tick distance. The two
distances are 5 and 2296. There is also a test **before** subtraction. Keep the total at
215 and use the colliding ticks 5 and 2296 as the two possible
references. Both ordered input profiles now agree, yet the centered
differences are 210 and $-2081$. The full signed points remain distinct.
An additional measurement, such as the trace in note 229, changes the
available data.

### What can cross the columns?

The cover swap carries both towers and their marks along. A
homomorphism between their multiplicative groups has a different
constraint. Every map from the A tower to the B tower kills $\mu_q$,
since $q$ does not divide $q^\ell-1$. The reverse kills $\mu_p$.
Consequently the [rotation mixing the cubic components of known
scalar units](notes/228_twin-rotation.md) cannot be implemented by
such a transfer of the pairing images. The row turn above uses only
operations within each column.

## Worked example

Take $E_p:y^2=x^3+3$ over field 79 and $E_q:y^2=x^3+5$ over field 97.
Use $A=(50,5)$, $B=(1,43)$, $c=14$, $d=15$ and $\delta=7$, a
nonsquare in both scalar fields. Here $M=7663$, $e_q=5530$ and
$e_p=2134$. The four clocks repeat together after 9,563,424 steps.

| Row | Common tick | Residues (97, 79) | On $E_p$ | On $E_q$ |
|---|---:|---|---|---|
| $G$ | 1 | (1, 1) | (50, 5) | (1, 43) |
| $C$ | 14 | (14, 14) | (25, 67) | (5, 79) |
| $D$ | 15 | (15, 15) | (53, 53) | (75, 67) |
| $S=C+D$ | 29 | (29, 29) | (21, 10) | (16, 67) |
| $U=C-D$ | 7662 | (96, 78) | (50, 74) | (1, 54) |
| $T=C+[7]D$ | 119 | (22, 40) | (41, 73) | (37, 11) |
| $C\star_G D$ | 210 | (16, 52) | (74, 6) | (69, 13) |
| First diagonal | 2148 | (14, 15) | (25, 67) | (75, 67) |
| Second diagonal | 5544 | (15, 14) | (53, 53) | (5, 79) |

The relative multiplier $6022$ has residues $(8,18)$ and sends $C$
to $D$. The column norms are $(76,43)$. Reflecting only the B column
takes its scalar pair from $(14,15)$ to $(1,28)$, keeping sum 29 and
norm 43 modulo 79. Exchanging the B entries instead gives $(15,14)$,
which preserves their product but changes their norm.

### The same example after projection

The embedding degrees are 16 and 13. One turn sends $(14,15)$ to
$(-15,-1)$, so the new rows are $-D$ and $U$ from the table.
Their projected columns are $(u^{-15},u^{-1})$ and $(v^{-15},v^{-1})$.

Simultaneous target Frobenius sends $(u^c,v^c)$ to
$(u^{79c},v^{97c})$. Its common multiplier is
$176\equiv2^{255}\pmod{7663}$, of order 208. On the marked 624-step
doubling walk either base-field pairing trace distinguishes the
three step classes modulo 3. Together with the two $y$ readings,
which distinguish steps modulo 208, it identifies the step.
[Note 226](notes/226_projected-fields.md) verifies this for the chosen
marks. The step index counts doublings of the initial row.

## Checks

Run the example from the repository root. The [cover](draft/cover.py)
projects known ticks and [PointAction](draft/point_action.py) checks
a supplied product witness.

```python
from math import lcm
from draft import Eis, PointAction, SeededWalk

cover = SeededWalk(3).cover
G = cover.marks
pair = cover.pair
M = cover.modulus
c, d = 14, 15

def row(k):
    return cover.points(Eis(k))

C, D = row(c), row(d)
assert (C, D) == (((25, 67), (5, 79)), ((53, 53), (75, 67)))
assert pair.add(C, D) == row(29)
assert pair.act(Eis(d * pow(c, -1, M) % M), C) == D
assert pair.add(C, pair.act(Eis(7), D)) == row(119)
assert cover.swapped().points(Eis(c)) == C[::-1]
assert lcm(78, 96, 97, 79) == 9_563_424

X, Y = (C[0], D[1]), (D[0], C[1])
i, j = cover.scalar_tick(c, d), cover.scalar_tick(d, c)
assert (i, j) == (2148, 5544)
assert (row(i), row(j)) == (X, Y)
assert pair.add(X, Y) == pair.add(C, D)
assert (i * j) % M == (c * d) % M == 210
for left, right, tick in ((C, D, c), (X, Y, i)):
    P = PointAction(pair, G, left)
    Q = PointAction(pair, G, right)
    assert P.product(Q, witness=Eis(tick)).image == row(210)

# Exchange the B entries using the cover projectors.
pi = cover.pi
assert cover.points(pi*c + (1-pi)*d) == X
assert cover.points((1-pi)*c + pi*d) == Y

# Apply the mixed action directly to paired points.
def combine(u, v, left, right):
    return pair.add(pair.act(Eis(u), left), pair.act(Eis(v), right))

K = ((3494, 7275), (2134, 3494))
moved = tuple(combine(u, v, C, D) for u, v in K)
assert moved == (row(4781), row(5656))

def turn(X, Y):
    return combine(0, -1, X, Y), combine(1, -1, X, Y)

assert turn(C, D) == (row(-15), row(-1))
assert turn(*turn(*turn(C, D))) == (C, D)
assert turn(D, C)[::-1] == turn(*turn(C, D))
assert pow(2, 255, M) == cover.scalar_tick(79, 97) == 176

inv2 = pow(2, -1, 97)
inverse = ((cover.scalar_tick(inv2, 18), cover.scalar_tick(0, -7)),
           (cover.scalar_tick(0, -1), cover.scalar_tick(inv2, 18)))
assert tuple(combine(u, v, *moved) for u, v in inverse) == (C, D)
```

The following checks exercise the quadratic actions, the cover swap,
the four product orbits and the sum projection on the toy models.

```sh
python3 -Werror -m notes.204_code.actions
python3 -Werror -m notes.206_code.swap
python3 -Werror -m notes.207_code.rectangle
python3 -Werror -m notes.208_code.sums
python3 -Werror -m notes.209_code.factors
```

Check the pairing targets, tower lifts and row rotation separately.

```sh
python3 -Werror -m notes.225_code.pairings
python3 -Werror -m notes.226_code.projected
python3 -Werror -m notes.227_code.towers
python3 -Werror -m notes.228_code.rotation
python3 -Werror -m notes.231_code.harmonics
```
