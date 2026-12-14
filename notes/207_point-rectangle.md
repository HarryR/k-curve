# Transposing the point rectangle

[Checks](207_code/rectangle.py) · [Signed products](204_signed-products.md) ·
[Cover swap](206_cover-swap.md) · [Scale and direction](200_three-laws.md)

Let $A$ have order $q$ over field $p$ and $B$ have order $p$ over
field $q$. Two known integers give the rectangle

$$
\begin{pmatrix} C_A & C_B \\ D_A & D_B \end{pmatrix}
=\begin{pmatrix} [c]A & [c]B \\ [d]A & [d]B \end{pmatrix}.
$$

Read it by rows for two positions on the common cover. Read it by
columns for two pairs of points of equal order. These are precisely
the registers needed in note 204. The two marks define the coordinate
axes. No pairing or independent hidden measurement is required.

## Which permutations act?

At order $r$ choose a nonsquare $\delta_r$. Write
$S_r=\mathbb F_r^\times$ and
$T_r=\{a+bj:j^2=\delta_r,\ a^2-\delta_r b^2=1\}$.
Both act on a column $(X,Y)$ of points of order dividing $r$.

$$
S_r(u):(X,Y)\mapsto([u]X,[u]Y),\qquad
T_r(a,b):(X,Y)\mapsto([a]X+[\delta_r b]Y,[b]X+[a]Y).
$$

The minus action scales the column. The plus action mixes its rows.
In marked scalar coordinates the first preserves the direction $[c:d]$,
the second the norm $c^2-\delta_r d^2$. These are complete orbit
invariants on nonzero columns. Two vectors on the same line differ
by a unique nonzero scalar. Two nonzero quadratic elements of equal
norm have a unique norm-one ratio. These statements include a zero
entry in either row. A column of two identities is fixed by everything.

For two nonzero columns the action of each product is free. Thus the
orbit of a fixed rectangle is in bijection with the acting group.
The following table is in **point order**, first $q$ then $p$.

| Action | Fixed data at q | Fixed data at p | Orbit size | 97 / 79 |
|---|---|---|---|---:|
| $S_q\times S_p$ | direction | direction | $(q-1)(p-1)$ | 7488 |
| $S_q\times T_p$ | direction | norm | $(q-1)(p+1)$ | 7680 |
| $T_q\times S_p$ | norm | direction | $(q+1)(p-1)$ | 7644 |
| $T_q\times T_p$ | norm | norm | $(q+1)(p+1)$ | 7840 |

A single repeated command need not visit all sites. In row two the
maximum period is $\mathrm{lcm}(96,80)=480$.

## Two meanings of swapping

Let $X=(C_A,D_A)$, $Y=(C_B,D_B)$ and $J(X,Y)=(Y,X)$.
For the second row of the table the exact identity is

$$J(S_q(u)X,T_p(a,b)Y)=(T_p(a,b)Y,S_q(u)X).$$

The group becomes $T_p\times S_q$, still of size 7680. This is
conjugation of the permutation action by the column swap. On common
addresses it is note 206 applied separately to each row.

Keeping the columns fixed and switching the roles of scale and norm-one
rotation gives $T_q\times S_p$, of size 7644. No conjugacy of these
two faithful actions is possible since the group orders differ by
$2(q-p)$. Starting from the same rectangle the two mixed orbits share
exactly four rectangles, obtained by independent signs on the columns.
Indeed a scalar preserving a nonzero quadratic norm has square one.

## One example with actual points

Use the marks of note 203 and $c=14,d=15,\delta_p=\delta_q=7$.
Take $u=2$ at order 97 and $(a,b)=(18,1)$ at order 79.
The latter is admissible because $18^2-7=317\equiv1\pmod{79}$.

| Row | Before on E | Before on F | After on E | After on F | New common tick |
|---|---|---|---|---|---:|
| First | $(25,67)$ | $(5,79)$ | $(31,66)$ | $(55,5)$ | 4781 |
| Second | $(53,53)$ | $(75,67)$ | $(72,56)$ | $(90,70)$ | 5656 |

The scalar columns change from $(14,15)$ to $(28,30)$ modulo 97
and $(41,47)$ modulo 79. The new ticks are their row-wise CRT joins.
The ratio $15/14=30/28=8$ modulo 97 survives. The norm
$14^2-7\cdot15^2=41^2-7\cdot47^2=43$ modulo 79 survives.
The action uses only the four points and the supplied coefficients.
The displayed ticks use the known inputs.

## An exact regrouping of both mixed products

There is a different, set-theoretic answer if the goal is to represent
**all** rectangles with two nonzero columns. For each scalar column
$z_r=c+dj$ keep $s_r=c$ if $c\ne0$ modulo $r$, otherwise $s_r=d$.
Keep also $w_r=z_r/\bar z_r$. Then

$$
(z_q,z_p)\longleftrightarrow
\underbrace{(s_q,w_p)}_{(q-1)(p+1)}
\quad,\quad
\underbrace{(w_q,s_p)}_{(q+1)(p-1)}.
$$

For $w_r=x+yj\ne-1$, recover $z_r=s_r(1+jy/(1+x))$.
For $w_r=-1$ recover $z_r=s_r j$. Recombine the two real coefficients
by CRT and likewise the two j coefficients. This uses a chosen basis
and scale convention. It is a bijection of sets, with the multiplication
correction from note 200. The mixed products **together** have precisely
$(q^2-1)(p^2-1)$ states. Simply composing their point actions reaches
only a quarter of those states from one rectangle, because of the four
shared signs. Direction extraction here uses the supplied scalar
coordinates. The point action above needs no such extraction.

Run `python3 -Werror -m notes.207_code.rectangle` to check the two local
actions, all four product orbits, their mixed intersection, and the
common-cover swap on the example.
