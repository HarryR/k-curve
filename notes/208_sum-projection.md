# What remains after adding the two rows?

[Point rectangle](207_point-rectangle.md) · [Checks](208_code/sums.py)

Let $A,B$ have prime orders $q,p$ respectively. Form the two rows
$C=([c]A,[c]B)$ and $D=([d]A,[d]B)$. Adding gives
$S=C+D=([c+d]A,[c+d]B)$. On the full additive space the kernel is
$(U,-U)$ for any paired point $U$. Thus each sum has exactly $pq$
ordered decompositions if identity entries are allowed. On a specified
multiplicative orbit the count can be much smaller.

## One multiplication gives the sum and its missing coordinate

Work on one column at order $r$, with mark $G$ and $j^2=\delta$ a
nonsquare in the scalar field. Write $X=[c]G$, $Y=[d]G$. Then

$$(1+j)(c+dj)=(c+\delta d)+(c+d)j=t+sj.$$

Thus the ordinary sum is the second coordinate of a quadratic
multiplication from [note 204](204_signed-products.md). The other
coordinate is a weighted sum. Both can be computed on points and
inverted on points.

$$S_G=X+Y,\qquad T_G=X+[\delta]Y,\qquad
Y=[(\delta-1)^{-1}](T_G-S_G),\quad X=S_G-Y.$$

Inverses use the point order. The multiplier has norm $1-\delta$,
so it belongs to the full extension units and generally changes the
norm. With $\delta=1$ the split algebra instead has two evaluations
$c+d,c-d$. These recover the two inputs by halving their sum and
difference. Multiplication by $1+j$ in that split algebra loses the
second evaluation since $1+j$ is a zero divisor.

## Restricting to an orbit

- **Scale action.** On a fixed nonzero column orbit of direction
  $[c:d]$, the sums are $[u](X+Y)$ for $u\ne0$. When $X+Y\ne O$
  each sum occurs once. If $X+Y=O$ all $r-1$ states give the identity.
- **Norm-one action.** Fix the nonzero scalar norm $n=c^2-\delta d^2$.
  By multiplicativity, $t^2-\delta s^2=(1-\delta)n$. For any given
  sum $s$, there are zero, one or two choices of $t$. If two exist,
  they are opposite. On actual points the reflection fixes $S_G$,
  negates $T_G$ and applies the inverse above. It exchanges the two
  sources without requiring numerical scalar labels. It fixes exactly
  the states with $T_G=O$.

For $z=c+dj$, this reflection is $z\mapsto
-\frac{1-j}{1+j}\bar z$. Indeed it sends $t+sj$ to $-t+sj$.
The prefactor has norm one. This is conjugation in the quadratic
**scalar** extension, independent of the Eisenstein cover swap.

The counts describe fibres, not an algorithm for finding the first
source from a sum alone. The reflection starts with one source.
Likewise $n$ is a scalar invariant in the proof, not a numerical
reading supplied automatically by the two points.

## The 97/79 rectangle

For $c=14,d=15,\delta=7$, the sum has tick 29 and the weighted
sum has tick 119. The marks are from note 203.

| Column | Order | $S_G$ | $T_G$ | Norm | Reflected scalar pair |
|---|---:|---|---|---:|---|
| A | 97 | (21,10) | (41,73) | 76 | (86,40) |
| B | 79 | (16,67) | (37,11) | 43 | (1,28) |

For instance $1+28=14+15$ and $1-7\cdot28^2\equiv43\pmod{79}$.
The B reflection pairs these two different decompositions of the same
sum. Holding the A column fixed gives two rectangles on the same
mixed orbit with the same paired sum.

| Orbit in A,B order | States | Distinct paired sums | Number of states per attained sum |
|---|---:|---:|---|
| Scale, scale | 7488 | 7488 | 1 everywhere |
| Scale, rotate | 7680 | 3840 | 2 everywhere |
| Rotate, scale | 7644 | 3900 | 1 at 156 sums, 2 at 3744 |
| Rotate, rotate | 7840 | 2000 | 2 at 80 sums, 4 at 1920 |

Run `python3 -Werror -m notes.208_code.sums`. The check tests the
inverse on every ordered point pair of each toy group, including zero
entries, then counts the four product orbits by their local fibres.
