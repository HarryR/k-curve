# Continued fractions under chord reversal and advance

[Run the experiment](87_code/folds.py) with `python3 -m notes.87_code.folds`.
The distinction that matters is **which vector receives the frame**.
[Note 85](85_branch-and-reversal.md) measured the chord displacement.
Here we measure the two coordinates of $U=P+H$ from
[Note 86](86_centered-chord-chart.md), then separately the homogeneous
column representing $X=x(U)$.

## Branch exchange on the centered vector

The star reflection $F=\sigma_1\tau$ on the signed pair sends $U$ to
$-U$. For the lifted point vector $(u,v)=(\xi(X),\xi(Y))$ this means
$(u,-v)$, so $D$ reverses sign and $(h_-,h_+)$ swaps. The centered
x-only node and its descent address agree on the two branches.

Write $W=[a_0,\ldots,a_{L-1}]$ for the canonical vector CF word and
$s$ for its exact scale. The following rule predicts the reflected
word directly.

1. Negate all digits. The new scale is $(-1)^L s$.
2. If $L\ge2$ and $N(a_1)=4$, use $r=2/a_1$ from the **original**
   word. Restore $a_1$, subtract $r$ from the negated $a_0$ and from
   the negated $a_2$ when present, and reverse the scale sign again.

To see the first rule, let $D_0=\operatorname{diag}(1,-1)$.
For the digit matrix $M(a)$, $M(-a)=-D_0M(a)D_0$.
Hence the fold of the negated word is $(-1)^L D_0 M(W) D_0$.
All denominator ratios negate. The edge test is unchanged and the
norm-three initial ties are closed under negation. The three allowed
norm-four digits in [eis_canon.py](../draft/eis_canon.py) are not.

In the exceptional case, $ra_1=2$. Multiplying the first three digit
matrices after the correction gives minus the uncorrected product.
With only two digits the first column still changes sign. The corrected
denominators at indices 0 and 1 are $1,a_1$ and from index 2 onward
they are the negatives of the uncorrected denominators. At index 2
the ratio is therefore the original canonical ratio, and later ratios
are unchanged from the negated word. This proves admissibility and
explains the extra sign. Length and the **fold determinant** $(-1)^L$
survive both cases. The determinant of the **faithful frame** is the
scale and follows the sign rule above.

The box $[-3,3]^4$ excluding zero supplied 2,400 vectors, including
348 midpoint corrections. The rule also passed 16 centered secp256k1
examples and all 96 finite centers of the order-97 orbit. Of these 96,
30 needed correction.

## Which observation selects a branch?

For the same 47 finite split lines through $(25,67)$ as Note 85,
count a separation when the two observed values differ.

| Observation | Chord displacement | Centered point |
|---|---:|---:|
| CF word | 39 | 47 |
| Exact scale | 45 | 15 |
| Oriented norm pair | 42 | 43 |
| CF length parity | 14 | 0 |

The centered CF word distinguishes the signs whenever $u,v$ are both
nonzero, since the two slopes are opposite and distinct. At $X=0$ the
slope is zero on both sheets. At $Y=0$ the point is fixed. This is a
test of separation given a reading, not a recipe to infer the missing
branch from the x-only projection. The centered word already uses $Y$.

## A fixed chart matrix does not fix a canonical address

Let $M$ be the Eisenstein lift of the chart in Note 86 and take
$v_X=(\xi(X),1)^t$, or $(1,0)^t$ at infinity. Let $A,B,C$ be the folds
of $v_X$, $Mv_X$, and $v_m$ respectively, with $m$ the field slope.
Then $B^{-1}MA$ is upper triangular over the Eisenstein integers.
Its first diagonal entry is the ratio of output to input scale.
For $C^{-1}MA$ the lower-left entry need only be divisible by $\pi$.
The test checks both assertions and exact navigator agreement.

Across all 80 projective inputs at $p=79$ the transported and relifted
words agreed twice. Their length parity agreed 70 times. Thus replacing
the transported representative by the standard field lift usually
changes the CF address even when the field direction is correct.
This count depends on the chosen lift of the chart.

## Successive steps

Index the example from $(22,12)$ by $n$ modulo 97. The reverse branch
lies at $24-n$ since the initial exchanged point occurs at step 24
and $FAF=A^{-1}$. Step 12 is centered infinity. Write $v_n$ for the
centered lift. Every finite edge satisfies

$$
\det(v_n,v_{n+1})=\det(v_{23-n},v_{24-n}).
$$

Reversing the edge and negating the second coordinate each contribute
one minus sign. The oriented shells on the reversed edge occur in
reverse order, with their two components exchanged. For the relative
fold move the determinant is $(-1)^{L_n+L_{n+1}}$.

| Equality between two finite centers | Consecutive edges | All ordered distinct pairs |
|---|---:|---:|
| First CF digit | 6/95 | 750/9,120 |
| Fold determinant | 57/95 | 5,664/9,120 |
| Content ideal | 67/95 | 6,168/9,120 |
| First Hurwitz norm | 3/95 | 276/9,120 |

The comparison omits the two edges touching centered infinity.
The clear structure is reversal symmetry. These frequencies give
little evidence of a conserved first digit, parity or shell under
advance. The all-pairs column is a descriptive baseline on this orbit.
