# The tangent and the six orientations of a torsion reading

Run [the coordinate example](101_code/tangent.py) without a reference walk.

```sh
python3 -m notes.101_code.tangent --example
```

Omit `--example` for the exhaustive checks. Use the [note 100](100_torsion-components.md)
curves $E_b:y^2=x^3+b$ over a split prime field with $p>3$ and full
prime order $N\ge7$, $p\nmid N$. Write $c=c_1$, $d=d_1$ for the two
coefficients lost under the field traces. For $P=(x,y)$ let
$t=m(P,P)$ be its tangent slope. Then

$$
c=1-3b/y^2,\qquad d=-2y/x^2=-3/t,\qquad (c(O),d(O))=(1,0).
$$

No affine point has $x=0$ or $y=0$ under these hypotheses. The two
local readings $c(P),d(P)$ must be distinguished from their sums along
a path. Only the latter depend on the history of the motion.

## Recovering the six sheets

Eliminate the coordinates using $c+2=3x^3/y^2$. For affine inputs,

$$
\boxed{x=\frac{12}{(c+2)d^2},\qquad y=-\frac{72}{(c+2)^2 d^3}},\qquad
b d^6=\frac{1728(1-c)}{(c+2)^4}.
$$

The transformations $P\mapsto -P$ and $P\mapsto\phi P=(\beta x,y)$
leave $c$ fixed and send $d$ to $-d$ and $\beta d$ respectively. Each
rational affine fiber therefore has six distinct orientations, precisely
$d\cdot\{\pm1,\pm\beta,\pm\beta^2\}$. The equation for $d^6$ rules
out any additional ones. A single branch bit would distinguish the two
signs after fixing the CM representative.

On $E_3/\mathbb F_{79}$ the 97 points give 17 distinct values of $c$
including $O$, 55 of $d$, and 97 of the pair. For $Q=(25,67)$ and
$P=4Q=(39,25)$ the readings are $c=70$, $d=37$, $t=17$.

## A normalization computable from c alone

Scale by $(x,y)\mapsto (d^2x,d^3y)$, mapping $E_b$ to $E_{b_*}$.
All six choices of the original point give the **same** model and point

$$
b_*=\frac{1728(1-c)}{(c+2)^4},\qquad
P_*=\left(\frac{12}{c+2},\frac{-72}{(c+2)^2}\right).
$$

The scaled point has readings $(c,1)$ and tangent $-3$. These formulas
do not take a sixth root. The supplied $c$ must be an attainable affine
value. The code checks that $b_*/b$ is a sixth power. The model has the
same group order by the scaling isomorphism.

Every slope scales by $d$, so the [binary slope primitive](97_chord-telescoping.md)
scales by $d$ as well. Thus

$$
\boxed{h(c)=Z_{E_{b_*}}(P_*)=d(P)Z_{E_b}(P).}
$$

Given $c$ and the group parameters, this costs $O(\log N)$ field and
group operations with no calibration. For $c=70$ the normalized model
has $b_*=35$ and $P_*=(66,34)$. We get $h(70)=71$. Restoring the
original orientation gives $Z(P)=71/37=19$ in the field.

Scaling commutes with multiplication by any supplied integer $k$.
Read $[k]P_*$ in its own model to get

$$
\left(c([k]P),\frac{d([k]P)}{d(P)}\right).
$$

Thus the projected destination and the factor transporting the original
orientation are computable in $O(\log p+\log(1+|k|))$ field and group
operations, including the validity check. This is a forward evaluation.
No unknown step count is recovered.

## Doubling directly on the projected coordinate

From the tangent law,

$$
\frac{x(2P)}x=\frac{3c-2}{4},\qquad
\frac{y(2P)}y=\frac{4-3c^2}{8}.
$$

Consequently doubling takes $(c,d)$ to $(f(c),M(c)d)$ with

$$
f(c)=1-\frac{64(1-c)}{(4-3c^2)^2},\qquad
M(c)=\frac{2(4-3c^2)}{(3c-2)^2}.
$$

Since $Z(2P)=2Z(P)-3/d$, the update for $h$ is affine.

$$
\boxed{h(f(c))=M(c)\,[2h(c)-3].}
$$

For $\tau=1-\phi$ the [toolkit map](../draft/curve.py) similarly gives

$$
\begin{aligned}
f_\tau(c)&=1+\frac{3(1-c)(c+2)^2}{(3c-2)^2},\\
M_\tau(c)&=\frac{(1-\beta)(3c-2)(c+2)}{3(2-c)^2},\\
h(f_\tau(c))&=M_\tau(c)\left[(1-\beta^2)h(c)-
\frac{12}{(1-\beta)(c+2)}\right].
\end{aligned}
$$

The last identity uses $\tau P=P-\phi P$, $Z(\phi P)=\beta^2Z(P)$,
and the slope through $P,-\phi P$. All denominators here are nonzero
on the affine sample under the hypotheses. Doubling and $\tau$ permute
the nonidentity points. The script verifies both orders of composition.

### One full return in the projected coordinates

Starting at $4Q$, the following rows use only the rational updates.
The last column is the multiplier relative to the initial orientation.

| Doublings | $c$ | $d$ | $h$ | Multiplier |
|---:|---:|---:|---:|---:|
| 0 | 70 | 37 | 71 | 1 |
| 1 | 78 | 73 | 65 | 34 |
| 2 | 31 | 9 | 7 | 28 |
| 3 | 49 | 45 | 55 | 61 |
| 4 | 57 | 69 | 64 | 4 |
| 5 | 25 | 50 | 7 | 59 |
| 6 | 75 | 8 | 46 | 60 |
| 7 | 72 | 48 | 60 | 44 |
| 8 | 70 | 19 | 71 | 24 |

At the [eight-doubling return](99_doubling-and-cm.md), $[256]=-\phi$
on this group. The projected state returns and $d$ has changed by
$24=-\beta$. Composing the affine updates gives $h\mapsto61h+6$.
The fixed-point equation $h=61h+6$ recovers $71$ without an initial
value of $h$. This agrees with the independent binary calculation.
A general return can be long or have linear coefficient one, so it
does not establish a uniform running time. Normalization avoids that
dependence on the return length.

## Why fixed addition differs

For $+Q$, the projected successor depends on the original orientation.
Here is the entire fiber above $c=70$.

| Incoming $d$ | 18 | 19 | 37 | 42 | 60 | 61 |
|---|---:|---:|---:|---:|---:|---:|
| $c(P+Q)$ | 25 | 60 | 36 | 78 | 49 | 67 |

The normalization carries $Q$ to $(d^2x_Q,d^3y_Q)$ as well. This
transported anchor depends on $d$. Rotating just the starting point
therefore differs from rotating the whole marked walk.

There is a differential identity worth keeping separate from discrete
summation. With $D x=2y$ and $D y=3x^2$, the invariant derivation on
the curve gives

$$
c=-D(x/y),\qquad d=D(1/x).
$$

These derivatives extend at $O$ with values 1 and 0. A difference
under $P\mapsto P+Q$ is another operator. The naive reciprocal-slope
candidate $-3/m(A,B)$, extended by zero at zero and vertical slopes,
fails the cocycle test of note 97 with defect 52 at $(Q,Q,2Q)$.
All four slopes in this test are nonzero. Taking reciprocals therefore
does not transfer the binary slope summation law.

## Accumulating the two readings

For prefixes of lengths $0$ through $N-1$ starting at $O$ with a fixed
step, compare $(\sum c,\sum d)$ before and after subtracting length
times the mean. A full period on the marked cycle contributes $(55,0)$.
At $4Q$ the **local** pair is $(70,37)$ and the **four-edge sum** is
$(68,75)$.

| Observation | Marked cycle | Sum of distinct counts over 21 models |
|---|---:|---:|
| Positions tested | 97 | 1,881 |
| Local pair | 97 | 1,881 |
| Raw prefix pair | 97 | 1,863 |
| Centered prefix pair | 94 | 1,864 |

The raw pair distinguished all tested prefix lengths on 12 models and
the centered pair on 11. The [five coefficients](100_torsion-components.md)
retained more path information in this test. The code also checks
multiplication on every affine fiber for all 97 scalars on the marked
curve and eight scalar controls per fiber on the other models.

The projection has a genuine short update for multiplication and for
the scaled slope primitive. Evaluating arbitrary additive prefixes of
$c,d$ from endpoints without a walk or a table remains open here.
