# Three marks for a jet tangent calibration

[Toolkit](../draft/tangent_calibration.py) · [Checks](195_code/calibration.py) ·
[Period observations](194_period-observations.md) · [Retained lifts](174_straight-lines.md)

## What is measured?

Use a fixed curve $y^2=x^3+b$ over a prime field of characteristic $p>3$,
with group order prime to $p$. At level one let $T_d(P)$ denote the jet
tangent on the model with coefficient $[b]+pd$ modulo $p^2$, where
brackets denote Teichmüller representatives. Suppose an instrument supplies

$$r(P)=c+sT_d(P),\qquad s\ne0.$$

Here $c$ is its zero reading, $s$ is the signed gain and $d$ selects the
lifted curve. The experiment uses synthetic readings from a single fixed
instrument. The observed points are marked and ordered. A point by itself
does not supply an independent instrument reading.

## A plane visible from the base point

Set $u=1+pd/(6b)$ modulo $p^2$. Then $u^6[b]=[b]+pd$.
The model isomorphism $(X,Y)\mapsto(u^2X,u^3Y)$ reduces to the identity,
so it carries the unique prime-to-$p$ torsion lift to the new torsion lift.
Its x digit changes by $dx/(3b)$. Dividing by $2y$ gives

$$T_d(P)=T_0(P)+dH(P),\qquad H(P)=x/(6by).$$

This holds in the finite chart $y\ne0$. Three marked readings give the
linear system with rows $(T_0,H,1)$ and unknowns $(s,sd,c)$. The determinant
is twice the signed area of the observation triangle in this plane modulo
$p$. If it is nonzero, solve once and divide the second coefficient by the
first, rejecting zero gain. A fourth mark tests the prediction.

Negation reverses both coordinates and the cubic rotation multiplies both
by $β$. One sixfold orbit therefore lies on one line through the origin.
For marks $P,-P,Q$ the determinant is nonzero precisely when the two
vectors for $P,Q$ are independent. In that case
$c=(r(P)+r(-P))/2$. The half-difference gives the oriented reading.
A second orbit can still have the same direction. Test the determinant.

## A complete seven-element example

Use $y^2=x^3+3$ over $\mathbb F_7$ with $G=(1,2)$. Generate readings
with $s=-2,d=1,c=1$ and withhold these parameters from the fit.

| Mark | Point | $T_0$ | $H$ | Reading | Frames left |
|---|---|---:|---:|---:|---:|
| $G$ | (1,2) | 4 | 1 | 5 | 42 |
| $2G$ | (6,3) | 6 | 4 | 2 | 6 |
| $4G$ | (4,5) | 5 | 3 | 6 | 1 |

The determinant is $2·2-3·1=1$. The solution is $(s,sd,c)=(5,5,1)$,
so $d=1$. Exhaustive enumeration starts with $6·7·7=294$ frames.
All nine remaining marks agree. The residual freedom over the integers
is real. Both 5 and −2 give the same field gain. If each parameter is
known in advance to be an integer in $[-3,3]$, the unique answer is
$(-2,1,1)$. Without that bound centering is a convention. For rational
parameters with numerator magnitude at most $A$ and positive denominator
at most $B$ invertible modulo $p$, $2AB<p$ suffices for uniqueness if a
solution exists, by cross multiplication. Reversing every input mark and
negating the gain leaves all readings unchanged if signs are unmarked.

## Controls

| Field | Nonzero starts | Distinct $T_0/H$ | Full rank $P,-P,2P$ | Full rank $P,2P,4P$ |
|---|---:|---:|---:|---:|
| 13 | 6 | 1 | 0 | 0 |
| 7 | 12 | 2 | 12 | 12 |
| 79 | 96 | 15 | 96 | 96 |
| 97 | 78 | 13 | 78 | 78 |

Over 13, $T_0=2H$ everywhere on the six finite points. Only $s(2+d)$
and $c$ can be measured. The same synthetic experiment leaves 12 frames
even after all six observations. Over 79 the 16 sixfold orbits give only
15 directions. These counts concern the specific models and marks tested.

Run `python3 -Werror -m notes.195_code.calibration`. The test checks every
model offset on each finite point and both triples for every start.
Enumeration is a test oracle. Fitting uses three level-one projections
and constant-size field arithmetic. The fit calibrates a tangent instrument
on one curve. It supplies no missing companion observation or visit index.
