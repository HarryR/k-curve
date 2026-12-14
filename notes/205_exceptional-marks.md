# Can a mark be exceptional for calibration?

[Checks](205_code/marks.py) · [Exact torus phase](120_exact-phase.md) ·
[Tangent instrument](195_tangent-calibration.md) · [Moving the reference](171_point-actions.md)

There are two different experiments. Keep a measurement on the curve
fixed and change the step of the walk. Or build the measurement itself
from the proposed mark. The first admits an all-or-none test. The
second already has an exceptional six-point orbit on the toy pair.

## A fixed reading cannot pass the six-neighbour test at just one mark

Let $N>6$ be the prime point order and $U$ the six scalar units.
Fix **any** function $f:E\to\mathbb F_N$, including its value at the
identity. For a nonzero mark $R$ set

$$\Delta_R f(P)=\sum_{u\in U}f(P+[u]R)-6f(P).$$

If this is constant for one mark, then for every $c\ne0$,

$$\Delta_{[c]R} f=c^6\Delta_R f.$$

In particular, a nonzero constant response is possible for every
mark or for none. Even invariance of the reading under the units is
unnecessary for this statement.

For the proof only, write $P=[k]R$. Interpolate $f$ as a polynomial in
$k$ of degree at most $N-1$. For a monomial of degree $d\ge6$ the
highest surviving term under the step $[c]R$ is

$$6\binom{d}{6}c^6 k^{d-6}.$$

The six unit powers sum to zero except at multiples of six and the
binomial coefficient is nonzero modulo $N$. Lower input degrees cannot
cancel this leading term. Degrees below six give zero. Hence constant
response is exactly degree at most six, and a nonzero constant response
is exactly degree six. For a unit-invariant reading this leaves only
$a+bk^6$, recovering [note 120](120_exact-phase.md).

More generally the degree of this interpolant is unchanged under
$k\mapsto ck$ for every nonzero $c$. This degree is a mathematical
diagnostic. Interpolation assumes the labels and gives no fast evaluator.

## What this says about calibrating the two tori

For a fixed set of readings, even choosing the best linear combination
separately for each mark cannot make the test succeed at only one mark.
Any winning combination is itself a fixed function once its coefficients
are frozen. Apply the argument on each prime component of note 120's
separable CRT calibration. Joining the readings by CRT does not create
a preferred pair of marks.

There is an important cost qualification. A short description of that
winning combination might be easy to **find** from one mark and hard
to find from another. The proof only transports a supplied function.
It also assumes all rows including wrap, the scalar field as codomain,
and fixed inputs to the reading. Restricted samples, a changed
observation model, or a coupled reading on both curves need their
own analysis.

## An actual exception for a moving tangent frame

On $y^2=x^3+3$ over field 79 take $V=(T_0,H)$ from note 195, where
$H=x/(6by)$ is the tangent coefficient, unrelated to note 120's potential.
For the three marks $P,-P,[4]P$ the calibration matrix with rows
$(T_0,H,1)$ is singular exactly when $V(P)$ and $V([4]P)$ are parallel,
since $V(-P)=-V(P)$.

At $P=(47,39)=[44](50,5)$, the fourth multiple is $(51,48)$.
Both have $T_0/H=48$ modulo 79. The model offset 31 therefore zeros
both tangents. The two points belong to different sixfold orbits.
The ratio is constant within each orbit because both components
transform by the same CM factor.

| Model | Starts | Singular for $P,-P,2P$ | Singular for $P,-P,4P$ |
|---|---:|---:|---:|
| Field 79, order 97 | 96 | 0 | 6 |
| Field 97, order 79 | 78 | 0 | 0 |

The six exceptional starts have $y=39$ or $40$. They lose one
independent equation for this choice of measurements. Changing 4 to 2
restores full rank. The exception distinguishes a particular observation
schedule, with no evidence of privileged scalar information.

Run `python3 -Werror -m notes.205_code.marks`. On each curve the
test sweeps every nonzero mark and every point for three fixed
readings. The known sixth-power control passes at every mark. The
canonical field representatives of $x^3$ and $T_0/H$, reduced to the
scalar field with zero at infinity, pass at none. The experiment
separately checks both moving frames above.
