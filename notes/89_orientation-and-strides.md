# Orientation, the two double covers and condensed chord walks

[Note 86](86_centered-chord-chart.md) identifies the oriented chord with
$U=P+H$, where $2H=Q$. The two sheets are $U$ and $-U$. This note asks
which sign carries the direction of travel and what that lets us compose.

## What unfolds

With $H=(h,k)$ and $U=(X,Y)$, the slope $m$ and the signed difference
$z=x_P-x_R$ of the residual roots satisfy
$$
m=-t-2k/(X-h),\qquad z=4kY/(X-h)^2.
$$
Differentiation on the curve gives
$$
\boxed{\frac{dm}{z}=\frac{dX}{2Y}}.
$$
This is an identity of rational differentials. At a simple branch
of $z^2=D(m)$, use $2\,dz/D'(m)$ for $dm/z$. The projected coordinate
has a turning point, while the differential on the cover stays regular.
Translation preserves the elliptic differential and sheet exchange
reverses it. A finite-field orbit does not come with a real velocity.

For a literal wave on the enumerated order-97 fixture, index the walk
as in [Note 87](87_centered-folds.md). Since $U_{12}=O$,
$U_n=[n-12]Q$. Set $w_n=\exp(2\pi i(n-12)/97)$. Advancement multiplies
by a fixed root of unity, reflection conjugates, and the real part
agrees on the two branches. At indices 0 and 24 the slope is 71.
Their phases are opposite. The finite slope is a label of that pair,
not the numerical value of the cosine. This phase convention uses the
known walk index. It supplies no index decoder for an arbitrary point.

## Two distinct central signs

In centered coordinates, translations by geometric two-torsion and the
CM rotation act on the four branch points. For $T=(e,0)$ the addition
formula gives $X(U+T)=e+3e^2/(X-e)$. A matrix for this fractional linear
action is
$$
M_e=\begin{pmatrix}e&2e^2\\1&-e\end{pmatrix}.
$$
Since $M_e^2=3e^2 I$, dividing by $e\sqrt{-3}$ yields determinant one
and square $-I$. Either lift has order four. But both lifts on the
elliptic curve, $U\mapsto U+T$ and $U\mapsto -U+T$, square to the
identity. There is no group identification respecting these projections.

| Object acted on | Group above the tetrahedral action | Central operation |
|---|---|---|
| Homogeneous coordinate column | Binary tetrahedral group | Negate the column |
| Centered elliptic point | $E[2]\rtimes\mu_6\cong A_4\times C_2$ | Negate the point |

The second product splits because $-1$ fixes every two-torsion point
and the cubic rotation already cycles the three nonzero ones.
[The cover experiment](89_code/covers.py) uses $y^2=x^3+1$ over
$\mathbb F_{13}$, where all four points are rational. It constructs the
Hamilton generators in determinant-one matrices, checks all 576 products
against the Hurwitz units, checks both actions over the same 12 branch
permutations, and counts element orders. Six matrix lifts have order
four. No curve lift does. The choice of this fixture avoids confusing
a missing rational symmetry with the double-cover obstruction.

## Condensing a word

Keep a fixed chart and represent a motion by $(u,T)$, acting by
$U\mapsto [u]U+T$ for $u\in\mu_6$. With the right factor acting first,
$$
(u,T)(v,S)=(uv,T+[u]S).
$$
In particular a traversal step is $(1,Q)$, the branch exchange is
$(-1,O)$, and the composition of two reflections is
$(-1,T)(-1,S)=(1,T-S)$. A pure translation repeated $n$ times adds
$[n]T$. With a nonidentity unit, the offsets sum to zero over one
period because the geometric sum vanishes in the Eisenstein ring.
For example, three applications of $U\mapsto\phi(U)+Q$ return to $U$.

This covers words in translations, CM units and centered reversal.
A step that changes the anchor requires a change of chart. The full
24-cell group does not act as centered curve motions.

```python
from draft import ChordChart, ChordMotion, Curve, W

chart = ChordChart.at(Curve.toy(79, 3), (25, 67))
jump = ChordMotion.advance(chart, 17)
assert jump.offset == (47, 39)
assert jump.on_slopes(0, 71) == (4, 64)
assert jump.on_slopes(5, 71)[1] == 74
assert (ChordMotion.advance(chart) * ChordMotion(chart, W)).power(3) == ChordMotion(chart)
```

Two-slope input first recovers the centered point without a square root
when $2Q\ne O$. The output pair ends at the transformed point, with
its predecessor taken in the original forward direction. A slope and
a branch bit can be used instead via `on_state`, including at order two.
For a prepared translation, applying to a centered point takes one
addition. Returning a consecutive slope pair uses another for the
predecessor. Preparing a known stride uses ordinary binary scalar
multiplication. Skipping steps only returns the endpoint data.

## Checks and costs

Run `python3 -m notes.89_code.covers` and
`python3 -m notes.89_code.strides`. The [stride experiment](89_code/strides.py)
checks every start and every stride modulo 97 against consecutive slope
updates. Timings below are microseconds per slope pair on one local run,
best of three batches of five passes through all 97 starts.

| Steps | Replay | Prepared offset | Recompute offset each time |
|---:|---:|---:|---:|
| 1 | 0.85 | 2.79 | 3.66 |
| 4 | 3.16 | 2.67 | 4.47 |
| 17 | 13.28 | 2.63 | 5.53 |
| 64 | 50.88 | 2.55 | 5.72 |

These compare against replay of the rational recurrence on one tiny
field. They establish no advantage over standard elliptic scalar
multiplication, which the preparation itself uses.
