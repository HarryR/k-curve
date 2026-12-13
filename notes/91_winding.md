# Four experiments on winding and orientation

Run the [experiment](91_code/winding.py) from the repository root.

```sh
python3 -m notes.91_code.winding tmp/winding.csv
```

The CSV argument is optional. It records the initial observation and 97
edge updates. We use $E:y^2=x^3+3$ over $\mathbb F_{79}$, order 97,
$Q=(25,67)$, $P=(22,12)$ and the [centered chart](86_centered-chord-chart.md)
with $H=(36,72)$ and $2H=Q$. Measurements consume successive observed
points $U=P+H$. The known step counts serve as controls.

## 1. What the two projections forget

The integer control starts at $j=-12$ since $U_0=[-12]Q$.
Advancement is $j\mapsto j+1$ and reflection is $j\mapsto-j$.
Independently advance the signed pair by $J\tau$ and reflect it by
$\sigma_1\tau$. Check both against the projected integer actions.

| Step | Integer control | Center | Slope | Branch |
|---:|---:|---|---:|---:|
| 0 | −12 | (70,8) | 71 | 1 |
| 12 | 0 | O | 52 | 0 |
| 24 | 12 | (70,71) | 71 | 0 |
| 97 | 85 | (70,8) | 71 | 1 |
| 194 | 182 | (70,8) | 71 | 1 |

The slope loses the distinction between steps 0 and 24. The branch
restores that distinction. At steps 0, 97 and 194 the entire oriented
point agrees. No function of that single point can distinguish these
visits. We define a turn relative to the **marked cycle graph** whose
forward edges are $U\to U+Q$.

## 2. Which reductions leave a record?

For one coordinate $c$, measure the lift correction on an observed edge
$U\to V$ with $a=c(U)$ and $b=c(V)$:
$$
K_c(U,V)=\frac{\xi(a)+\xi(b-a)-\xi(b)}{\pi}.
$$
Here $\xi$ is the nearest Eisenstein lift and $\pi=-7+3\omega$.
This measures reduction of the coordinate **increment**. It does not
assume that elliptic addition is linear in the two coordinates. A sum
of ordinary endpoint differences would telescope.

For the Gaussian comparison, pack $x+iy$ in $\mathbb Z[i]/(79)$ and
use the same construction with balanced lift and denominator 79. For
quaternions, the Eisenstein carries give $K_x+K_y i$ with $\pi$ acting
on the left. This is an exact repackaging. A separate antisymmetric
measurement is
$$
A(U,V)=\bar q_U q_V-\bar q_V q_U=2\operatorname{Im}(\bar q_U q_V),
$$
where $q_U=\xi(x_U)+\xi(y_U)i$. This is a signed area measurement of
the chosen lifts. It is not itself a carry.

At infinity we use a tagged point with zero coordinate readings and
identity fold. This convention matters. Replacing the ordinate by
$y/(x^2+1)$, which extends to zero at infinity and has no rational
affine poles here, changes the ordinate total to $-3-4\omega$.

| Reading | Edges with a change or nonzero contribution | Total after one circuit |
|---|---:|---|
| Eisenstein x carry | 36 | 0 |
| Eisenstein y carry | 37 | $2-3\omega$ |
| Gaussian carry | 34 | $-6i$ |
| Hurwitz carry | 59 | $(3+7i-3j+3k)/2$ |
| Signed quaternionic area | 95 | $-66i-10j+10k$ |
| CF word length difference | 42 | 0 |
| Branch bit difference | 56 | 0 |
| Unsigned branch changes | 56 | 56 |

The relative fold matrices multiply to the identity by cancellation.
The x carry also cancels, for a different reason. Pair $U\to V$ with
$-V\to-U$. Both are forward edges and their x readings are reversed.
The y readings change sign as well as reversing, so the y contributions
reinforce each other. The same cancellation applies to an antisymmetric
edge reading constructed purely from the projected slopes.

## 3. A calibrated winding counter and its limits

| Path | Signed turns | Sum of y carries | Gaussian sum | Branch changes |
|---|---:|---|---|---:|
| Forward | 1 | $2-3\omega$ | $-6i$ | 56 |
| Backward | −1 | $-2+3\omega$ | $6i$ | 56 |
| Twice forward | 2 | $4-6\omega$ | $-12i$ | 112 |
| Forward and back | 0 | 0 | 0 | 112 |
| 17 out and 17 back | 0 | 0 | 0 | 22 |

On a closed walk with steps in $\{0,Q,-Q\}$, write the total y carry
as $a+b\omega$. Then **$-a-b$ counts signed turns** on this fixture.
Indeed, flow conservation on a cycle forces the net number of forward
traversals of every edge to be the same integer $w$. Every antisymmetric
edge observable therefore sums to $w$ times its one-cycle value. Here
$-2-(-3)=1$. The script also inserts an interior backtrack and checks
that all signed totals are unchanged. Counting crossings of a single
marked edge would measure the same winding more cheaply.

**Sampling control.** Observe the two-turn path only at every second
step. The original edges are no longer available. The raw y carry is
$-3-3\omega$ and Gaussian carry is $8i$. Applying the old calibration
would claim six turns. The counter explicitly rejects skipped edges.
The sparse path is one circuit with respect to the generator $2Q$.

**Generator control.** Keep the coordinate convention fixed and sample
one complete circuit for every nonzero step on the same 97 points.

| Measurement | Distinct totals across 96 steps | Zero totals |
|---|---:|---:|
| Eisenstein y carry | 32 | 0 |
| Gaussian carry | 17 | 12 |
| Signed quaternionic area | 96 | 0 |

Steps $Q,35Q,61Q$ share the same y carry. The 96 area vectors remain
distinct after dividing each by the positive gcd of its components,
retaining sign. This is an observation on one curve. It consumes the
whole ordered orbit. It neither infers a missing path from endpoints
nor establishes injectivity for other curves. The area total is a
cyclic cross-correlation of consecutive quaternion samples, so the
sample order matters even when the vertex set is unchanged.

## 4. Relative winding

Compare two synchronized paths $U_i,V_i$ through their observed group
difference $D_i=V_i-U_i$ using [Motion](90_relative-motion.md).
Both advance 17 times, then the first waits while the second advances
97 more times. Their endpoints agree, $D_0=D_{114}=O$, and the
difference path has winding one. Swapping the observers gives minus one.
Adding $T_i=[7i+1]Q$ to both observers at every step leaves every
$D_i$ unchanged. This holds even when the common drift changes with time.
The nearest-neighbor requirement applies to the difference path itself.

For open paths of 17 steps from all 97 starts there were 12 different
y carry totals. A raw partial sum is not a translation-invariant measure
of distance. But at every start the 114-step path ended at the same
point as the 17-step path and the difference of their carry totals was
exactly $2-3\omega$. Comparing paths with the same endpoints cancels
the open-path contribution.

The separation is now explicit. Orientation chooses the sheet, the
observed edges determine a path, and a calibrated signed sum counts
circuits on that path. Endpoint data alone omit complete circuits.
