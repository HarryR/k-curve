# Measuring the seven corrections

[Note 112](112_paired-domains.md) predicts that addition in the marked
Eisenstein frame needs either zero correction or one of six units. We
tested geometric readings against that prediction. On the 97-point
example, **178 different normalized labellings pass**. Every one of them
also separates the points if we read both a point and its double.

A stronger test distinguishes the desired labelling. Among the functions
that pass, count how often a correction is needed. **The unique minimum
is the centered lattice transfer.** The proof below explains why the
minimum picks a specific fundamental domain.

Run [the experiment](113_code/measure.py) from the repository root.

```sh
python3 -Werror -m notes.113_code.measure --example
```

Omit `--example` for the summary and checks.

## Measuring at the point

Let $R=(50,5)$ on $E_3/\mathbb F_{79}$ of order $N=97$. For a field
reading $f$, measure all ordered pairs, including the identity.

$$
\delta_f(P,Q)=f(P+Q)-f(P)-f(Q),\qquad
U=\{0,\pm1,\pm\beta,\pm\beta^2\},\quad \beta=55.
$$

There are three different questions. Does $\delta_f$ lie in $U$? Does
it equal the actual correction at this addition? When a nonzero correction
is required, does it point in the right direction? The last test removes
the advantage of guessing zero.

To give the candidates the required orientation, take the following
component of each raw measurement $g$, with $R$ fixed throughout.

$$
(\mathcal P g)(P)=\frac16\sum_{j=0}^2\beta^{-j}
  \big(g(\phi^j P)-g(-\phi^j P)\big).
$$

This guarantees oddness and $f(\phi P)=\beta f(P)$. It leaves any
function with those symmetries unchanged. For the individual tests divide
by the value at $R$, so $f(R)=1$. The span tests use the projected
columns before normalization. The 16 columns, in order, are

1. $d=-2y/x^2$, $xy$, $x/y$ and the reciprocal of the [slope primitive](97_chord-telescoping.md) $Z$.
2. The slope through $P,R$, its reciprocal, the oriented chord edge
   $x(P)y(P+R)-y(P)x(P+R)$ and note 97's combined primitive with mark $R$.
3. The difference of the two Hurwitz oriented metrics divided by two,
   using the toolkit's `area` convention.
4. $A_1,A_2,A_3,D_1,D_2,D_3$ in the doubled [area convention](92_quaternion-area.md)
   and the [signed volume](93_signed-volume.md) of the three edges
   from $P$ through $P+R,P+2R,P+3R$.

We use the existing coordinate lifts, encode $O$ by zero for the
quaternion path, assign zero to vertical slopes and reciprocals at zero,
and reduce the integer measurements modulo $p$. The signed volume is
also checked against the negative determinant of the four doubled
quaternion coordinates. All measurements use the points and mark alone.

### Results on the 97-point group

Each individual reading produces **all 79** possible defect values.
Selected counts follow. The script prints the full table.

| Projected reading | In the seven / 9,409 | Exact / 9,409 | Right direction / 3,924 | Doublings in the seven / 97 |
|---|---:|---:|---:|---:|
| Tangent $d$ | 1,237 | 661 | 72 | 1 |
| Chord slope | 1,165 | 481 | 0 | 1 |
| Combined primitive | 1,129 | 553 | 36 | 25 |
| Oriented metric area | 1,507 | 589 | 36 | 7 |
| $A_3$ | 1,219 | 751 | 90 | 7 |
| $D_1$ | 1,273 | 679 | 108 | 13 |
| Signed volume | 1,453 | 589 | 108 | 1 |
| Centered transfer | 9,409 | 9,409 | 3,924 | 97 |

Of the exact matches, 481 are automatic for any projected function.
There are $3N-2$ pairs with an identity input or output. Another
$2(N-1)$ come from $Q=\phi P$ or $\phi^2P$ for nonzero $P$, since
$1+\phi+\phi^2=0$ and $1+\beta+\beta^2=0$. Thus the slope's 481
matches contain no additional information.

## Testing every field-linear combination

There are $(N-1)/6$ free values before fixing $f(R)$. The six orientations
of each affine orbit determine one another. We enumerate small-group
assignments with $f(R)=1$ and impose every addition using triples
$P+Q+T=O$. Oddness and $U=-U$ reduce the condition to
$f(P)+f(Q)+f(T)\in U$. After combining repeated variables, the last
variable in any constraint has at most seven choices when its coefficient
is nonzero. Intersect these choices and discard empty branches. Check every
surviving function on the full addition table.

This procedure uses the point addition table and the six rotations.
The scalar-indexed labels enter only for validation. To test **all**
linear combinations of the readings, we check every survivor against
the left kernel of the measurement matrix over the field.

| Field, curve constant, mark | Order | Rank / orbit count | All passing functions | Passing in the span | Centered transfer in span |
|---|---:|---:|---:|---:|---|
| 79, 3, (50,5) | 97 | 16 / 16 | 178 | 178 | Yes |
| 97, 10, (1,37) | 103 | 16 / 17 | 234 | 2 | No |
| 109, 11, (1,11) | 127 | 16 / 21 | 658 | 0 | No |
| 139, 2, (3,53) | 163 | 16 / 27 | 3,273 | 0 | No |

On the first curve the field and chord block alone has rank 8, and the
quaternion block alone has rank 8. Neither span contains a passing
function. Combined they form a basis for **every** equivariant function.
Four passing combinations use 14 terms, 25 use 15, and 149 use all 16.
The minimum-crossing fit uses all 16. Keeping its weights and moving
the reference to $2R$ gives just 7 correct labels after rescaling, with
all 79 defects present. This is interpolation in a particular frame.

The 103-point control gives two concrete false positives. Each matches
79 labels and both give 56 at $(2,42)$ where the centered reading is 92.
They need 5,256 and 6,210 corrections. The minimum is 4,410. The script
prints their weights in the column order above.

## Why minimizing crossings selects the centered frame

Use the split prime-order setting of note 112, with distinct $p,N>3$
and $p>16$. Set $\mathcal O=\mathbb Z[\omega]$, $\rho=\pi-1$ and
$|\rho|^2=N$. Assume $f(O)=0$, $f(R)=1$, oddness, CM equivariance and
$\delta_f(P,Q)\in U$ for all points. Count ordered pairs with nonzero
defect, writing the count as $C(f)$.

**Lift the defects.** Each field defect has a unique representative
$q(P,Q)\in\{0\}\cup\mu_6\subset\mathcal O$. The associativity identity

$$
q(P,Q)+q(P+Q,T)=q(P,Q+T)+q(Q,T)
$$

holds modulo $\pi$. It holds exactly because the difference has absolute
value at most 4 and any nonzero multiple of $\pi$ has absolute value at
least $\sqrt p>4$. Define

$$
w(P)=\frac1N\sum_Q q(P,Q).
$$

Summing the identity over $T$ gives $q(P,Q)=w(P)+w(Q)-w(P+Q)$.
Uniqueness of the lifts also gives $w(\phi P)=\omega w(P)$ and
$w(-P)=-w(P)$.

**Identify the domain.** Modulo $\mathcal O$, $w$ is additive and
commutes with $\omega$. The group is annihilated by $\rho$, so
$z(P)=\rho w(P)$ belongs to $\mathcal O$. Reducing the row sum modulo
$\pi$ gives $Nw(P)\equiv-N f(P)$. Since $N$ is invertible modulo
$\pi$ and $\rho\equiv-1$, this gives $z(P)\equiv f(P)\pmod\pi$.

The map $P\mapsto z(P)\bmod\rho$ is additive. It is nonzero because
$z(R)\equiv1\pmod\pi$ and $|z(R)|<|\rho|$ (the term $q(R,O)$ is zero).
The group has prime order $N$, so the $z(P)$ represent all $N$ residue
classes modulo $\rho$, once each.

**Count the crossings.** Every nonzero lifted defect has squared length
one. Oddness gives $\sum_P z(P)=0$. Expanding the square and summing
over all ordered pairs makes the three cross terms vanish.

$$
\boxed{C(f)=\sum_{P,Q}|q(P,Q)|^2
=\frac1N\sum_{P,Q}|z(P)+z(Q)-z(P+Q)|^2
=3\sum_P|z(P)|^2.}
$$

The minimum therefore uses the shortest representative of every class.
These are unique by [note 112](112_paired-domains.md). The centered
transfer attains the bound. For equality, $z(R)$ must be 1, since any
other representative of 1 modulo $\pi$ has length at least $\sqrt p-1$,
greater than the cell radius $|\rho|/\sqrt3$ for $p>16$. Additivity
modulo $\rho$ then fixes $z([k]R)\equiv k\pmod\rho$. Together these
facts force exactly the centered labelling.

## What this establishes

On the main example the minimum is 3,924 corrections, followed by 3,960
and 3,978. The checks verify the squared-length identity for every
admissible function on seven toy groups, including the reverse direction
of the main pair. The proof gives a way to recognize a complete candidate
from its addition behaviour without knowing the desired direction at
each pair. The experiment uses exhaustive search and quadratic verification
per survivor. It does not give a polylogarithmic point formula or rule out
nonlinear combinations of the measurements.

[Note 114](114_local-normalization.md) shows how to normalize any one
of the admissible functions locally, including both order-103 fits.
