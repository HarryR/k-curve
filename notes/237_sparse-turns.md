# One exclusion from one trit on a single marked line

Take one prime-order point group of order $n$, a mark $G$, and the
six signed CM images of $G$ as known seeds. On the largest toy line
these seeds generate three disjoint branches covering 29.3% of the
line. A particular scalar trit excludes one branch. Reading the same
trit at the three rotations selects the unique branch on this support.

The [experiment](237_code/sparse_turns.py) uses known labels to test
the trit. The actual public query supplies only $Q$, with no companion
point, recorded turn or displacement. Obtaining an exclusion from
those inputs at sub-square-root cost remains open.

## The tree and the radius

Use $t=1-\omega$, $\rho$ the annihilator of the line with $N(\rho)=n$,
and $\phi$ the action of $\omega$. On the lift take

$$S_0=\mu_6,\quad F_a(z)=\omega^a(1+tz),\quad
S_h=\bigcup_{a=0}^2F_a(S_{h-1}),\quad
B_a=\{[F_a(z)]G:z\in S_{h-1}\}.$$

One can generate these same sets from the six points by the public
operations $P\mapsto\phi^a(G+P-\phi P)$. The seed choice is deliberate.
An arbitrary collection of six known scalars need not have short lifts.

Set $R_0=1$ and $R_h=1+\sqrt3 R_{h-1}$, so every lift has modulus at
most $R_h$. Assume $h\ge2$ and

$$4R_h^2<3n.$$

All lifted outputs are $1\bmod t$. Two different lifts projecting to
the same point would differ by a nonzero multiple of $t\rho$, longer
than the diameter. Thus projection is injective. By
[note 232](232_frame-tower.md) the first layer contains twelve distinct
lifts by direct enumeration, and each subsequent layer triples in size.
Each branch has $12\cdot3^{h-2}$ points. Since $R_h^2=\Theta(3^h)$,
taking the last depth satisfying the bound gives constant-order
coverage with six seeds as $n$ grows. At the first layer multiple
seed histories can still give one point.

## A single circle of the marked torus

Write $[v]_0$ for the coefficient of 1 in the basis $1,\omega$. For
the proof let $Q=[k]G$. Define

$$
b=[\bar\rho]_0\,3^{-1}\bmod n,\qquad
D(Q)=\left\lfloor 3\,\frac{bk\bmod n}{n}\right\rfloor .
$$

This is the leading ternary digit of a rescaled scalar. It is also
the first circle of the [address torus](117_difference-torus.md)
for $[3]^{-1}Q$, partitioned into three equal arcs. Division by three
is available on points. Locating the resulting point in an arc is
the additional operation.

For $Q\in B_a$ take its lift $z$. As in
[note 236](236_turn-cells.md), $z\equiv r_a=1+(1-a)t\bmod3$.
The three first-coordinate centers are

$$c_a=[-r_a\rho^{-1}]_0\bmod3.$$

They permute $0,1,2$ because consecutive differences are the first
coordinates of $\pm t$ modulo three. If $y$ represents $[3]^{-1}Q$,
then $3y=z+\rho u$ with $u\equiv-r_a\rho^{-1}\bmod3$. Hence

$$\frac{bk\bmod n}{n}\equiv \frac{c_a+e}{3}\pmod1,\qquad
e=[z/\rho]_0,\qquad |e|\le\frac{2R_h}{\sqrt{3n}}<1.$$

Thus $D(Q)$ is either $c_a-1$ or $c_a$ modulo three. **A reading $d$
excludes the entire branch with $c_a=d+2\bmod3$.** No descendant of
that branch could have given this reading.

## Why the rotated readings finish the split

For $j=0,1,2$, rotation takes $B_a$ to $B_{a+j}$. To compare the
three exclusions in the original frame, subtract $j$ from each
excluded branch index. If $z/\rho=x+y\omega$, the errors in order are

$$x,\quad -y,\quad y-x.$$

They sum to zero and cannot all vanish. There is a positive and a
negative error. The positive case gives $d=c_{a+j}$, the negative case
gives $d=c_{a+j}-1$. Since the centers form an arithmetic progression
of nonzero step modulo three, these exclude opposite siblings after
undoing the rotation. The true turn survives both.

Removing that turn on points returns a parent in the smaller disk.
Repeat down to the twelve-point first layer and check membership there.
An outsider can follow a proposed path, but it cannot pass the terminal
check because replaying the path would put it inside the support.
The identity is outside the bounded support. The test compares the
entire accepted set at each depth with a separate forward enumeration.

## Public controls and the cost of a failed comparison

The public control uses the [marked angular sector](../scratchpad/marked-sectors.md)
of each $Q+H$ for all six seeds $H$, preserving their order. Give each
six-tuple every branch in which it occurs, computed from the complete
forward support. This gives the strongest sound exclusion using just
that tuple. It charges no cost for learning the buckets.

| $n$ | Depth | Six seeds / $\sqrt n$ | Covered / $n$ | Covered points with no exclusion from six sectors | Same on $[3]^{-1}Q$ |
|---:|---:|---:|---:|---:|---:|
| 127 | 2 | 0.532 | 28.3% | 0 / 36 | 0 / 36 |
| 1,093 | 4 | 0.181 | 29.6% | 0 / 324 | 6 / 324 |
| 9,967 | 6 | 0.060 | 29.3% | 1,500 / 2,916 | 1,806 / 2,916 |

The unshifted angular sector alone admitted all three turns in every
occupied bucket on every fixture. With the scalar trit, one reading
left two possible turns in each bucket. All three rotations together
gave the correct turn on every covered point. At one extra fold on
the largest line, coverage reaches 85.9% but the selector loses 504 of
8,748 branch incidences. At two extra folds 6,187 of 9,967 points
belong to **all three** branches. No sound test can exclude any of
those branches at such a point.

There is also a bound independent of the angular experiment. Suppose
the only information read from points is equality, and the allowed
operations are addition, known scalar actions and CM turns on this
line. Along the path on which every nonidentical comparison fails,
each point has formal scalar $uk+v$. A comparison between two
different forms eliminates at most one $k$ because $n$ is prime.
Identical forms convey no information. This remains true when the
next operation depends on earlier comparisons.

If there are $m$ precomputed constant points and $r$ query-dependent
forms including $Q$, even comparing every pair gives at most

$$mr+\binom r2$$

exceptional scalars. A sound exclusion of a whole branch on that path
requires at least its cardinality in exceptions. If the path becomes
impossible on the promised support, the exceptions already cover that
support. At constant branch density and $m=o(\sqrt n)$ this forces
$r=\Omega(\sqrt n)$ in the worst case. Count any extra constant points
in the budget too. Finite-coordinate tests, order comparisons on an
independently measured phase, and general field arithmetic lie outside
this bound.

Run `python3 -Werror notes/237_code/sparse_turns.py` from the repository root.
