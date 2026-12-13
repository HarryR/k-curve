# Choosing the origin and the unit

[The third torus](117_difference-torus.md) has $M=7663$ sampled pairs.
Pick an origin $A$ and a **displacement** $G$ with both components
nonzero. We can start a walk from this choice alone. The two points
whose coordinates we know by construction are $A$ and $A+G$.

[Experiment](122_code/reference.py) · `python3 -Werror -m notes.122_code.reference`

## What the choice gives immediately

The map $X(t)=A+[t]G$ visits each site once modulo $M$, since the two
component orders are the distinct primes 97 and 79. It requires only
point arithmetic. In particular, one can propagate known translations
by adding their step counts, without preparing any orbit tables.
Addition with the new origin is $X\oplus_A Y=X+Y-A$.

Take the two configurations of [note 120](120_exact-phase.md) in
different roles.

| Role | Pair of affine points |
|---|---|
| Origin $A$ | $((25,67),(27,26))$ |
| Displacement $G$ | $((25,67),(82,92))$ |
| $X(1)=A+G$ | $((31,66),(36,2))$ |
| $X(2)=A+2G$ | $((34,53),(14,79))$ |

Declaring $A$ and $G$ themselves to be the sites 0 and 1 would give
step $G-A$. Its source component vanishes, so it visits only 79 sites.
This distinction matters when choosing two measured configurations.

## The direct inverse from a measured angle

Suppose $j$ is any one signed circle reading from [note 118](118_one-relative-phase.md),
measured in ticks of $1/M$ turn. Its zero and orientation may be unknown.
For an arbitrary observed site $B$ the calibrated coordinate is

$$
\boxed{t_A(B)=\frac{j(B)-j(A)}{j(A+G)-j(A)}\pmod M.}
$$

The denominator is invertible because the step generates the grid and
the chosen circle distinguishes every site. Subtracting the origin
removes a common offset. Division cancels a common invertible scale,
including reversal. This is a two-point calibration of a *linear*
observation. It needs no reference to the original generators.

For the first circle, $j(A)=444$, the step changes the angle by $-235$
ticks and $j(G)=-235$. Thus $t_A(G)=3492$. For a separate check let
$h$ denote the old winding. The chosen frame satisfies

$$
h=5543+984t,\qquad t=880(h-5543)\pmod{7663}.
$$

We checked both conversions and the signed-circle formula at every
site. The test constructs the observations from known old phases.
It does not measure a circle directly from the affine coordinates.

## Which geometry is fixed?

There are $96\cdot78=7488$ possible generating steps. Only the six
unit directions preserve the original nearest-neighbour ring. Indeed
the shortest nonzero squared length in the physical lattice is 1,
and only the six Eisenstein units attain it. Each such rotation
preserves the period lattice. Translation of the origin is always
an isometry.

For $G$ the shortest address is $-5-5\omega=5\omega^2$. Thus one new
step spans five original lattice spacings. The new six-direction walk
is isomorphic to the old graph by relabelling. Its edges on the old
surface have changed. When changing units, one must also change the
neighbours used in the [Poisson equation](120_exact-phase.md).

## A test that distinguishes coordinate choices from motion

For any function $f$, the difference $D(X,Y)=f(Y)-f(X)$ closes on every
triangle. Even a bijection preserving the origin, unit and six rotations
can pass this test while distorting motion. Swap the six rotations of 2
with the corresponding rotations of 3 in the new coordinate, fixing all
other sites. The triangle $0,1,2$ still closes. The first two forward
steps now measure 1 and 2. The experiment finds 22 incorrect unit steps.

The extra condition is stationarity under translation. In this cyclic
case it suffices to require

$$
f(A)=0,\qquad f(X+G)-f(X)=1\quad\text{for every }X.
$$

Iteration proves $f(A+[t]G)=t$. A candidate measurement obeying this
law can be calibrated once at two sites. Constructing it from a pair
of bare affine points remains equivalent to reading their discrete
logarithms in the chosen component bases. Choosing the frame suffices
when we generate the path or already observe a signed linear phase.
