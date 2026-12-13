# Doubling a walk by composing turns

Run `python3 -Werror -m notes.104_code.recombine --example` for the
short paths, or omit `--example` for the [full checks](104_code/recombine.py).
We use the [turning frame](103_associative-motion.md) on
$E:y^2=x^3+3$ over $\mathbb F_{79}$, with $Q=(25,67)$ of order $N=97$.
A positive tick acts by $u\cdot(x,y)=(55x,-y)$. All conclusions from
the finite searches below concern this curve and step.

## What has to survive doubling?

Write $S_m(P)$ for the six integer area components of the actual walk of
$m$ steps $Q$ from $P$. Put $M=P+mQ$, $R=M+mQ$ and define

$$
B_m(P)=S_m(P)-K(q(P),q(M)).
$$

Here $K$ is the paired quaternion area of [note 93](93_signed-volume.md).
The [observed arc law](103_associative-motion.md) gives

$$
\boxed{B_{2m}(P)=B_m(P)+B_m(M)+K(q(M)-q(P),q(R)-q(M)).}
$$

The endpoints and midpoint give the last term. The computational question
is whether we can obtain both half corrections cheaply. For $P=4Q$ and
$m=2$ the actual Hamilton components are

| Contribution | $(A_i,A_j,A_k,D_i,D_j,D_k)$ |
|---|---|
| First half $B_2(4Q)$ | $(-9,25,-1,-15,-19,11)$ |
| Second half $B_2(6Q)$ | $(-22,-10,12,18,-20,-2)$ |
| Triangle through $4Q,6Q,8Q$ | $(19,1,-25,-23,17,-13)$ |
| Total $B_4(4Q)$ | $(-12,16,-14,-20,-22,-4)$ |

We tested two ways to avoid computing the second half independently.

## 1. Turn and counterturn

A command $(T,1,k)$ moves by local step $T$ and then turns by $k$ ticks.
There is an exact factorization into two commands

$$
(Q,1,k)\star(u^{-k}\cdot Q,1,-k)=(2Q,F(Q,Q),0).
$$

For $k=1$ the local steps are $(25,67)$ and $(22,12)$. Both world steps
are $Q$. Repeating this pair preserves the original path vertex for vertex.
Each command alone has short period in position and reduced frame, but the
pair translates by $2Q$ and has period 97 in those coordinates.

### Group the turns into two long runs

Try $m$ copies of a constant command turning by $k$, followed by $m$
copies of another turning by $j$. Each run separately admits the at-most-six
edge calculation of note 103. To retain the midpoint, the first world step
$T$ of **each** run must solve

$$
(1+v+\cdots+v^{m-1})T=mQ,\qquad v=u^k\ \text{or}\ u^j.
$$

The second run's local step is obtained by applying $u^{-mk}$ to its first
world step. For $m=2^a$, $a\ge1$, we have $m\bmod6\in\{2,4\}$.
For turns of order three or six the geometric sum is respectively
$1+v$ at residue two, and $1$ or $v(1+v)$ at residue four.
To invert $1+v$ use $(1+v)(1+v^{-1})$, equal to $1$ for order three
and $3$ for order six. Multiplication by three is invertible here.
This gives the step without enumerating points.

At $m=2$, take $k=1,j=-1$. The world steps starting the two runs are
$(41,73)$ and $(43,6)$.

| Step | Ordinary translation | Two turning runs |
|---:|---|---|
| 0 | $(39,25)$ | $(39,25)$ |
| 1 | $(24,9)$ | $(22,67)$ |
| 2 | $(76,56)$ | $(76,56)$ |
| 3 | $(50,5)$ | $(36,7)$ |
| 4 | $(53,53)$ | $(53,53)$ |

Both end with zero signed ticks. The intervening triangles differ.

| Reading | Ordinary translation | Two turning runs |
|---|---|---|
| Additive chord coefficients | $(37,72,3,52,47,4)$ | $(67,4,51,74,7,41)$ |
| Integer area $S$ | $(-26,-8,-12,-14,-14,22)$ | $(-38,-36,22,58,0,-2)$ |

### Allow any midpoint and all dyadic lengths

For this test we only require the same start, endpoint, reduced frame and
integer area. Both runs must have nonidentity turns, and both have the
same length $m=2^a$, $a\ge1$. The frame condition is $k+j=0\bmod3$.
If one turn is a half-turn the other must also be a half-turn. Both runs
then close in pairs, so they cannot reach the nonzero displacement $2mQ$.
There are eight remaining ordered pairs among $\{\pm1,\pm2\}$.
This includes every choice that cancels the signed count exactly.

Choose any midpoint $P+dQ$. In cycle indices the action of one tick is
multiplication by 62. For each run its initial world step is unique,
given the required displacements $dQ$ and $(2m-d)Q$ and the geometric
sum above. The search includes stationary runs.

The powers of two starting at 2 visit 48 residues modulo $6N=582$
before returning to 2. Within one class write $m=r+6Nh$, $h\ge0$.
The required steps and all junctions stay fixed. Increasing $h$ by one
adds 12 ordinary circuits to the target, and $N$ copies of each run's
six-edge circuit to the alternative. Thus the six-component difference is

$$
D(h)=D(0)+h(12W-N C_1-N C_2),
$$

where $W$ is the ordinary period and $C_i$ the corresponding six-edge
area from the actual start of run $i$. A nonzero coefficient determines
the sole possible integer root, which we check in all six components.
A zero coefficient vector leaves a constant comparison.

**None** of the $48\cdot8\cdot97\cdot97=3,613,056$ combinations of
class, turn pair, initial point and midpoint has a nonnegative integer
root. This covers every power of two in the stated range, even allowing
additional lengths within each class. The check uses the invertible
[Eisenstein plane basis](96_coordinate-potential.md) for integer arithmetic.
Independent curve calculations check the two-run profiles at the first
48 powers and at displaced midpoints after an extra $6N$ steps.

## 2. Reuse the first half under a symmetry

Keep the actual path. Ask whether $B_m(M)$ can be obtained from $B_m(P)$
by one of the six curve units, or by a Hamilton orthogonal transformation,
allowing reversal in either case. The latter family includes all 1,152
24-cell symmetries. We test the two families separately.

There are two exact shortcuts.

* **Identity midpoint.** If $M=O$, the second half is the reversed and
  negated first half. In Eisenstein planes $J=\operatorname{diag}(1,1,-1,-1,-1,-1)$
  represents negation, so $B_m(M)=-J B_m(P)$. This needs one half
  and the joining triangle. In general its child blocks have different
  midpoints, so the saving does not repeat at every level.
* **One step on either side of a circuit count.** For $m=bN\pm1$,
  $B_m(P)=bW$ at every start. An extra edge is exactly the endpoint
  chord. A missing last edge is the negative of that chord.
  On this model $2^{24}=172961N-1$, hence $B_{2^{24}}(P)=172961W$.
  This formula requires $W$, which the experiment obtains by calibration.

For the other 46 dyadic residues **only the identity midpoint works**
in the union of the two tested families. To verify this, write $m=r+hN$.
Both corrections are their length-$r$ values plus $hW$. Each signed
curve-unit action gives a linear equality in $h$ as above. For a Hamilton
orthogonal map the unordered pair $(\|A\|^2,\|D\|^2)$ is preserved,
since an orientation change exchanges the self-dual and anti-self-dual
parts. First compare the sum of these norms. The quadratic terms cancel
because both sides have the same period. Away from the identity midpoint
no comparison vanishes identically for those 46 residues. Every possible
nonnegative integer root fails the unordered pair test. This necessary
condition suffices to exclude all those orthogonal maps.

## Cost and remaining question

Computing the two proposed runs uses $O(\log m+\log N)$ curve operations
to choose steps, at most twelve lifted edges for their area, and integer
scaling. The failed comparison concerns the exact area of the ordinary
walk. The ordinary binary point and chord-series calculation remains
valid. With independent evaluation of both half corrections the doubling
recurrence has $O(m)$ leaves. The finite searches use whole-cycle data
and are validation work.

The missing quantity can now be stated as the change in the correction
when its start moves by $mQ$. A formula for this change could include
additive terms depending on the start. The tests here only exclude the
two constant-turn runs of equal length and direct symmetry reuse described
above. They leave open other associative summaries and efficient
evaluation of the missing correction.
