# Recovering the path–chord difference from endpoints

Run [the exact checks](95_code/endpoints.py) with `python3 -m notes.95_code.endpoints`.
We observe two **signed curve points** $P,R$, including the identity when
applicable. Working with projected chord slopes would introduce the
[additional branch ambiguity](90_relative-motion.md).

Use the [six-component area pair](92_quaternion-area.md) $K(U,V)$ of the
quaternion lifts of two points. Set

$$
C(P,R)=K(P,R),\qquad S=\sum_{j=0}^{n-1} K(P_j,P_{j+1}),\qquad
\Delta=S-C(P,R).
$$

The endpoints give both the group displacement $R-P$ and the chord $C$.
The [seven-coordinate test](94_edge-moments.md) also used $S$, which
required observations along the walk. We now withhold those observations.

## One chord, several paths

Take $E:y^2=x^3+3$ over $\mathbb F_{79}$, of order $N=97$. With
$Q=(25,67)$, observe $P=Q$ and $R=4Q=(39,25)$. Every row has
$R-P=3Q=(34,53)$ and $C=(-12,4,-34,-16,32,-6)$. We list actual
Hamilton components in $(A_i,A_j,A_k,D_i,D_j,D_k)$ order.
The code works with twice these components.

| Steps | Constant step | $\Delta$ |
|---:|---|---|
| 1 | $3Q$ | $(0,0,0,0,0,0)$ |
| 2 | $50Q$ | $(17,19,63,51,-43,13)$ |
| 3 | $Q$ | $(5,-19,9,21,1,-5)$ |
| 94 | $-Q$ | $(71,-9,-1,251,-217,-83)$ |
| 100 | $Q$ | $(-61,-29,19,-209,219,73)$ |

These are two different sources of ambiguity. Comparing rows 1–3 changes
the step. Comparing 3 and 100 keeps the step and inserts one turn.

## Known number of equal steps

The constraint is $[n]T=R-P$. If $e$ is the group exponent and
$\gcd(n,e)=1$, the only solution is

$$
T=[n^{-1}\bmod e](R-P).
$$

For three steps here, $3^{-1}=65\pmod{97}$, so
$[65](R-P)=Q$. With $M=(P+R)/2$ the reconstructed positions are
$M-3T/2,M-T/2,M+T/2,M+3T/2$. The inner pair is $(31,66),(34,53)$.
We checked the inversion on all 9,409 ordered pairs and the reconstructed
area on all 9,312 moving paths. Once the schedule is supplied, the edge
observations can be regenerated. The inversion gives the step directly.
Computing a general long sum by replay still costs one term per edge.

More generally, the solutions form an empty set or a translate of the
rational kernel of $[n]$. For $y^2=x^3+4$ over $\mathbb F_{13}$, order
21, multiplication by three reaches 7 displacements, each in three ways.
For $(2,5)\to(6,5)$ the possible steps $(2,5),(7,10),(10,9)$ give
three different sums. Knowing the duration requires a motion model too.
Even at length two, using $Q,2Q$ versus $2Q,Q$ from $Q$ gives respective
sums $(14,6,38,26,-30,10)$ and $(11,9,-1,5,3,13)$.

## Known cycle, unknown turns

Fix the allowed edges to $+Q,-Q$ and waits. For each pair choose the
forward arc of length $d\in[0,N-1]$ as reference. For equal endpoints
this is the empty walk. Write $\Delta_+$ for its correction and $W$ for
the sum over a complete forward circuit. On the marked cycle,

$$
W=(-66,-10,10,-230,218,78).
$$

If $m$ counts forward edges minus backward edges, then $m=d+wN$.
Subtracting the reference arc from the observed walk leaves a closed
integer flow on the cycle. Every oriented edge has the same net count $w$
by conservation at each vertex. Hence

$$
\boxed{\Delta=\Delta_+(P,R)+wW.}
$$

For $Q\to4Q$, the 94 backward steps have $w=-1$, the 3 forward steps
have $w=0$, and the 100 forward steps have $w=1$. No choice of endpoint
coordinates can distinguish those histories. Every integer $w$ occurs
when both directions are allowed.

**What can be recovered?** The entire class modulo $\mathbb Z W$.
In particular, every linear projection annihilating $W$ is determined.
Here five independent real components survive, along with the position
modulo one period in the sixth direction. If one extra accumulated
component $S_i$ with $W_i\ne0$ is observed, then

$$
w=(S_i-C_i-\Delta_{+,i})/W_i.
$$

For example the first component of $S$ is $-7$ for three steps and
$-73$ for 100. Both readings give the same endpoint chord.

**Cost of the reference.** The experiment traverses the marked cycle
once and stores a prefix sum $B(U)$ for each vertex, together with its
order on the cycle, starting at $O$. Then

$$
\Delta_+(P,R)=B(R)-B(P)+\mathbf 1_{R\text{ precedes }P}W-C(P,R).
$$

This is a calibrated endpoint lookup with $O(N)$ preparation and storage.
It assumes the marked cycle is known. For a periodic potential without a
cut jump, take $G(jQ)=NB(jQ)-jW$. A forward edge increases $G$ by
$NK-W$ even at the wrap. Telescoping gives
$N\Delta-mW=G(R)-G(P)-NC(P,R)$, including waits and backtracking.

### Composing two arcs

Let $M$ be an intermediate **observed point** and write
$\tau=C(P,M)+C(M,R)-C(P,R)$. If the two canonical arc lengths sum to
at least $N$, let $c=1$, otherwise $c=0$. Then

$$
\Delta_+(P,M)+\Delta_+(M,R)+\tau
=\Delta_+(P,R)+cW.
$$

The triangle corrects for replacing two chords by one. The integer
corrects for resetting the forward length to its chosen range. For example,
$Q\to 2Q\to 4Q$ has lengths $1+2=3$ whereas
$Q\to 5Q\to 4Q$ has lengths $4+96=100$. Their carried turns are 0 and 1.
For actual walks the new turn count is $w_1+w_2+c$.
The script checks all 912,673 triples, including 451,632 with a carry.

## Unknown step and duration

Now assume a constant nonzero step but no particular generator. For
distinct endpoints each $n=1,\ldots,96$ yields one step, and these steps
exhaust the nonidentity points. Allowing longer positive durations adds
nonnegative multiples of the corresponding full-cycle sum $W(T)$ to each
candidate. For coincident endpoints a nonzero constant step needs a
multiple of 97 steps, and the stationary path is also possible.

On the marked curve **every one of the 9,312 distinct endpoint pairs
gave 96 distinct raw corrections** even before adding any turns. To
measure what linear information survives, take the span of these corrections.
The one-step correction is zero, so this is also the span of their differences.

| Endpoint condition | Ordered pairs | Dimension of span |
|---|---:|---:|
| $R=-P$, $P\ne O$ | 96 | 4 |
| All other distinct pairs | 9,216 | 6 |

The lower bounds come from exact row reduction modulo 1009. Any minor
nonzero modulo 1009 is nonzero over the rationals. The ambient dimension
bounds the second row from above. For the first row there is a symmetry
proof. Because $P_j=P+jT$ and $P_n=-P$, we have $P_{n-j}=-P_j$.
In Eisenstein coordinates point negation acts by $J(u,v)=(u,-v)$.
Applying $J$ to the path reverses it. Its area and its chord therefore
both belong to the negative eigenspace of $\Lambda^2 J$. The two
within-limb areas vanish and the four mixed areas remain. This is
the midpoint fold at $M=O$ from [note 93](93_signed-volume.md).
It also applies after adding whole turns. Full-cycle sums alone span
the same four-dimensional space here.

## Allowing two different step sizes

Even for a known set of allowed edges, the one-period description
depends on the cycle graph. Allow $\pm Q$ and $\pm2Q$ in arbitrary
order. A detour $U\to U+Q\to U+2Q\to U$ contributes

$$
K(U,U+Q)+K(U+Q,U+2Q)-K(U,U+2Q).
$$

On this fixture the 97 such triangles generate the **same integer
lattice** as all edge readings, verified by column Hermite normal form.
For $Q\to4Q$ the 96 short constant-step corrections also generate that
lattice, although the finite set of those corrections is much smaller.
With arbitrary mixed walks a detour can be reached and left along
oppositely traversed access edges, so their contributions cancel.
Reversing detours permits negative coefficients. Thus every lattice
element can be added to the sum without changing endpoints. The exact
single missing winding integer belongs to the fixed-cycle model.
