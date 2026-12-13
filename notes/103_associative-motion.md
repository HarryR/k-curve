# Associative motion with a turning frame

Run `python3 -m notes.103_code.associative --example` from the repository
root. Omit `--example` for the [full checks](103_code/associative.py).
We work on $E_b:y^2=x^3+b$ over a split prime field with $p>6$.

[Note 102](102_relative-addition.md) powered a fixed translation while
keeping the sum of chord slopes. Here a command means **move by a point
in the current frame, then turn the frame by a signed number of ticks**.
The order of two commands can matter even when their parentheses do not.

## One loop, three observations

Use $p=79$, $b=3$, $N=97$, $Q=(25,67)$. Write
$u\cdot(x,y)=(u^2x,u^3y)$ and $u\cdot O=O$. Choose $u=-\beta^2=56$,
where $\beta=55$ is the toolkit's cube root of unity. One positive
tick acts by $(x,y)\mapsto(\beta x,-y)$, combining CM and negation.
It has order six. The inverse tick uses $u^{-1}=24$.

Start at $P=u^{-2}\cdot Q=(32,67)$. Here $P+Q=u\cdot P$.
Moving by the same **local** $Q$ each time and turning one tick gives
the world steps $Q,u\cdot Q,\ldots,u^5\cdot Q$. The vertices are

$$
(32,67)\to(22,12)\to(25,67)\to(32,12)\to(22,67)\to(25,12)\to(32,67).
$$

To visit those vertices backwards, start at the same $P$, take the
local step $u^{-1}\cdot P-P=(22,67)$ and turn **minus** one tick each time.

| After six commands | Forward | Backward |
|---|---|---|
| Point and reduced frame | $P,1$ | $P,1$ |
| Frame ticks modulo twelve | $6$ | $6$ |
| Signed frame ticks | $+6$ | $-6$ |
| Six additive chord readings in $\mathbb F_{79}$ | $(0,0,0,0,0,48)$ | $(0,0,0,0,0,48)$ |
| Integer quaternion area $(A,D)$ | $(18,18,18,-18,-18,-18)$ | $(-18,-18,-18,18,18,18)$ |

The sixth coefficient detects a circuit that the slope misses. The area
also detects traversal direction. The signed tick count is carried from
the commands. A frame alone only gives that count modulo six. Keeping
it modulo twelve gives the double cover. This distinguishes one revolution
from zero, but $+6\equiv-6\pmod{12}$. Keeping it in $\mathbb Z$ unrolls
the frame and separates both directions. Frame turns and laps around
the order-97 translation cycle are separate quantities.

## The binary law

Store $(T,a,k)$ with displacement $T$, a series
$a=1+a_1t+\cdots+a_6t^6\bmod t^7$ and signed ticks $k$. Let $F(A,B)$
be the normalized chord series below. For a left block followed by a
right block, set $v=u^k$, $U'=v\cdot U$, and use

$$
\boxed{(T,a,k)\star(U,c,j)=
(T+U',\,a(t)c(vt)F(T,U'),\,k+j).}
$$

The identity is $(O,1,0)$. A local command is $(Q,1,k)$. Place
$(P,1,0)$ on the left of the powered command to initialize the walk.
For example, squaring $(Q,1,1)$ yields displacement $Q+u\cdot Q$ and
two ticks. To make four steps, join that block to a copy rotated by
two ticks. To make six, append the two-step block in the four-tick frame.
A turn followed by a translation moves by $u\cdot Q$, whereas the
opposite order moves by $Q$.

The two identities needed for associativity are

$$
\begin{aligned}
F(A,B)F(A+B,C)&=F(B,C)F(A,B+C),\\
F(v\cdot A,v\cdot B)(t)&=F(A,B)(vt).
\end{aligned}
$$

The first makes the zero-turn law associative. The second makes each
frame change an automorphism of that law. Hence $\star$ is their
semidirect product. For three blocks the displacements in the first
frame are $T,u^k\cdot U,u^{k+j}\cdot V$ under either grouping.
Their series agree by the first identity. Setting every tick to zero
recovers ordinary addition and, in degree one, the slope accumulator.

### Constructing the six coefficients

Use the line function of [note 97](97_chord-telescoping.md) at the
identity with local parameter $t=-X/Y$. Write $X=t^{-2}H$,
$Y=-t^{-3}H$. Then $H^2=H^3+bt^6$ gives $H=1-bt^6+O(t^{12})$.

* If either input is $O$, use $F=1$.
* For a vertical chord, including a vertical tangent, normalize
  $t^2(X-x_A)$ to get $F=1-x_A t^2-bt^6$.
* Otherwise let $R=A+B$ and $Y=mX+\nu$ be the secant or tangent.
  Normalizing $-t(Y-mX-\nu)/(X-x_R)$ gives
  $F=(1+mt+\nu t^3)/(1-x_Rt^2)\bmod t^7$.
  The two occurrences of $-bt^6$ cancel in the quotient at this precision.

Before stripping leading powers, the functions have divisor
$[A]+[B]-[A+B]-[O]$. Both products in the first identity have the same
divisor, hence differ by a constant. Normalizing at $O$ removes that
constant and the same leading power on both sides. The second identity
follows from the weights of $m,x_R,\nu,b$, respectively $1,2,3,6$.
It also transports the series between common models as in note 102
if $b$ changes to $v^6 b$.

### What survives accumulation?

Write $h_i(f)=[t^i]\,tf'/f$. Products become sums, and the triangular
recursion $h_i=i f_i-\sum_{j=1}^{i-1}h_j f_{i-j}$ is invertible for
$p>6$. For $R=A+B$ one gets

$$
\begin{aligned}
V(x,y)&=(x,-y,x^2,-xy,x^3+3b),\qquad V(O)=0,\\
h(F(A,B))&=\big(m(A,B),\, V(R)-V(A)-V(B)\big).
\end{aligned}
$$

For a nonvertical chord the three abscissae are roots, with multiplicity,
of $z^3-m^2z^2-2m\nu z+b-\nu^2$. Their first three power sums are
$m^2,m^4+4m\nu,m^6+6m^3\nu+3(\nu^2-b)$. Substitution into the logarithmic
derivative gives the even channels. The odd channels beyond the slope
use the ordinates $y_A,y_B,-y_R$ on that line and give
$m^3+3\nu,m^5+5m^2\nu$. The vertical formula gives
$(0,-2x,0,-2x^2,0,-2x^3-6b)$ directly.

Thus the extra five channels telescope. When $p\nmid N$, prepend the
slope primitive $Z$ of note 97 to $V$ to obtain $W=(Z,V)$. For a walk
from $P$ to $R$ with world steps $T_i$ the readings are exactly

$$
h=W(R)-W(P)-\sum_i W(T_i).
$$

They retain the sum of the step features. Permuting the same world steps
preserves this sum. This explains why the two loops agree. More explicitly,
$W_i(u\cdot Q)=u^i W_i(Q)$ by the weights above and the binary definition
of $Z$. Summing over six frames cancels weights one through five. Weight
six gives $-6(x_Q^3+3b)=48\bmod79$, or $f_6=8$ since all lower terms vanish.
After 79 such loops the series resets while the integer area is 79 times
the one-loop area.

### Translation with the turn switched off

Use $P=4Q=(39,25)$ and repeat $(Q,1,0)$ for $L$ steps.

| $L$ | Endpoint $R$ | $h_1,\ldots,h_6$ | $L\bmod79$ |
|---:|---|---|---:|
| 3 | $(50,5)$ | $(30,15,63,52,62,56)$ | 3 |
| 100 | $(50,5)$ | $(74,39,5,20,34,42)$ | 21 |
| 7666 | $(50,5)$ | $(30,15,63,52,62,56)$ | 3 |

If the series was **observed** and $x_Q\ne0$, then
$L=(x_R-x_P-h_2)/x_Q\bmod p$ using zero coordinates at $O$.
Use $h_3$ with $-y$ when $x_Q=0$ and $Q\ne O$. For the first row,
$(50-39-15)/25=3\bmod79$. With a known reference length to the same
endpoint, dividing the difference of residues by $N$ gives extra laps
modulo $p$ for a step of order $N$ prime to $p$. Adding $Np$ steps
leaves both endpoint and series unchanged. Endpoints alone supply no
measurement of $h_2$.

## Can the quaternion area use the same binary law?

Let $q(P)$ be the [Hurwitz lift](92_quaternion-area.md), with $q(O)=0$.
For lifted vectors use the two imaginary triples

$$
K(x,y)=(\bar x y-\bar y x,\ x\bar y-y\bar x).
$$

### Six tests exclude a direct additive correction

For an actual step $T$ starting at $P$, put
$C(P,T)=K(q(P),q(P+T))$. To use $(P,a)+(T,c)=(P+T,a+c+C(P,T))$,
every associativity defect

$$
D_i=C(iQ,Q)+C((i+1)Q,Q)-C(Q,Q)-C(iQ,2Q)
$$

would have to vanish. Already $D_1=(-14,-32,-36,-8,34,-36)$.
The matrix with rows $D_2,\ldots,D_7$ has determinant $-376862720$,
or $65\bmod79$. Consequently **no nonzero fixed linear combination**
of the six components passes even these tests over $\mathbb Q$ or
$\mathbb F_{79}$ on this curve. Adding an endpoint coboundary leaves
the defect unchanged.

More generally, a normalized associative additive correction depending
only on two points defines a central extension of a cyclic group. Such
an extension is abelian since every element is a power of one lifted
generator times a central element. This conflicts with the order test
from [note 95](95_endpoint-recovery.md). From $Q$, taking $Q,2Q$ gives
$(14,6,38,26,-30,10)$, while $2Q,Q$ gives $(11,9,-1,5,3,13)$.
Both finish at $4Q$.

### Two associative laws that keep the actual area

**Observed arcs.** Let $S=\sum_i K(x_i,x_{i+1})$,
$d=x_{\rm end}-x_{\rm start}$ and
$B=S-K(x_{\rm start},x_{\rm end})$. Consecutive lifted arcs join by

$$
(d,B)\diamond(e,D)=(d+e,B+D+K(d,e)).
$$

Expanding the chord through the common vertex proves the formula.
Bilinearity gives the same three cross terms under either grouping.
Reversal sends $(d,B)$ to $(-d,-B)$. For $Q,2Q,3Q,4Q$ one gets
$B=(5,-19,9,21,1,-5)$. A single straight edge has $B=0$, so powering
one such edge gives only $(Ld,0)$. Elliptic translation changes the
lifted displacement from edge to edge.

**Blocks applicable at any start.** For translations let a block carry
its net step $T$ and the function $f(P)$ giving its area from $P$. Then

$$
(T,f)\circ(U,g)=(T+U,\ P\mapsto f(P)+g(P+T)).
$$

Both groupings add $f(P)+g(P+T)+h(P+T+U)$. This law powers the real
translation step $(Q,C(\cdot,Q))$. A table implementation shifts the
second array before adding. Each of the six scalar profiles has cyclic
shift rank 97 modulo 1009, hence also over the rationals.

In fact, for prime $N$ a nonconstant rational profile with nonzero sum
has full shift rank. Its coefficient polynomial of degree below $N$
is divisible by neither $z-1$ nor the irreducible
$1+z+\cdots+z^{N-1}$. It is therefore a unit modulo $z^N-1$ and
its shifts span the whole space. Here all six vanish at $O$ and their
sums are $(-66,-10,10,-230,218,78)$. This rules out a small rational
linear space of functions closed under all shifts and containing even
one such profile. It leaves open nonlinear evaluation at a single start.

### A short exact calculation for turning walks

When a fixed local command turns by $v=u^k\ne1$, let $r$ be its order
in $\{2,3,6\}$. The endomorphism $1+v+\cdots+v^{r-1}$ vanishes.
For order two this pairs a point with its negative, for order three
the three CM images lie on a horizontal line with multiplicities,
and for order six opposite terms cancel. Thus the **point and frame**
repeat after $r$ moves at any start. The unwrapped count keeps growing.

Write $L=ar+s$ with $0\le s<r$. Compute the lifted prefix areas for
one circuit and return $a S_r+S_s$. This retains all six integer
components with at most six actual edges and one integer scaling.
The zero-turn case lacks that cancellation. On the marked translation
the corresponding circuit has 97 edges.

## Costs and checks

For $L>0$ put $s=\operatorname{bitlength}(L)$. The binary routine uses
$s-1+\operatorname{popcount}(L)$ merges including initialization at $P$.
A merge uses one curve addition, independent slope arithmetic, two
degree-six truncated products (28 coefficient products each in the
reference code), and a fixed amount of frame and line arithmetic.
The signed counter also uses integer additions on $O(s)$ bits for
bounded command ticks. A length of $2^{256}-1$ takes 511 merges.

| Quantity | Work | State or setup |
|---|---|---|
| Point, chord series and frame for a repeated command | $O(\log L)$ group and field operations | Fixed field storage, plus length and signed counter |
| Integer area for a repeated nonzero turn modulo six | At most six edges and integer scaling | At most seven prefixes |
| Integer area for observed arcs | One constant-size join per junction | One displacement and six integers per summary |
| Integer area for pure translation, full profile powering | $O(N\log L)$ integer vector operations | $O(N)$ entries |
| Fixed translation with indexed cycle prefixes | $O(N)$ setup, then indexed differences and turn scaling | $O(N)$ entries and a known start index |

Integer totals grow with the bit length of the duration. The full-profile
method illustrates composition. Indexed prefixes are cheaper for a single
calibrated translation. A uniform polylogarithmic method for that original
integer area with no cycle-sized setup remains open.

The exhaustive run verifies the chord identities on all point pairs and
triples on four curves of orders 13, 21, 12 and 97, including vertical
tangents. It checks 18,915 fixed-step walks, common-frame rescaling,
7,566 turning walks and 216 mixed frame triples. The area controls
compare observed splits and reversals against [note 93](93_signed-volume.md),
test the two orders of unequal steps, and compare binary profiles with
whole circuits plus directly summed remainders through $2^{256}-1$.
