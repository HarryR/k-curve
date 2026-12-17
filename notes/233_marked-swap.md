# A swap between cubic folds records their order

Take the [AUTOS rectangle](../AUTOS.md#row-rotation-and-pairing-targets)
through two [tower folds](232_frame-tower.md). Execute turn $b$ first,
then $a$. Exchange the two entries in column B **between** these
operations, keeping the translation mark fixed. For two synchronized
starts with known displacement, column A reads $a+b$ and column B
reads $b-a$ modulo three. Together these distinguish all nine ordered
words. Even with one start, the two registers of B retain the last turn
and the ordinary endpoint.

## What is being exchanged?

Work in one column, using $\Phi=\phi_A$ in A and $\Phi=\phi_B^2$ in B.
Write $T=I-\Phi$, $\bar T=I-\Phi^2$. As in [note 228](228_twin-rotation.md),

$$W(C,D)=(-D,C-D),\quad J(C,D)=(D,C),\quad JWJ=W^{-1}.$$

Define $L_+(P)=(P,-\Phi P)$ and $L_-(P)=(P,-\Phi^2P)$. On these two
graphs $W$ acts by $\Phi$ and $\Phi^2$ respectively. Every ordered pair
has a unique decomposition

$$
(C,D)=L_+(X)+L_-(Y),\qquad
(\Phi-\Phi^2)X=-D-\Phi^2 C,\qquad Y=C-X.
$$

Indeed $(\Phi-\Phi^2)^2=-3I$, invertible on the prime lines of order
greater than three. The marked update on arbitrary registers is

$$\mathcal F_a(R)=W^a\big(L_+(G)+(I-W)R\big).$$

The incoming point starts on $L_+$. Applying $J$ moves it to
$L_-(-\Phi P)$. The new mark still enters through $L_+$. Thus

$$\boxed{\mathcal F_a(JL_+(P))=
L_+(\Phi^a G)+L_-(\Phi^{2a}TP)}$$

because $-\Phi\bar T=T$. The first component of the decomposition
identifies the turn from the three marked points. The ordinary endpoint
is $X+\Phi^{-a}Y$. The test works even when $G+TP=O$.

Exchanging the entries only after the fold gives $JL_+(F_a(P))$,
whose $L_+$ component is zero. Changing coordinates on the mark and
the action along with the registers also preserves the original
single-graph description. The separation requires a swap of the
incoming state relative to the fixed mark.

## Two folds and two synchronized starts

Use two ordered rows $P,P'$ of paired points as starts, each with
its own graph register. Let $\Delta=P'-P$ be known and nonzero in
both columns. Apply the inner turn $b$ to both copies, exchange the B
entries within each copy, then apply the outer turn $a$. Subtract the
first registers of the two copies in the original order. The common
translations cancel. With subscripts indicating the column, the result is

$$\Delta'_A=T_A^2\Phi_A^{a+b}\Delta_A,\qquad
  \Delta'_B=T_B^2\Phi_B^{b-a}\Delta_B.$$

Each comparison against the three rotations of $T^2\Delta$ gives a
trit. The matrix with rows $(1,1)$ and $(-1,1)$ has determinant two,
invertible modulo three. For example $(a,b)=(1,0)$ and $(0,1)$ have
equal A readings and opposite B phases. With no internal swap both
columns read the sum.

The pairing version uses the componentwise product for addition and
the [target turn](228_twin-rotation.md) $W_T(x,y)=(y^{-1},xy^{-1})$.
For paired register values $x,y$ and CM eigenvalue $\lambda$,
$(yx^{\lambda^2})^{-1}$ is the image of $(\Phi-\Phi^2)X$.

## One boundary in a longer word

Split $w=uv$ with the outer block $u$ of length $k$ written first.
Execute $v$, swap, then execute $u$. Let $s_u,s_v$ be the two sums of
turns modulo three. Write $F_u(Z)=B_u+T^k\Phi^{s_u}Z$. Iterating the
decomposition gives in the swapped column

$$X=B_u,\qquad Y=-\Phi\bar T^k\Phi^{2s_u}F_v(P).$$

So a single start exposes the translation of the **whole outer block**.
If its total turn is available, the ordinary endpoint is
$X+(-\Phi)^{k-1}\Phi^{-s_u}Y$. With two starts the displacement in B
has known factor $-\Phi\bar T^kT^{|v|}$ and phase $s_v-s_u$. Column A
again reads $s_u+s_v$. For a fixed interior boundary the two displacement
readings leave exactly $3^{|w|-2}$ words per result. This count applies
to the displacements alone. The translation $B_u$ retains order information.

## How long does the translation distinguish words?

Use the coefficient lift $t=1-\omega$. Let $s_j$ be the cumulative
turn through letter $j$, numbering letters from zero at the outer end.
Then $B_u$ has lifted coefficient $b_u=\sum_{j<k}t^j\omega^{s_j}$.
At the first disagreement $j$ of two words the difference of unit
coefficients is divisible by $t$ exactly once. Every later term of the
difference is divisible by $t^{j+2}$. Thus the two lifted offsets
differ and their difference has valuation exactly $j+1$.

Suppose the projection has period ideal $(L)$ of norm $M$ coprime to
three. This includes either column separately and the common cover.
A collision requires $tL\mid b_u-b_v$. The distance between distinct
cube roots is $\sqrt 3$, so a collision requires

$$\sqrt{3M}\le |b_u-b_v|\le
\sqrt 3\,\frac{3^{k/2}-1}{\sqrt 3-1}.$$

Consequently **all $3^k$ offsets are distinct** whenever
$3^{k/2}<1+(\sqrt 3-1)\sqrt M$. In particular a word count up to
$(\sqrt 3-1)^2 M$ suffices. This is a capacity bound for the observed
translation. Inverting the finite observation efficiently is a separate
question. It guarantees three turns on either toy column and seven
when both columns carry the swapped experiment. For the one-column
swap only B directly supplies this isolated translation.

## What can an ordinary endpoint reproduce?

Let $N_h$ count the distinct joint offsets of length $h$ on the marked
79/97 pair. With outermost turn written first, the offset of a word
of length $h$ equals its length-$(h-1)$ prefix offset plus
$T^{h-1}\Phi^sG$, where $s$ is the full turn sum. For each prefix the
last letter can set $s$ arbitrarily. The linear parts for the three
sums are distinct. Hence there are exactly $3N_{h-1}$ ordinary affine
actions at depth $h$.

| Depth | Joint offsets / words | Ordinary affine actions / words |
|---:|---:|---:|
| 7 | 2,187 / 2,187 | 2,187 / 2,187 |
| 8 | 6,019 / 6,561 | 6,561 / 6,561 |
| 9 | 7,663 / 19,683 | 18,057 / 19,683 |

In particular the words $000000000$ and $212020011$ have the same
linear part. Their lifted offsets differ by $(2+\omega)L$ for the
common period $L=47-54\omega$. They agree on **every ordinary starting
row**, including any number of synchronized starts. Their last turns
are 0 and 2. Swapping immediately before that final fold distinguishes
them. No function of the ordinary endpoints can reproduce this
distinction for both histories.

The construction uses constant extra registers per column during a
controlled walk. It requires the chosen boundary during the walk.
The result leaves the cost of locating a fresh endpoint in the
original seed family open.

## Verification

The [toy checks](233_code/marked_swap.py) cover every one-step input in
each column, all interior cuts of words through depth five, all nine
two-turn words in the two actual pairing targets, and all ordinary
actions through depth nine. Run `python3 -Werror notes/233_code/marked_swap.py`.
