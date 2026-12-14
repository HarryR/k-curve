# A canonical carry for affine addition

[Calibration](160_frobenius-calibration.md) · [Toolkit](../draft/lift_carry.py) · [Experiment](161_code/carry.py)

## Choosing the lift

Work on either side in its own orientation. Write $m$ for its odd prime
group order, $D=\mathrm{Fr}-1$, and $B=\ker D$. On the cyclic group
$\ker D^2$ of order $m^2$, $D$ acts by $mu$ where $u$ is a unit modulo
$m$. Note 160 computes this coefficient by lifting the cube root of unity.
The projection is $D$, and the kernel is the original affine group $B$
including infinity.

No choice of lift over a nonzero $P$ is invariant under Frobenius.
Frobenius sends each candidate $Q$ to $Q+P$. We can still choose a
reproducible lift once we specify a frame.

Fix $G$ and any $Q$ over $G$. Put
$$
T(a)=a^m\bmod m^2,\qquad S([a]G)=[T(a)]Q.
$$
This includes $S(O)=O$. The binomial theorem makes $T$ independent of
the representative modulo $m$, and $T(ab)=T(a)T(b)$. Thus
$S([a]P)=[T(a)]S(P)$ for every $P$. This scaling rule determines the
whole section from one lift. Replacing $Q$ by $Q+[t]G$ changes $S(P)$
by $[t]P$. Changing the generator gives the same family of sections.

### From extension coordinates without a scalar label

For the small curves we can fix a polynomial basis and order the
coefficient tuples of $(x,y)$ lexicographically. Let $U(P)$ be the
least lift over $P$, with $U(O)=O$. Given **any** witness $DQ=P$,
the lifts over $[a]P$ are $[a]Q+[j][a]P$ for $a\ne0$ and $P\ne O$.
Average away the dependence of the scaling law on this ordering:
$$
S(P)=[(m-1)^{-1}]\sum_{a\in\mathbb F_m^*}
[T(a)^{-1}]U([a]P).
$$
Inverses here are modulo $m^2$. Applying $D$ returns $P$, and reindexing
by $a\mapsto ab$ proves the scaling rule for each unit $b$. This selects
a section relative to the field representation. The raw minimum alone
need not respect scaling.

The experiment samples a primitive extension point and projects it to
get test inputs. For a specified nonzero toy target one could repeat
until the projection matches, or solve $DQ=P$ directly. The normalization
routine requires a witness and visits $m(m-1)$ candidates. Even a single
dense witness has field degree $m$. This is an existence demonstration
with substantial costs.

## The carry survives the choice of frame

Use the sign convention
$$
C(P,R)=S(P)+S(R)-S(P+R)\in B.
$$
All changes $S(P)\mapsto S(P)+[t]P$ cancel. Hence the carry is canonical
within the scaling rule, even if we change the basis or starting lift.
An arbitrary section changed by $f$ would add
$f(P)+f(R)-f(P+R)$ to the carry.

For an arbitrary point $P$ and two **known relative multipliers**,
$$
C([a]P,[b]P)=[c(a,b)]P,\qquad
c(a,b)=u^{-1}\frac{T(a)+T(b)-T(a+b)}{m}\pmod m.
$$
The numerator is divisible by $m$ and $[mu]Q=G$ explains the unit.
Only modular powers, exact division and base point multiplication are
needed. In particular the scalar of $P$ relative to a privileged generator
can remain unknown.

On the order-13 side over $\mathbb F_7$, take $P=(5,3)$.
The experiment gives $C(P,2P)=[9]P=(6,3)$. Adding $P$ thirteen times
starting at infinity accumulates $(2,5)$ in the kernel. In general
$$
\sum_{i=0}^{m-1} C([i]P,P)=[m]S(P)=[u^{-1}]P.
$$
This is nonzero for $P\ne O$. Grouping the steps differently preserves
the total because the terms telescope:
$$
C(P,R)+C(P+R,V)=C(R,V)+C(P,R+V).
$$

## Moving a triangle and moving one lift

Scaling the entire triangle gives $C([v]P,[v]R)=[v]C(P,R)$.
This includes doubling, sign reversal and every CM action. For a single
lift there is an additional discrepancy. If the exact command $\alpha$
acts by $x\bmod m^2$ and $v=x\bmod m$, put
$$
\alpha S(P)-S(\alpha P)=[d(\alpha)]P,\qquad
d(\alpha)=u^{-1}(x-T(v))/m\pmod m.
$$
For a unit, $d=vj$ with the Frobenius displacement $j$ of note 160.
The formula also works for nonunits. For $\beta$ acting by $w$,
expansion gives
$$
d(\alpha\beta)=v d(\beta)+w d(\alpha),\qquad
d(\alpha+\beta)=d(\alpha)+d(\beta)+c(v,w).
$$
In particular $C(P,P)=[d(2)]P$, $d(\omega)=0$ and $d(\mathrm{Fr})=1$.
On the order-97 side $d(2)=32$ and $d(H^2)=22$ even though both
actions double the base point. This reproduces the difference of $-10$
in note 160. Both actions double an existing carry.

## An asymmetric triangle on 97/79

Take the paired command $H^2$ with $H=6+3\omega$, conjugating on the
companion. For $P\ne O$ the two normalized triangles give

| Group order | $H^2$ multiplier $r$ | $C(P,[r]P)$ |
|---|---:|---|
| 97 | 2 | $[76]P$ |
| 79 | 11 | $O$ |

A vanishing carry means $T(1)+T(r)=T(1+r)$ modulo $m^2$.
Besides the degenerate cases $0,-1$, the two primitive cube roots always
work since their Teichmüller lifts satisfy the same quadratic. These
exhaust the zeros at 97. At 79 six additional ratios occur:
$11,32,36,42,46,67$. They are exactly the ratios of ordered pairs of
distinct entries of $(1,11,-12)$. Indeed $S$ is odd, so zero carry
means the three lifted edges close. Permuting the edges and rescaling
the first to one preserves closure. This is one extra triangle up to
these symmetries. The coincidence with the paired command is specific
to this test and gives no general rule for larger curves.

## What remains unknown

For $Y=[a]G+[b]R$,
$$
[a]S(G)+[b]S(R)-S(Y)
=[d(a)]G+[d(b)]R+C([a]G,[b]R).
$$
Both individual terms are cheap even when $R$ is supplied only as an
affine point. The mixed carry is the outstanding term. If $R=[r]G$ with
known $r$, it costs $O(\log m)$ modular multiplications and group
operations for reduced inputs, using $c(a,br)$. For unrelated affine
inputs this argument supplies no polylogarithmic evaluator. The carry
is determined by the points once the scaling rule is fixed. Recovering
the history of independently chosen lifts remains a separate question.

Run `python3 -Werror -m notes.161_code.carry`. The degree-7 and degree-13
tests use extension coordinates, check every pair under three lift choices,
and check every triple for associativity and scaling. The 97/79 test
enumerates ratios. The four named k1 checks verify symbolic command
identities only.
