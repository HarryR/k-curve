# Transfer without an index

[Toolkit](../draft/cover_map.py) · [Experiment](127_code/no_index.py) ·
[Indexed transfer](126_affine-transfer.md) · [Seeded construction](128_seeded-construction.md)

There are two different inputs to the same geometric construction.
A walk that keeps its address has everything it needs. An external
affine point requires a location in the marked lattice. Even a
hypothetical transfer returning **only the target point** would
suffice to reconstruct the source address with logarithmically many
calls. The reason is the geometry of doubling at a cell boundary.

## Keep one address during construction

```python
from draft import CoverPointMap, Eis, EisensteinCover

cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
mapping = CoverPointMap(cover, indexed=False)
z = Eis(6, 3)
assert cover.points(z) == ((25, 67), (27, 26))
hit = mapping.to_inner(z)
assert hit.point == (82, 92)
assert hit.address == Eis(-5, -5)
assert mapping.to_outer(hit.address, shift=hit.return_shift).point == (25, 67)
assert mapping.orbit_counts == (0, 0)
```

The first projection keeps the existing visit. The nearest transfer
centers $z$ modulo the source period before reading it on the target.
Neither operation visits other sites. Keeping $z$ modulo the common
period costs two bounded integers per active configuration. The
experiment disables the point search when testing this path.

## A bare point without a table

With the same mapping, `mapping.to_inner((25, 67))` gives exactly the
same result. To locate a bare point on demand, explore one sixth of
the hexagonal rings about the mark. Ring $d$ has representatives
$d+j\omega$ for $0\le j<d$. Each ring starts one marked step beyond
the preceding start. The remaining sites advance by the rotated mark.
The companion uses the conjugate rotation.

The first $x^3$ match locates the sixfold orbit. Center its address
and select the unit matching both coordinates. To see why the search
ends, write $A$ for the source period and $n=|A|^2$. Every centered
site has norm at most $n/3$, while the ring has

$$
|d+j\omega|^2=(j-d/2)^2+3d^2/4.
$$

Thus $d\le\lfloor 2\sqrt n/3\rfloor$. Some representatives may fall
outside the central cell. Centering a match gives the correct result
even in that case. Space stays constant in the number of sites. The
worst-case search is still linear in $n$. Repeated bare-point queries
may benefit from building the index once.

## Does a point-only output make the problem easier?

Let $T$ be the exact nearest transfer with fixed marks and zero shift.
Suppose we receive only the target affine coordinates from $T$.
Write $r_i$ for the unknown centered address of $[2^i]P$. Then

$$
2r_i=r_{i+1}+Aq_i,\qquad q_i\in\{0,\pm1,\pm\omega,\pm\omega^2\}.
$$

The bound follows from the hexagonal circumradius as in
[note 112](112_paired-domains.md). On the target curve let $Y_i=T([2^i]P)$.
The point $Y_{i+1}-2Y_i$ is the projection of $-Aq_i$. As the two
periods differ by one, these seven possibilities are just the identity
and six oriented neighbours of the target mark. They are distinct under
the split prime assumptions. This comparison needs no scalar labels
on either curve. In the reverse direction the sign of the unit changes.

After $m$ crossings, put $s_m=2^{m-1}q_0+\cdots+q_{m-1}$. Then

$$
r_0=\frac{A s_m}{2^m}+\frac{r_m}{2^m},\qquad
\left|\frac{r_m}{2^m}\right|\le \frac{\sqrt{n/3}}{2^m}.
$$

When $3\cdot 4^m>4n$ the last term has length below half the unit
spacing. Nearest Eisenstein rounding recovers $r_0$ uniquely. Reading
$r_0$ modulo the source period in its marked scalar frame then gives
the source label. Conversely, a supplied source label gives the
transfer by centering and projecting.

This is a reduction for this particular nearest rule. It does not
establish a lower bound on the cost of point location. A polylogarithmic
affine-only evaluator would give a polylogarithmic discrete logarithm
on these marked groups. The exact geometry explains the equivalence
without providing such an evaluator.

## The 97-site example

For $P=(25,67)$ the four crossings are $1+\omega,0,-1,1+\omega$.
They give $s_4=7+9\omega$, so $A s_4=-83-78\omega$. The nearest
Eisenstein integer to $(-83-78\omega)/16$ is $-5-5\omega$.
This recovers the same address using five transferred points.

| Crossings observed | Distinct histories out of 97 | Distinct histories out of 79 |
|---:|---:|---:|
| 1 | 7 | 7 |
| 2 | 31 | 31 |
| 3 | 91 | 73 |
| 4 | 97 | 79 |

The checks project and reverse every point on each test grid without
an index. Separate verification arrays hold reference outputs only
for the experiment. The single-point commands now use the unindexed mode.

```sh
python3 -Werror -m notes.127_code.no_index
python3 -Werror -m notes.126_code.transfer --outer 25 67
```
