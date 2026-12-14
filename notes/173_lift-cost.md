# Cost of lifting, multiplying and lowering

[Reproduce](173_code/cost.py) · [Arithmetic jets](../draft/affine_jet.py) ·
[Descent](170_affine-multipliers.md)

For a known integer $k$ and any lift $X$ of $P$, lowering gives
$L([k]X)=[k]P$. If the only output is that affine point, the lifted
chain can be omitted. If a displacement matters, keep split coordinates
whenever possible.

## Operation counts

Write $n=\operatorname{bitlength}(p)$, $s=\operatorname{bitlength}(|k|)$,
$d=2,3$ for the coordinate precision, and $M(b),I(b)$ for the costs of
a modular multiplication and inversion at $b$ bits. We use ordinary
affine formulas with an inversion per generic group operation.

* The base binary chain uses about $s$ doublings and
  $\operatorname{popcount}(k)-1$ nontrivial additions. The lifted chain
  has similar counts at $dn$ bits. The respective costs are
  $O(s(M(n)+I(n)))$ and $O(s(M(dn)+I(dn)))$.
* For an arbitrary lift at depth two with a fixed model coefficient $B$,
  choose $X=x+pt$ and set $Y=y+p((X^3+B-y^2)/p)(2y)^{-1}\bmod p^2$.
  Cancel $p$ before inverting modulo $p$. This uses a constant number
  of operations for $y\ne0$. It chooses an ordinary coordinate digit.
* The toolkit's `lift` uses Teichmüller coordinates, requiring
  $O((d-1)n)$ modular multiplications for each of a fixed number of
  powers. `join` also projects to the torsion section before applying
  a specified tangent shift. That projection costs another pair of
  scalar chains for the coefficients of $\pi^{d-1}$.
* Plain reduction needs only two remainders for a finite lift.
  `lower` also validates the point and recomputes the Teichmüller
  model coefficient, so its measured cost includes a modular power.
* For full-length scalars the joint binary GLV scan uses roughly
  $n/2$ doublings and $3n/8$ additions under a random-bit heuristic,
  plus decomposition, the CM map and one table addition. The two short
  scalars have about half the **group order's** bit length.

## One local benchmark

Run `python3 -Werror -m notes.173_code.cost`. These are median wall
times in milliseconds from CPython 3.12.3, one warm-up and 15 seeded
variable-base secp256k1 samples with 256-bit scalars. Point generation
is outside the timer. The GLV routine uses `Curve.glv_reduce` and a
joint binary scan including setup. These are variable-time research
implementations. No fixed-base tables, projective coordinates or
optimized native library are used.

| Path | Median ms | Relative to affine GLV |
|---|---:|---:|
| Affine binary | 4.45 | 1.67× |
| Affine GLV | 2.66 | 1.00× |
| Simple Hensel lift, binary, lower at $p^2$ | 11.43 | 4.30× |
| Toolkit lift, binary, lower at $p^2$ | 12.02 | 4.52× |
| Toolkit lift, GLV, lower at $p^2$ | 7.88 | 2.96× |
| Prescribed tangent via join, binary, lower at $p^2$ | 22.88 | 8.60× |
| Toolkit lift, binary, lower at $p^3$ | 23.92 | 8.99× |
| Toolkit lift, GLV, lower at $p^3$ | 16.42 | 6.17× |
| Prescribed tangent via join, binary, lower at $p^3$ | 63.12 | 23.73× |

At $p^2$ the separate medians for toolkit lift, binary multiplication
and checked lowering were 1.06, 10.92 and 0.18 ms. The simple Hensel
lift alone took 0.017 ms with $B$ precomputed. Totals were timed
independently. Timings vary with machine and load.

## Which output do we need?

The base GLV relation $k=a+b\lambda\bmod q$ fixes the reduced result.
On an arbitrary lift the tangent multiplier is instead
$a+bT(\beta)\bmod p^{d-1}$, which need not equal $k$ there.
All 15 lifted GLV results at each depth agreed after lowering, and
all differed from the full integer multiple before lowering.

For a known split state $(P,t)$, the exact answer in split form is
$([k]P,kt\bmod p^{d-1})$. This costs one base multiplication and
one small modular product. With GLV the measured times were 2.58
and 2.60 ms, effectively the base cost within timing noise. These
figures exclude converting raw lifts to split form or reconstructing
raw coordinates. Every result was checked against splitting a full
lifted integer multiple. For a chain keep the split form throughout
and pay any necessary conversions only at the boundaries.
