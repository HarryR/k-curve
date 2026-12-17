# Named companion pairs and the four order tables

[Parameters](../draft/parameters.py) · [Factor lookup](../draft/orders.py) ·
[Checks](210_code/orders.py) · [Factors and sums](209_factors-and-sums.md)

For an outer curve over $\mathbb F_p$ of order $q$, its companion is
over $\mathbb F_q$ of order $p$. The first column of the
[point rectangle](../AUTOS.md) uses the $q$ factors. The second uses
the $p$ factors. The minus sign selects the split scalar group and
the plus sign selects the quadratic norm-one group.

```python
from math import prod
from draft import Curve, CompanionPair, EisensteinCover

name = "secp256k1"
cover = EisensteinCover.named(name)
E, F = cover.pair.curve, cover.pair.companion
A, B = cover.marks
f = cover.order_factors
assert f == Curve.named(name).order_factors == CompanionPair.named(name).order_factors
assert (f.p, f.q) == (E.p, E.order) == (F.order, F.p)
assert f.q_minus[2] == 6 and f.p_plus[2] == 4
assert prod(r**e for r, e in f.p_plus.items()) == E.p + 1
assert cover.swapped().order_factors.p_plus == f.q_plus
```

## Model and mark conventions

The [parameter table](../draft/parameters.py) keeps the named outer
equation and its generator. For each companion it records the model
and mark previously selected by the constructor in [note 129](129_k1-common-phase.md).
The companion uses the first matching sextic class and the first valid
abscissa with the smaller root. These are toolkit choices. A curve
order alone does not specify a generator. The full hexadecimal
coordinates and the prime factors are stored alongside each other.

| Outer name | Outer b | Companion b | Companion mark x | $v_2(p-1)$ | $v_2(p+1)$ | $v_2(q-1)$ | $v_2(q+1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| secp160k1 | 7 | 32 | 1 | 1 | 2 | 1 | 2 |
| secp192k1 | 3 | 32 | 2 | 1 | 3 | 2 | 1 |
| secp224k1 | 5 | 6 | 1 | 2 | 1 | 1 | 3 |
| secp256k1 | 7 | 7 | 1 | 1 | 4 | 6 | 1 |

## Reusing the data

Each of `p_minus`, `p_plus`, `q_minus` and `q_plus` returns a fresh
dictionary mapping a prime to its exponent. The lookup uses the
integer being factored, so reconstructing a curve without its name
still finds the table. For other integers the first access to that
specific order invokes SymPy factorization, which may be slow on large
inputs. Constructing the curve does not start any factorization.

`TangentWalk` and `SexticTour` use the minus tables automatically.
They also accept explicit prime-to-exponent mappings or the original
repeated factors. The legacy `draft.k1_phase.FACTORS` keeps its
original ordering of $q-1$ followed by $p-1$.

Run `python3 -Werror -m notes.210_code.orders` to check the prime
powers, both orientations, marks, group orders and walk interfaces.
The test disables the fallback factorizer for the named pairs.
