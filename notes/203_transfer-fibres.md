# What does the companion point represent?

[Transfer implementation](../draft/cm_transfer.py) · [Checks](203_code/fibres.py) ·
[Original six-bit construction](202_cm-transfer.md) · [Marked cover](123_inside-out.md)

The output represents **a target CM orbit and an orientation within it**.
The tag selects which source orbit was sent there. The two curves have
independent addition laws. The encoder never consults the marks, so
changing a generator changes the reported scalar labels without moving
either point.

## Follow two inputs through one output

Use the marks $G=(50,5)$ on $E:y^2=x^3+3$ over field 79 and
$H=(1,43)$ on $F:y^2=x^3+5$ over field 97. Their orders are 97 and 79.
Use the default outer-to-inner encoder of note 202.

| Quantity | First input | Second input |
|---|---|---|
| Source point | $(25,67)=[14]G$ | $(53,53)=[15]G$ |
| Sorted source x orbit | 22, 25, 32 | 34, 53, 71 |
| Minimum $m$ | 22 | 34 |
| Parameter $t$ after skipping 24 | 22 | 35 |
| Candidate | A | B |
| Unrotated target point | $(8,41)$ | $(8,41)$ |
| Source rotation and root | $i=1$, larger y | $i=1$, larger y |
| Target point | $(86,56)=[76]H$ | $(86,56)=[76]H$ |
| Raw tag | 4 | 5 |
| Compact rank | 0 | 1 |
| Common tick of this pair | 2051 | 7581 |

Here $55m$ modulo 79 gives the original x in both rows. The target
uses the inverse rotation, so $8/61=86$ modulo 97. The larger root
is $97-41=56$. The unrotated 8 has zero-based rank 1 among 3, 8, 86.
Both source minima fit in block zero. Thus the raw tag
$12\cdot\mathrm{block}+4\cdot\mathrm{rank}+\mathrm{branch}$
is 4 or 5. In particular the raw rank describes the starting target
abscissa, not the rotation exponent.

The common ticks solve $t\equiv14$ or $15\pmod{97}$ and
$t\equiv76\pmod{79}$. These are labels of the resulting pairs,
computed here with known toy multiples. They are different from the
placement parameter in the table and are never needed for encoding.
The nearest rule in [note 127](127_transfer-without-an-index.md)
instead sends the first point to $(82,92)$. A historical companion
would depend on the walk. The target point alone cannot tell which
of the two displayed sources was used.

## How many bits does the fixed map need?

For a target $Q$, let $f(Q)$ be the number of sources whose point
output is $Q$. A fixed-width tag needs exactly
$\lceil\log_2\max_Q f(Q)\rceil$ bits. Any smaller alphabet collides
at the largest fibre. Conversely order the valid raw tags for each
$Q$ and send the zero-based position in that list. Both sides can
construct the list by testing the bounded set of raw tags against
the decoder. The list is unchanged under all six units, so the new
rank is invariant too.

The counts below include both identity points. Each column counts
**targets**, including targets outside the image.

| Direction and placement | 0 sources | 1 | 2 | 3 | Worst-case bits |
|---|---:|---:|---:|---:|---:|
| 97 → 79 default | 24 | 25 | 18 | 12 | 2 |
| 79 → 97 default | 30 | 55 | 12 | 0 | 1 |
| 97 → 79 with (1, 60) | 24 | 13 | 42 | 0 | 1 |
| 79 → 97 with (35, 93) | 18 | 79 | 0 | 0 | 0 |

If the receiver knows $Q$, a variable-width tag can use
$\lceil\log_2 f(Q)\rceil$ bits for that specific target. The compact
API returns an integer rank. Bit packing is left to the caller.

**A general improvement for the default map.** In note 202 the
minimum satisfies $m\le2p/3$ for source field size $p$. For target
field size $r\ge37$, Hasse gives
$2p/3\le 2(r+1+2\sqrt r)/3\le r-3\le2M$.
Thus there are at most two blocks and 24 raw tags. For $r<37$ the
source group has order $r$, hence fewer than six finite CM orbits.
Each maps bijectively onto its chosen orbit and contributes at most
one preimage per target. Consequently **five bits always suffice for
the default compact rank**. This upper bound may still be loose.
It does not require knowing the actual maximum fibre ahead of time.

## Changing the placement

Before splitting into blocks we can replace $m-1$ by
$(a(m-1)+b)\bmod p$ for nonzero $a$. Undo this permutation after
reconstructing the index. It depends only on the source orbit, so
it leaves the orientation law intact. The default is $(1,0)$.
I searched the toy parameters in increasing order of $a$ then $b$,
counting hits per target orbit. The two displayed choices reach the
counting minimum. The larger source needs at least one bit, and the
smaller source injects with none. These are two separately chosen
encoders. Use the matching decoder to reverse each one.

Finding good parameters by exhaustive search does not scale. Once
specified, applying a placement and inverting it still take
polylogarithmic time. The compact API trades extra square roots for
fewer bits. It does not scan a curve. Neither the toy placements nor
the sampled named pairs establish a general zero-bit construction.

```python
from draft import SeededWalk
from draft.cm_transfer import CMTransfer

pair = SeededWalk(3).cover.pair
codec = CMTransfer(pair)
assert codec.preimages((86, 56)) == [(4, (25, 67)), (5, (53, 53))]
assert codec.encode_compact((25, 67)) == ((86, 56), 0)
assert codec.decode_compact((86, 56), 1) == (53, 53)

small = CMTransfer(pair, reverse=True, placement=(35, 93))
Q, rank = small.encode_compact((86, 56))
assert Q == (5, 72) and rank == 0
assert small.decode_compact(Q, 0) == (86, 56)
```

Run `python3 -Werror -m notes.203_code.fibres` for every target and
source on the marked toy pair, invalid ranks, both CM generators and
sample round trips on the four named pairs.
