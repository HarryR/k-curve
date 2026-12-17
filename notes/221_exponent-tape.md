# How little must we store to replay the exponent residues?

Assume one entry per qualifying abscissa in [note 220](220_paired-character-counts.md),
in increasing integer order. The requested output at ordinal $i$ is
$(t_{224},t_{256})$, the two cubic exponents. The curve parameters,
interval and orientation are shared. This choice of output matters.

## If replay time is free

Store the interval identifier and the enumeration rule. The tape is
deterministic, so no per-entry storage is necessary. To recover the
$i$th entry, repeat the filters up to the $i$th success. For an intermediate
tradeoff, store the high-part counter at every $K$th success. Each counter
fits in 19 bits because the final six bits of the 25-bit suffix are forced
by the binary remainder. At $K=256$ the first interval takes 482 counters,
or 1,145 bytes packed. Replay skips at most 255 subsequent successes,
with a variable number of rejected candidates in between.

## If we want a direct read

Encode the pair as $d=3t_{224}+t_{256}$. For arbitrary strings of $N$
such digits, an injective fixed-length code needs at least
$\lceil N\log_2 9\rceil$ bits by counting. This bound is for arbitrary
strings. A reproducible enumeration can be much shorter.

| Layout for 123,267 entries | Payload bytes |
|---|---:|
| Two bits per trit | 61,634 |
| 58 base-nine digits per 23 bytes, short final block | 48,882 |
| One base-nine integer for the whole tape | 48,844 |

The block layout costs 38 extra bytes over the whole integer. Read
block $\lfloor i/58\rfloor$ as a little-endian integer $D$ and take
$\lfloor D/9^{i\bmod58}\rfloor\bmod9$. Divide by three with remainder
to reconstruct the pair. This assumes the entry count is known.
Looking up an entry **by abscissa** additionally needs its rank among
accepted inputs or a replay of the filters.

## Can the sextic labels save space?

Use the generator interval to fit empirical digit frequencies, either
globally or separately for each of 36 paired sextic classes. Freeze both
models and sum $-\log_2 P(d)$ on each interval. Give the conditional
model both sextic labels at no cost. These are ideal lengths before
model storage or coding overhead.

| Interval | Global bits | Conditional bits | Conditional saving |
|---|---:|---:|---:|
| Generator (fit) | 390,739.53 | 390,523.47 | 216.06 bits |
| Adjacent (held out) | 391,136.51 | 391,326.99 | −190.48 bits |

The apparent gain did not transfer. This tests one frequency model.
The table discards sequence order, so it cannot detect savings from
successive entries being related.

## If the target is a larger exponent

On the equal-norm subset, $r=T^j$ with $j\bmod9$ and $t=j\bmod3$.
Given $t$, the missing digit is $\lfloor j/3\rfloor\in\{0,1,2\}$.
For a general nonzero ratio in the group of order 63, a cubic label
leaves 21 possibilities. More generally, knowing $e\bmod d$ for an
exponent modulo $M$ with $d\mid M$ leaves $M/d$ choices. Several
residues of **the same exponent** combine using the least common
multiple of their moduli. The two curve readings have no such shared
exponent established here.

Run [the rate comparison](221_code/tape.py) with
`python3 -m notes.221_code.tape` and [the block round-trip tests](221_code/pack.py)
with `python3 -m notes.221_code.pack`. The latter use synthetic digits
at both measured lengths and across block boundaries.
