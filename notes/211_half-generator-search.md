# Which increment rules reproduce the four half-generators?

[Reconstruction checks](211_code/halves.py) · [Local parameters](../draft/parameters.py) ·
[Shared abscissa](131_ninth-cyclotomic.md) · [Provenance](58_safecurves-map.md)

Each group has odd prime order $q$, so its named mark $G$ has exactly
one half $H=[(q+1)/2]G$. This makes the signed half observable. It
does not establish the historical order of construction.

## Hold the high bits fixed

Write the canonical abscissa of each half as
$x=2^{156}h+2^8 B+v$, where $v$ is the low byte. The same 148-bit
block occurs on all four curves.

```text
B = 0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c
```

The table uses hex throughout. Fix the prefix and block on each row,
then increment the low byte from a proposed common start, without wrap.
Each interval lists all starts that first accept the observed byte.

| Curve | Prefix h | Observed v | Any square root | Even root above p/2 |
|---|---|---|---|---|
| secp160k1 | 4 | 62 | 62 only | 60–62 |
| secp192k1 | 554123b7 | 66 | 62–66 | 62–66 |
| secp224k1 | 3b7 | 63 | 63 only | 5f–63 |
| secp256k1 | 3b7 | 63 | 62–63 | 5d–63 |

To find an interval it suffices to scan backward to the previous
accepted candidate. Every start through that candidate stops too soon.
The next byte through the observed byte gives precisely the interval.

## Two reconstructions

The first-lift intervals have empty intersection. In particular
secp224k1 already lifts at 62, while secp160k1 requires starting at 62.

**Independent search.** All four observed y coordinates are even and
above half the field prime. Require both conditions during the search.
The intervals now intersect at exactly 62. Starting there, the four
increments are 0, 4, 1 and 1. At 62 the even root on secp224k1 is in
the lower half. Merely choosing an even root would accept that candidate,
since the two nonzero roots have opposite parity.

**Shared search.** Group the curves with identical high bits. Start at
62 and take the first x that lifts on every curve of the group. Choose
the even root separately on each curve. The two larger curves now
advance together because 62 fails on secp256k1. The other groups
contain one curve each. This rule needs no upper-half condition.

Doubling the resulting signed points reproduces all four named marks
under both rules. The prefixes, block and candidate rules were fitted
after inspecting those marks. The 224/256 prefix also equals the low
ten bits of the 192 prefix, but simple truncation to 160 bits gives
a leading 7 instead of 4. Neither test derives the high bits or
identifies the source of the shared block. No cyclotomic condition
is needed to reproduce these final increments.

Run `python3 -Werror -m notes.211_code.halves` using only the local
parameters. The evidence concerns common structure in four constants.
It gives no entropy estimate for the original seed and no evidence of
an advantage in computing point labels.
