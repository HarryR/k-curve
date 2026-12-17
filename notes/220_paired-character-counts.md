# Do the two sextic classes together predict the two binary cubic readings?

**No exact prediction survives on the tested family.** All 324 combinations
occur at least 317 times in the generator's region and at least 315 times
in the next region. The frequency differences are small on the scale of
a random reshuffling of the labels.

## One input, two fields

[Note 219](219_character-phases.md) required a common lift but read the
characters on one curve at a time. Here each observation is one integer
$x$ evaluated on **both** secp224k1 and secp256k1. These curves share
an abscissa template. This experiment makes no assumption that their
field sizes and point orders are swapped.

On each curve use its own $p$ and toolkit cube root $\beta$. Record

- the sextic label $c$ defined by $x^{(p-1)/6}=(-\beta)^c$,
- the binary ratio $r=R(\beta x)/R(\beta^2x)$ using the
  [six-bit remainder](216_cheon-question.md) after prime-field reduction,
- the cubic label $t$ defined by $r^{21}=(T^3)^t$.

Both rotated readings must be nonzero. The cubic label exists for
**every** nonzero ratio because $r^{63}=1$. Equal norms are a stricter
condition. When $r^9=1$, record the full phase $j$ with $r=T^j$.
Then $t=j\bmod 3$. This lets us include the canonical input, whose
secp224k1 ratio has order 21, in the primary comparison.

## Exhaustive counts

Let $h$ be the common half-generator abscissa and
$L=2^{25}\lfloor h/2^{25}\rfloor$. The two intervals of length $2^{25}$
start at $L$ and $L+2^{25}$. Complete each high part with the unique
six-bit suffix giving $R(x)=0$. Count each integer once regardless of
the signs of its lifts. We release the earlier fixed rotated reading
so that both curves are treated symmetrically.

| Filter | Generator interval | Next interval |
|---|---:|---:|
| Binary zero | 524,288 | 524,288 |
| Lifts on both | 131,338 | 131,252 |
| Both ratios defined | 123,267 | 123,388 |
| Also equal norms on 224 | 17,777 | 17,869 |
| Also equal norms on 256 (separately) | 17,560 | 17,605 |
| Equal norms on both | 2,562 | 2,525 |

The main table has 36 rows $(c_{224},c_{256})$ and nine columns
$(t_{224},t_{256})$. Every row contains every column. Thus any
function of the row that also equals a function of the column on
all these inputs must be constant. This is a counting proof.

There are two additional exact results. Within *every* paired sextic
class, each of the nine full phases occurs on each curve when that
curve has equal norms. When both have equal norms, all 81 phase pairs
occur overall. These statements do not imply all 81 pairs occur
within each of the 36 classes.

## Are some combinations favoured?

For each table compare counts to the product of its observed margins
divided by its total. The reference model randomly permutes column
labels among inputs, keeping margins fixed. Pearson's statistic has
expectation $df\,N/(N-1)$ under this model, by the hypergeometric
variance of each cell. The values below are descriptive comparisons
for two deterministic enumerations.

| Row vs column | df | Generator interval $X^2$ | Next interval $X^2$ |
|---|---:|---:|---:|
| Paired sextic vs paired cubic | 280 | 299.01 | 281.20 |
| Sextic 224 vs sextic 256 | 25 | 21.01 | 23.86 |
| Cubic 224 vs cubic 256 | 4 | 7.49 | 2.15 |
| Paired sextic vs full phase 224 | 280 | 240.75 | 243.15 |
| Paired sextic vs full phase 256 | 280 | 314.61 | 298.59 |
| Full phase 224 vs full phase 256 | 64 | 67.61 | 59.63 |

For example, fixing the order of both cubic labels to $0,1,2$, the
generator interval gives the following counts.

| 224 / 256 | 0 | 1 | 2 |
|---|---:|---:|---:|
| 0 | 13,543 | 13,523 | 13,888 |
| 1 | 13,627 | 13,826 | 13,570 |
| 2 | 13,742 | 13,738 | 13,810 |

The primary statistic gives little evidence of an association in
either interval. Full coverage rules out a deterministic common label.
It leaves open small biases and asymptotic cancellation. These are
coordinate characters, with no identification of a scalar residue.

Run [the enumeration](220_code/paired.py) with
`python3 -Werror -m notes.220_code.paired` from the repository root
with gmpy2 and SciPy installed. The script also prints asymptotic
chi-square tail areas for the reshuffling reference model.
