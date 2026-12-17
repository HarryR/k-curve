# How rare are the canonical generators?

The secp256k1 generator has an unusually small half-point abscissa.
The stronger evidence for a common construction comes from comparing
four curves. Under independent uniform generator selection, the chance
of a shared 152-bit block **anywhere** in their half-point abscissas
is below $2^{-431}$. We can prove this without assuming random bits.

## What repeats

For each canonical generator $G$, take the unique $H$ with $[2]H=G$.
Here is $x(H)$ in hexadecimal, split around the shared block observed in
[Rick Mark-Penwell’s post](https://rickmark.me/blog/concealment-not-security-free-generator/).
Leading zeros are omitted.

```text
secp160k1         4 8ce563f89a0ed9414f5aa28ad0d96d6795f9c6 2
secp192k1  554123b7 8ce563f89a0ed9414f5aa28ad0d96d6795f9c6 6
secp224k1       3b7 8ce563f89a0ed9414f5aa28ad0d96d6795f9c6 3
secp256k1       3b7 8ce563f89a0ed9414f5aa28ad0d96d6795f9c6 3
```

Bits 4 through 155 agree, numbering from zero at the low end. Bit 3
also agrees. We keep the original 152-bit threshold throughout.

## Counting proof

Fix the four curves. On curve $i$ of odd prime order $n_i$, draw $G_i$
uniformly from its nonidentity points, independently across curves.
Halving permutes those points. Every supported abscissa has exactly
two lifts, since a point with zero ordinate would have order two.
Thus $X_i=x(H_i)$ is uniform on exactly $m_i=(n_i-1)/2$ integers.

**One generator.** The observed $X_{256}$ has 166 bits. At most
$2^{166}$ supported integers can be that small or smaller in bit length.
Hence $\Pr[X_{256}<2^{166}]\le 2^{166}/m_{256}\approx 2^{-89}$.
For the two larger curves, at most $2^{166}$ ordered abscissa pairs
are equal below that threshold. Consequently

$$
\Pr[X_{224}=X_{256}<2^{166}]
\le \frac{2^{166}}{m_{224}m_{256}} < 2^{-312}.
$$

**Four generators.** Write each integer in exactly $b_i$ bits, where
$b_i$ runs over 160, 192, 224 and 256. Fix a window of 152 bits on
each curve. Reveal the first curve's window. Its contents are free.
On each remaining curve at most $2^{b_i-152}$ integers match it,
since only the other bits are free. Independence gives the bound

$$
B=\prod_{i=2}^4 \frac{2^{b_i-152}}{m_i}\approx 2^{-453}.
$$

There are $\prod_i(b_i-151)=2{,}828{,}385$ ways to place the four
windows independently. By the union bound the probability of *any*
match is at most $2{,}828{,}385 B < 2^{-431}$. Longer matches are
already included. The pair and four-curve events overlap, so we do
not multiply their bounds.

## What if we searched for the pattern?

As a sensitivity check, allow each curve its own multiplier
$\lambda_i^j k^e$ modulo $n_i$, with $\lambda_i$ a fixed primitive
cube root of unity, $j\in\{0,1,2\}$, $1\le k\le4000$ and
$e\in\{1,-1\}$. This includes halving. Negating a point preserves
its abscissa. Each fixed multiplier permutes the generators, so a
second union bound suffices even though the trials are dependent.

| Event anywhere in this search | Upper bound |
|---|---|
| Small secp256k1 abscissa | $24000\cdot 2^{166}/m_{256}<2^{-74}$ |
| Four-way block at arbitrary offsets | $24000^4\cdot 2{,}828{,}385 B<2^{-373}$ |

These bounds cover the specified curves, encodings and searches.
They do not account for every pattern someone might notice after
inspecting the data.

## How much does the binary factor add?

Condition on the two larger curves sharing an abscissa with the
observed prefix through bit 4. [Note 215](215_binary-filter-reply.md)
finds five possible final hex digits, 3, 8, A, C and F. Each admits
four signed point pairs, so each has conditional probability $1/5$.
Only 3 gives divisibility by $\Phi_9(T)=T^6+T^3+1$ over $\mathbb F_2$.
An ascending search for the first common lift also selects 3.

The coincidence across curves is strong evidence against independent
uniform selection. Once the shared template is given, the last digit
cannot distinguish those two selection rules. The counting argument
establishes neither the designer's intent nor a discrete-log advantage.

Run `python3 -m notes.217_code.rarity` from the repository root to
[verify the halves and rational bounds](217_code/rarity.py).
