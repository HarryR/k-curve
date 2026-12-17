# Does the binary Φ₉ factor explain the final nibble?

A response to Rick Mark-Penwell’s [discussion of the free generator](https://rickmark.me/blog/concealment-not-security-free-generator/).

I reproduced the binary divisibility result for secp224k1 and secp256k1.
What interested me was whether it predicts a different choice from a
simple search for a point on both curves.

I kept your high framing and 152-bit body fixed and varied just the
last nibble of $x(G/2)$. Reading bit $i$ as the coefficient of $T^i$,
the value with the nibble cleared leaves remainder $T+1$ modulo
$T^6+T^3+1$ over $\mathbb F_2$. The low nibble has degree at most
three, so **only 0x3 cancels that remainder**.

Now ignore the polynomial and try the nibbles in ascending order.
The values that give a point on both curves are **3, 8, A, C, F** in
hex. The first common lift is also 3. The two curves share the entire
abscissa, so the binary factor is one observation seen twice.

The search boundary matters. Free the last byte and the binary test
admits 2A, 63, B8 and F1. Both 63 and B8 lift on both curves.
Conversely, with only the last nibble free, no choice works for the
binary test on secp160k1 or secp192k1.

That leaves two explanations for the same final nibble. The binary
criterion is selective, but the observed choice does not distinguish
it from taking the first common lift. Neither calculation explains
the shared body or establishes a link to the curve’s CM action.

[Reproduce the enumeration](215_code/binary.py) with
`python3 -Werror -m notes.215_code.binary`. The [prime-field test](214_cyclotomic-search-space.md)
evaluates a different expression in a different ring.
