# What residue does each character read?

[The issue draft](218_cm-norm-issue.md) asks whether the two character
values are related. We can rule out a deterministic prediction in either
direction on a specific family containing the secp256k1 observation.

## 1. Identify the exponent

Fix a primitive root $g$ of $\mathbb F_p^\times$. For $x=g^m$ the sextic
residue character is

$$\chi_6(x)=x^{(p-1)/6}=(g^{(p-1)/6})^m.$$

It labels $m\bmod 6$ relative to $g$. This uses the same power residue
symbol as the [sextic twist calculation](47_sextic-twist-harmonics.md),
now evaluated on a variable abscissa. The twist coefficient and Frobenius
of a fixed curve stay fixed as the point varies.

For a primitive cube root $\beta$ the rotation law is exact.

$$\chi_6(\beta^i x)=\beta^{i(p-1)/6}\chi_6(x).$$

| Curve | $p\bmod 18$ | $\chi_6(\beta^i x)/\chi_6(x)$ |
|---|---|---|
| secp224k1 | 1 | $1$ |
| secp256k1 | 7 | $\beta^i$ |

So a reference abscissa on secp256k1 lets us recover the rotation index
$i\bmod 3$ from this ratio. Neither $i$ nor $m$ is the scalar $k$ in
$P=[k]G$. In particular $k\bmod 3$ needs a representative convention
when the point order is prime to three.

## 2. Identify the second exponent

Use the [binary remainder](216_cheon-question.md) $R$ and write
$(R(x),R(\beta x),R(\beta^2 x))=(0,A,B)$, with $A,B$ nonzero.
If $A^9=B^9$ then $A/B=T^j$ for a unique $j\bmod 9$.
The cubic character $(A/B)^{21}=(T^3)^j$ labels $j\bmod 3$.

The zero in the triple selects an origin. Rotating $x$ cyclically
permutes the triple, so the ratio of the two entries following the zero
stays unchanged if we start reading at that zero. This already separates
the relative phase $j$ from the rotation index $i$. Reversing the
orientation replaces $j$ by $-j$.

## 3. Hold the character fixed and vary the phase

Let $h$ be the shared half-generator abscissa. Keep its upper 141 bits,
allow the low 25 bits to vary, and fix $B=\mathtt{28}$ in hex. We
require $x$ to lift to a point on the curve under test.

**Finite result.** On each curve separately, every pair
$(\chi_6(x),A)\in\mu_6\times\mathbb F_{64}$ occurs with
$R(x)=0$ and $R(\beta^2x)=B$, using the toolkit orientation.
This includes $A=0$ for the full count. Restricting to $A=BT^j$
leaves all $6\times9$ combinations of sextic class and binary phase.

Here are witnesses for secp256k1 with $\chi_6(x)=\chi_6(h)$.
Set $x=2^{25}\lfloor h/2^{25}\rfloor+s$.

| $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| $s$ (hex) | 180bf9 | 08ed1c | 070787 | 04d1da | 115671 | 18dd00 | 630b43 | 2131f8 | 83e660 |

**Verification.** For each high part $u$ with six low bits clear,
$x=u\mathbin{\mathrm{XOR}}R(u)$ is the unique completion with $R(x)=0$
by binary linearity. The [checker](219_code/phases.py) searches these
completions and verifies one witness per pair by direct rotation,
Euler's criterion and modular exponentiation. Run
`python3 -Werror -m notes.219_code.phases`. The search width was
increased from 24 bits after one pair was missing on secp224k1.

## 4. What follows

If $f(\chi_6(x))=g(j)$ throughout the equal-norm family, fixing one
sextic class forces $g$ to take the same value on all nine phases.
Fixing one phase then forces $f$ to be constant too. Even the entire
sextic character triple is determined by its first entry and the curve.

This rules out any nonconstant shared label of these two values on
this family. The checker also finds all 54 combinations per curve when each
witness must lift on **both** curves. The character and phase are still
measured on one curve at a time. This stronger lift requirement does
not force a common label either.

Full coverage allows unequal frequencies. The search stops once it has
witnesses, so its counts cannot measure bias. A frequency test would
need a specified sampling region and counts for every qualifying input.
