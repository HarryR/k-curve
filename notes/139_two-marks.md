# Factoring the six modes with G and 2G

[Toolkit](../draft/translation_spectrum.py) · [Checks](139_code/marks.py) ·
[One mark](138_translated-harmonics.md) · [The common angle](136_angles-and-counts.md)

The doubled generator is a valid second mark. Three harmonics from
each of the two rings give the signed point by interpolation. The
translation by the doubled mark is already determined by translation
by the first mark, so this does not supply an independent winding.

## One factorization for all six modes

Take $P=(x,y)$ on $y^2=x^3+b$ and a mark $D=(X,Y)$. Put $r=x^3$,
$s=X^3$, and $\\xi=-\\beta$. In [note 138](138_translated-harmonics.md)
we observed $z_i=x(P+g^iD)$ with $g=-\\phi$. Write
$F_j=\\sum_i \\xi^{-ij}z_i/6$.

At $w=\\xi^i$ the mark has coordinates $(w^4 X,w^3Y)$. The chord formula
gives the following single identity modulo $w^6-1$ when $r\\ne s$.

$$
(r-s)^2\\sum_{j=0}^5 F_j w^j =
(2b+x^2Xw^4+xX^2w^2-2yYw^3)
(x^2+xXw^4+X^2w^2)^2.
$$

The second factor clears the squared chord denominator. Collecting
powers gives the full spectrum.

| Mode | $(r-s)^2F_j$ |
|---|---|
| 0 | $x(s^2+4bs+5rs+2br)$ |
| 1 | $-2XYy(s+2r)$ |
| 2 | $3x^2X^2(r+s+2b)$ |
| 3 | $-2xYy(2s+r)$ |
| 4 | $X(r^2+4br+5rs+2bs)$ |
| 5 | $-6x^2X^2yY$ |

Negating $P$ preserves the even modes and flips the odd ones. For a
particularly simple pair, use $r-s=y^2-Y^2$ to obtain

$$
F_2+F_5=\\frac{3x^2X^2}{(y+Y)^2},\\qquad
F_2-F_5=\\frac{3x^2X^2}{(y-Y)^2}.
$$

## Two linear readings

Cancel the common denominator using mode 5. Keep $P$ fixed and vary the
mark. Both quantities are affine functions of $s=X^3$.

$$
U_s=3X F_1/F_5=2x+s/x^2,\\qquad
V_s=-2Y F_2/F_5=y+(s+b)/y.
$$

Take $s=x(G)^3$, $t=x(2G)^3$. Equality would imply $2G=g^iG$ for a
sixth root action, hence $2^6=1\\bmod N$. None of the named orders
divides 63. Thus the two readings determine the intercept of $U$ and
the slope of $V$.

$$
\\boxed{x=\\frac{sU_t-tU_s}{2(s-t)},\\qquad
y=\\frac{s-t}{V_s-V_t}.}
$$

The remaining slope and intercept check the result. A third mark
with cube $h$ must satisfy $(t-s)U_h=(t-h)U_s+(h-s)U_t$, and
likewise for $V$. The experiment uses $3G$ as this extra check.

```python
from draft import Curve, TranslationSpectrum

E = Curve.named("secp256k1")
G = E.generator().xy()
D = E.add(G, G)
P = E.add(G, D)
a, b = TranslationSpectrum(E, G), TranslationSpectrum(E, D)
z, w = a.samples(P), b.samples(P)
assert a.recover_pair(z, b, w) == P
```

Both rings are rechecked after interpolation. For the identity and
the twelve points on the two mark orbits the decoder uses the
exceptional cases of note 138. This recovers the affine input from
its translated x-coordinates. If the full point was supplied to
generate the readings, this is a consistency check.

## Closing the triangle

For any two points on distinct sixfold orbits the symmetric reading

$$
K(P,D)=-F_2/F_5=\\tfrac12(y/Y+Y/y)
$$

folds the ordinate ratio together with its inverse. Set
$A=K(P,G)$, $B=K(P,2G)$, $C=K(G,2G)$. Substitution gives

$$
1+2ABC=A^2+B^2+C^2.
$$

The triangle closes exactly because the three oriented ordinate
ratios multiply to one around a circuit. The same identity holds
for any three nonzero ordinates. In particular it does not certify
an elliptic addition relation or an absolute phase.

## Why the winding does not emerge

For $D_i=g^iG$ let $X_i=x(D_i)$, $z_i=x(P+D_i)$ and
$w_i=x(P+2D_i)$. Applying the chord formula with opposite signs at
$P+D_i$ gives, on the ordinary domain,

$$
(w_i+x)(z_i-X_i)^2=2(z_i X_i(z_i+X_i)+2b).
$$

Thus the first ring and its recovered abscissa already predict the
second ring. On the common cover doubling the complete marked state
gives tick 2. If translation by tick 1 has eigenvalue $z$ on a given
harmonic, translation by tick 2 has eigenvalue $z^2$. Changing the
inner lift to tick $2+N$ preserves the entire outer experiment.

The signed point determines a unique outer scalar relative to $G$.
The interpolation does not compute that scalar. A historical inner
visit is separately ambiguous, since outer-only readings are invariant
under adding $N$ to the common tick. A candidate for a winding reading
must still demonstrate a calibrated translation law.

Run `python3 -Werror -m notes.139_code.marks`. On each named k1 curve
the checks cover 66 ordinary positions, 65 predictions at $3G$ and
13 exceptions. They also reject mismatched rings. Neither coordinate
had a constant multiplicative step in the sample.
