# The spectrum of addition by a fixed mark

[Toolkit](../draft/translation_spectrum.py) · [Experiment](138_code/translated.py) ·
[Harmonic transfer](137_harmonic-transfer.md) · [Six orientations](48_mu6-dft-bridges-per-point-to-sextic.md)

A fixed translation lets us read the orientation of a point using only
abscissas of six sums. One Fourier mode separates the six orientations.
Under repeated addition of the mark, the same reading occupies at least
half of the nonzero frequencies on each named k1 curve. These are
Fourier transforms on two different groups.

## Six directions around one point

Let $E:y^2=x^3+b$ have prime order $N>3$ over $\\mathbb F_p$, as on the
four named curves. Fix $G=(X,Y)$ and take $P=(x,y)$. Write
$g=-\\phi$, so $gG=(\\beta X,-Y)$, and $\\xi=-\\beta$. The six readings are

$$
z_i=x(P+g^iG),\\qquad i=0,\\ldots,5.
$$

Indices run in the indicated order. Each reading uses ordinary addition.
For now assume $P$ is affine and $x^3\\ne X^3$. The opposite marks have
the same abscissa and opposite ordinates. Subtract the two squared
chord slopes to obtain

$$
\\boxed{z_i-z_{i+3}=\\frac{-4(-1)^i yY}{(x-\\beta^iX)^2}.}
$$

The terms independent of the sign cancel. Taking the fifth mode with
the convention $F_j=\\sum_i \\xi^{-ji}z_i/6$ gives

$$
F_5=\\frac16\\sum_i\\xi^i z_i
=-\\frac{6(x^2y)(X^2Y)}{(x^3-X^3)^2}.
$$

To see the factorization, pair the opposite terms. Put $v=\\beta^i$,
replace $1/(x-vX)$ by $(x^2+vxX+v^2X^2)/(x^3-X^3)$ and square.
The sum over the three directions with weight $v$ retains only the
coefficient $3x^2X^2$ of $v^2$ in the squared numerator.

Neither coordinate vanishes at an affine point here. A zero $y$ would
give order two, and a zero $x$ would give a fixed point of the nontrivial
CM rotation. Consequently $F_5$ is nonzero on the stated domain.
Changing $P$ to $gP$ multiplies this reading by $-\\beta^2$, a primitive
sixth root. In particular negation flips its sign. This gives six
distinct readings within one orbit. The reference orientation matters.

## A quadratic that also recovers the tangent

The reciprocal differences simplify the dependence on the reference.
For $i=0,1,2$ set

$$
D_i=\\frac{-4(-1)^iY}{z_i-z_{i+3}}
=\\frac{(x-\\beta^iX)^2}{y}.
$$

Read these as three evaluations of a quadratic at the cube roots of
unity. The coefficients $M_j=\\sum_i\\beta^{-ij}D_i/3$ are

$$
\\boxed{(M_0,M_1,M_2)=\\frac{1}{y}(x^2,-2xX,X^2).}
$$

In particular $M_1^2=4M_0M_2$. The tangent slope is $3M_0/2$.
The entire signed point can be read back as

$$
x=-XM_1/(2M_2),\\qquad y=X^2/M_2.
$$

If one sum is the identity, the input is the negative of the corresponding
mark. If the input is the identity, the readings are the six mark
abscissas themselves. The decoder handles both cases and rechecks the
six sums. The quadratic identity alone cannot check the readings, since
a common shift of all six leaves their differences unchanged.

```python
from draft import Curve, TranslationSpectrum

E = Curve.named("secp256k1")
G = E.generator().xy()
ring = TranslationSpectrum(E, G)
P = E.add(G, G)
z = ring.samples(P)
assert ring.recover(z) == P
a, b, c = ring.moments(z)
assert (b*b-4*a*c) % E.p == 0
assert ring.orientation(ring.samples(E.mul(-1, P))) == -ring.orientation(z) % E.p
```

## Does the orientation advance at a constant rate under addition?

For a scalar phase with a constant multiplier one would need
$f(P+G)=c f(P)$ on the entire walk. Test $f=M_0$ or $F_5$.
Both satisfy $f(gP)=-\\beta^2f(P)$. Translation has a very different effect.

There is an exact bound on agreements for any fixed $c$ over the field.
On the smooth projective curve, $x^2/y$ has four simple poles, at the
identity and the three geometric points with $y=0$. Therefore
$f(P+G)-cf(P)$ for this reading has at most eight poles counted with
multiplicity. It has a pole at $-G$, where $f(P)$ is finite. A nonzero
rational function on a projective curve has equally many zeros and
poles counted with multiplicity. Thus the equation can hold at **most eight** ordinary points. The factorization of $F_5$ gives six
double poles on the orbit of $G$. The translated term has a pole at
the identity, where the original function vanishes. The corresponding
bound is 24 ordinary points. Neither bound counts an artificial value
assigned at a pole.

## How broad is the global spectrum?

Consider the field-valued sequence $f_k=f([k]G)$, with zero assigned at
exceptional sites to retain the rotation law. Work in a field containing
a primitive $N$th root $\\zeta$, and write
$\\widehat f_j=\\sum_k f_k\\zeta^{-jk}$. A fixed translation by $G$
multiplies frequency $j$ by $\\zeta^j$. Two exact symmetries constrain
the support of the spectrum.

* Frobenius gives $\\widehat f_{pj}=\\widehat f_j^p$.
* The point rotation acts on labels by $u=-\\lambda$ of order six.
  Substitution gives $\\widehat f_{uj}=(-\\beta^2)^{-1}\\widehat f_j$.

The constant frequency therefore vanishes. Since the reading is nonzero,
some nonzero frequency occurs. Every such frequency brings its full
orbit under multiplication by $p$ and $u$ modulo $N$. The group of
nonzero residues is cyclic, so each orbit has size
$\\operatorname{lcm}(\\operatorname{ord}_N(p),6)$. This gives a lower
bound without constructing the extension field or enumerating points.

| Curve | $\\operatorname{ord}_N(p)$ | Minimum nonzero frequencies | Distinct ratios in 65 steps, $M_0$ / $F_5$ |
|---|---:|---:|---:|
| secp160k1 | $(N-1)/2$ | $N-1$ | 65 / 65 |
| secp192k1 | $(N-1)/2$ | $(N-1)/2$ | 65 / 65 |
| secp224k1 | $(N-1)/6$ | $N-1$ | 65 / 65 |
| secp256k1 | $(N-1)/6$ | $(N-1)/2$ | 65 / 65 |

The ratios are sampled from $2G$ through $67G$. The spectral bounds
are global. In the complex Fourier convention of note 137 there is an
even simpler statement for rational encodings, such as canonical integer
representatives of either reading. For prime $N$ a zero at any nonzero
frequency forces the rational coefficient polynomial of degree at most
$N-1$ to be a multiple of $1+X+\\cdots+X^{N-1}$, so all readings
would be equal. Every nonconstant such encoding therefore occupies
all $N-1$ nonzero complex frequencies. This concerns exact support,
without a claim that their amplitudes are comparable.

## Which part of the common torus can this see?

An outer-only reading on common ticks has period $N$, since adding $N$
changes only the companion. Its common frequencies are therefore
multiples of $p$. Any collection of fixed outer translations still
has this property. In particular, applying the pure inner rotation
from note 137 leaves all six outer readings unchanged. The rotation
tested above acts on the **outer** point. The same algebra works on the
companion if its affine coordinates are supplied.

Run `python3 -Werror -m notes.138_code.translated` from the repository
root. The checks cover 42 rotated inputs, the seven exceptional inputs
and 66 consecutive translates per curve. They disable point multiplication
and scalar evaluation during the local measurements.
