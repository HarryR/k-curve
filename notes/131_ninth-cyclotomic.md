# A ninth cyclotomic link between the two primes

[Experiment](131_code/cyclotomic.py) · [Eisenstein seed](130_recovering-the-seed.md) ·
[k1 motion](129_k1-common-phase.md)

There are two ways to use $F(x)=\\Phi_9(x)=x^6+x^3+1$. One constructs
a new pair of primes. The other changes coordinates on an existing
winding cycle. They have different consequences for the order of motion.

## Construct the seed from a short coordinate

Over the Eisenstein integers, $F(x)=(x^3-\\omega)(x^3-\\omega^2)$.
Choose the factor with positive $\\omega$ coefficient as the seed.
Writing $u=x^3$ gives

$$
\\pi=x^3-\\omega^2=(u+1)+\\omega,\\qquad
\\rho=\\pi-1=u+\\omega.
$$

The two norms automatically form a cyclotomic pair

$$
\\boxed{p=\\Phi_9(x)=u^2+u+1,\\qquad
q=\\Phi_{18}(x)=u^2-u+1.}
$$

The inverse is the exact cube root of $(p-q)/2$. For primes above 3,
$x$ must be divisible by 3, since otherwise one of the norms is
divisible by 3. Both primes are then 1 modulo 9. The multiplicative
orders of $x$ are 9 modulo $p$ and 18 modulo $q$.

There is also a doubling relation. The two CM roots satisfy
$\\lambda=-u\\bmod q$ and $\\beta^2=u\\bmod p$. Therefore

$$
p\\equiv-2\\lambda\\pmod q,\\qquad q\\equiv-2\\beta^2\\pmod p.
$$

Each prime acts on the other modulus by doubling and a unit rotation.

### Requiring the seed to be an actual point coordinate

The norm identities do not force $x^3+7$ to be a square or the curve
$y^2=x^3+7$ to have order $q$. I searched for examples satisfying both
conditions. These two also have a verified companion model of order $p$.

| $x$ | Trailing zero bits | Bits of each prime | Companion constant |
|---|---:|---:|---:|
| 6300000031824 | 4 | 256 | 3125 |
| $742995\\cdot2^{90}$ | 90 | 658 | 13 |

The checks verify primality, the two orders and the affine point.
For the second example the primes have 270 trailing zero bits in
$p-1$ and $q-1$. More generally both differences contain the factor
$u=x^3$. A positive $x$ with 90 trailing zero bits has $x^6\\ge2^{540}$,
so the exact norm construction cannot give 256-bit primes at that size.

### Why this changes the visit count

$$
\\gcd(p-1,q-1)=u\\gcd(u+1,u-1)\\ge u.
$$

For an outer multiplier of full period $q-1$, the number of inner
visits per outer point is at most $(p-1)/\\gcd(p-1,q-1)$.
Indeed the joint period divides $\\operatorname{lcm}(q-1,p-1)$.
For these examples that bound is far below $(p-1)/6$.
The construction introduces substantial synchronization between the two
clocks. This conclusion assumes a full outer period.

## Keep the k1 primes and change the winding coordinate

On secp192k1 and secp256k1 the toolkit motion visits $m=(p-1)/6$
positions above each nonzero outer point. Both field primes are
7 modulo 9. Neither field contains a primitive ninth root.

There is a stronger statement about the visit modulus. Every prime
divisor $r$ of $F(x)$ is either 3 or 1 modulo 9. Indeed $x^9-1$ factors
as $(x^3-1)F(x)$. If $x^3=1$ modulo $r$, then $F(x)=3$ modulo $r$.
Otherwise $x$ has order 9 modulo $r$. On both curves the complete
factorization of $m$ contains neither kind of prime, so

$$
\\boxed{\\gcd(F(x),m)=1\\quad\\text{for every integer }x.}
$$

A fixed integer $x$ therefore gives a reversible change of winding
coordinate $j\\mapsto F(x)j\\bmod m$. The inverse uses one modular inverse.
This preserves all positions and requires a supplied winding. It does
not read a winding from a point. The proof uses the integer polynomial
before any reduction modulo $p$.

For example, three applications of the affine update $j\mapsto x^3j+d$
give $j\mapsto x^9j+F(x)d$ modulo $m$. The combined translation
therefore determines the single-step translation $d$ for every fixed
$x$. Inverting the entire update also requires $\gcd(x,m)=1$.

## Leading and trailing zeros on secp256k1

Let $s$ be the canonical affine abscissa of $[2^{-1}\\bmod q]G$.
Direct calculation gives the same integer on secp224k1 and secp256k1.

```text
s = 0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63
```

On secp256k1 this is a 166-bit integer with 90 **leading** zero bits
in a 256-bit encoding. The integer $s\\cdot2^{90}$ fits below $p$,
has 90 **trailing** zero bits and also lifts to a curve point.
The two inputs have the same sextic character because $2^{90}=(2^{15})^6$.

A different use of $F$ is to form $F(x)^6\\bmod p$ as a candidate
generator of the field subgroup of sixth powers. Its order at $s$
is $m/7$, and at $2^{90}s$ it is $m$. Among all 91 shifts from 0 to
90, 44 give valid abscissas. Of these, 38 give order $m$ and six
give order $m/7$. Full order is common in this sample. These tests
do not establish a historical generator selection rule.

Finally, $F(\\beta x)=F(x)$ in the field because $\\beta^3=1$.
The reading is identical on the six rotations and reflections of a
nonzero point. An orientation would have to come from another reading.

Run `python3 -Werror -m notes.131_code.cyclotomic` from the repository root.

## Equivalent polynomials on all four k1 winding cycles

For the motion $H=6+3\\omega$, let $m$ be its actual visit count
from [note 129](129_k1-common-phase.md). Require
$\\gcd(\\Phi_n(x),m)=1$ for **every integer** $x$. The result depends
on whether we also want the paired norm construction.

| Curve | $m$ | Lowest-degree indices $n$ | First working power of 3 | Paired norm indices |
|---|---|---|---|---|
| secp160k1 | $(p-1)/15$ | 5, 10 | 9 | 9, 18 |
| secp192k1 | $(p-1)/6$ | 9, 18 | 9 | 9, 18 |
| secp224k1 | $(p-1)/9$ | 24 | 81 | 81, 162 |
| secp256k1 | $(p-1)/6$ | 9, 18 | 9 | 9, 18 |

For each prime $r$ dividing $m$, write $n=r^a d$ with $r$ coprime
to $d$. In characteristic $r$ the roots of $\\Phi_n$ have order $d$.
Indeed for $a>0$, reducing the quotient
$\\Phi_d(X^{r^a})/\\Phi_d(X^{r^{a-1}})$ gives
$\\Phi_d(X)^{r^{a-1}(r-1)}$. So an obstruction occurs exactly when
$d$ divides $r-1$. It suffices to check the prime factors once.
To certify the lowest degrees the experiment checks all $n\\le128$.
The bound $\\varphi(n)^2\\ge n/2$ follows by multiplying the prime-power
bounds, with only the factor 2 capable of a ratio below one.

On secp224k1, $82837-1=27\\cdot3068$ and $82837$ divides $m$.
For example $\\Phi_9(9214)$ and $\\Phi_{27}(1977)$ both vanish modulo
82837. The first working power of three is 81. The adjacent seed
$\\pi=x^{27}-\\omega^2$ gives the two norms
$x^{54}\\pm x^{27}+1$, namely $\\Phi_{81}$ and $\\Phi_{162}$.
As before these norms define candidate new primes, independent of the
named curves. For scaling alone, $\\Phi_{24}(x)=x^8-x^4+1$ suffices
on secp224k1, and $\\Phi_5(x)=x^4+x^3+x^2+x+1$ suffices on secp160k1.

One common choice preserving the three-step sum and invariance under
$x\\mapsto\\omega x$ is
$\\Phi_{72}(x)=x^{24}-x^{12}+1=1+a+a^2$ for $a=-x^{12}$.
It works on all four visit moduli in both orientations. The opposite
sign $x^{24}+x^{12}+1$ factors, so this choice loses the pair of
irreducible cyclotomic norms.

[Checks](131_code/equivalents.py) · `python3 -Werror -m notes.131_code.equivalents`
