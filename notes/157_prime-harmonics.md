# Prime harmonics of the missing phase

[Checks](157_code/prime_harmonics.py) · [Prime survey](157_code/primes.csv) ·
[Local comparison](156_tower-transport.md) · [32 positions](153_positions.md)

## Two characters on the same input

Use the toolkit orientation of secp256k1, $\rho=\pi-1$ of norm
$q$, and $\tau=1-\omega$. Work with a supplied Eisenstein multiplier
$z$ of odd norm, nonzero modulo $\rho$. Count steps of $\tau$.
Define $S(z)$ modulo 32 by
$$
z^{(q-1)/32}\equiv \tau^{S(z)(q-1)/32}\pmod\rho.
$$
The comparison uses 32 known roots. Define $L(z)$ by
$N(z)\equiv\pm3^{L(z)}\pmod{128}$ as in note 156.
Both shifts add under multiplication, so
$\Delta(z)=S(z)-L(z)\bmod32$ does too. For ratios take differences.
The $f$th harmonic is $\exp(2\pi i f\Delta(z)/32)$, computed here
as an exact exponent.

For **rational odd integers** $a$, the local term depends only on
$a\bmod64$. Write $a=\pm3^j\bmod64$. Then
$a^2=3^{2j}\bmod128$ and $L(a)=2j\bmod32$.
The discrepancy therefore has two factors, a power residue character
at $q$ and an inverse character at 2. In particular
$$
(-1)^{\Delta(a)}=\left(\frac{a}{q}\right).
$$
This follows by raising the outer character to the 16th power.
$\tau$ is primitive modulo $\rho$ and the local exponent is even.

### Exact conductors on rational integers

The conductor is the smallest modulus through which the character
on units factors. Each nonconstant outer harmonic has conductor $q$
because $q$ is prime. For the local part, 3 generates the units
modulo sign at every power of two from 8 up, with order $2^{n-2}$
modulo $2^n$. Its image under harmonic $f$ has order
$16/\gcd(16,f)$. The factors are independent by CRT.

| Harmonic frequencies $f\bmod32$ | Order | Local conductor | Combined conductor |
|---|---:|---:|---:|
| Odd | 32 | 64 | $64q$ |
| $2\bmod4$ | 16 | 32 | $32q$ |
| $4\bmod8$ | 8 | 16 | $16q$ |
| 8, 24 | 4 | 8 | $8q$ |
| 16 | 2 | 1 | $q$ |
| 0 | 1 | 1 | 1 |

Thus the quadratic harmonic eliminates the local contribution entirely.
Every nonconstant harmonic still depends on the outer prime. The
conductor is a statement about periodicity, not an evaluation cost.

## Survey of odd primes below 10,000

| Prime | Outer $S$ | Local $L$ | $\Delta$ | Period of repeated multiplication in $\Delta$ |
|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 0 | 1 |
| 5 | 15 | 22 | 25 | 32 |
| 7 | 23 | 28 | 27 | 32 |
| 11 | 6 | 14 | 24 | 4 |
| 13 | 4 | 10 | 26 | 16 |
| 17 | 29 | 8 | 21 | 32 |
| 19 | 27 | 26 | 1 | 32 |
| 41 | 4 | 20 | 16 | 2 |
| 79 | 0 | 24 | 8 | 4 |
| 127 | 3 | 0 | 3 | 32 |
| 179 | 10 | 10 | 0 | 1 |
| 1091 | 0 | 2 | 30 | 16 |
| 5119 | 1 | 0 | 1 | 32 |

The period is $32/\gcd(32,\Delta)$. Among 1,228 odd primes the
counts at periods $1,2,4,8,16,32$ were $44,37,72,154,340,581$.
All discrepancy values appeared by 491. These are counts for this
finite sample. The two rational primes 5119 and 1091 realize all
$32\cdot16$ possible pairs $(S,L)$ independently through their powers.
For another construction, $19/3^{13}$ gives $(1,0)$.

## Split primes and a multiplier of norm one

For each of the 611 split primes in the survey take
$\ell=z\bar z$. Both factors have the same local norm. The ratio
$u=z/\bar z$ has **exact norm one**, so every local norm reading
vanishes. Its outer shift is $S(z)-S(\bar z)$. Conjugating $z$
reverses that shift. Multiplying $z$ by a CM unit can affect the
192-phase convention, so the CSV records the representative
$z=A+B\omega$ from the toolkit, primary with $A=2,B=0\bmod3$.

The comparison below uses $\tau$ as generator even at 64 and 192.
These are phases on the original group, not full multiplier equalities.

| $\ell$ | Numerator $z$ | Ratio shift mod 32 | Mod 64 | Mod 192 |
|---:|---|---:|---:|---:|
| 7 | $-1-3\omega$ | 13 | 45 | 173 |
| 73 | $-1-9\omega$ | 1 | 33 | 97 |
| 1657 | $47+24\omega$ | 31 | 63 | 191 |
| 5701 | $-1+75\omega$ | 1 | 1 | 1 |

At 73 the two outer readings are 19 and 18 and the two local
readings are both 18. Their ratio advances the projected position by
one, while its 192-phase differs from $\tau$ by 96, exactly negation.
At 5701 the ratio agrees with $\tau$ on all 192 phases. The inverse
ratio at 1657 does too. With $R=(q-1)/192$ and
$e=R(R^{-1}\bmod192)$ from note 151, these last two ratios satisfy
$u^e=\tau^e\bmod\rho$. At 73 the right side is negated.
The discarded multiplier is in the order-$R$ subgroup after sign
correction.

In the 32-phase comparison $\tau$ gives $(S,L)=(1,1)$ and the
5701 ratio gives $(1,0)$. They generate all $32^2$ pairs, checked
explicitly. This is a basis for the pair of readings. It does not
identify the multiplier inside the remaining kernel.

## Could deeper local digits repair the discrepancy?

The norm-one examples rule out a norm-only rule. There is a stronger
obstruction even if both Eisenstein coefficients are kept. For any
$n\ge1$ set
$$
v=2^n\bar\rho,\quad c=(\tau-1)v^{-1}\bmod\rho,\quad
z=1+cv,\quad u=z/\bar z .
$$
Choose the integer representative of $c$ in $\mathbb F_q$. The
distinct split primes $\rho,\bar\rho$ ensure the inverse exists.
Then $z=\tau\bmod\rho$, $\bar z=1\bmod\rho$, and both are
$1\bmod2^n$. Hence
$$
N(u)=1,\qquad u\equiv1\bmod2^n,\qquad u\equiv\tau\bmod\rho .
$$
For every finite local depth there is a multiplier indistinguishable
from identity at that depth that acts exactly like $\tau$ on the
outer group. The witness varies with $n$. This rules out a universal
fixed-depth local decoder or a continuous extension of the outer
phase to the 2-adic units. It does not rule out additional measurements
of a restricted input family.

## Reproduce

Run `python3 -Werror -m notes.157_code.prime_harmonics`. Append
`--csv` to regenerate the table. The checks cover local periods,
split prime identities, both pairs of generators, the three signed
projector comparisons and local witnesses through depth 1024.
The survey evaluates supplied multipliers by modular powers. It
does not infer an unknown scalar from an affine point.
