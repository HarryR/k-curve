# Three towers at the prime 2

[Checks and seed search](155_code/towers.py) · [The 32 positions](153_positions.md) ·
[The phase layers](151_double-covers.md) · [Inverse seed](130_recovering-the-seed.md)

The 32 positions on secp256k1 use two facts. The scalar group of
units has a factor of order 64, and doubling generates its whole
odd part. These facts have different origins. We can increase the
number of positions by changing the seed. Keeping the pair fixed
instead gives two other extensions, one for roots of unity and one
for actual point preimages.

## 1. The two norm equations lift one bit at a time

Write $\pi=A+B\omega$, $p=N(\pi)$, $q=N(\pi-1)$.
Since $X^2+X+1$ is irreducible modulo 2, the Eisenstein ring
modulo 2 is $\mathbb F_4$. Both norms are odd precisely when
$\pi$ reduces to $\omega$ or $\omega^2$, i.e. $B$ is odd.
Conjugation interchanges these branches.

For $n\ge1$, change the seed by $2^n(a+b\omega)$ where $a,b$ are
bits. The changes in the two norms, divided by $2^n$ and read modulo
two, are
$$
\binom{\Delta p}{\Delta q}=
\begin{pmatrix}1&A\\1&A+1\end{pmatrix}
\binom{a}{b}\pmod2.
$$
The determinant is one modulo two. Either branch therefore lifts
uniquely for **any two prescribed next bits**. This also proves a
two-branch inverse for arbitrary pairs of odd 2-adic norm targets.
Primality of ordinary integer representatives is a separate condition.

Compare the actual secp256k1 seed to the compatible local seed with
targets $(p,1)$ on the same branch. Entries are coefficient pairs.

| Modulus | Actual seed | Continue $q=1$ locally |
|---:|---:|---:|
| 64 | (25,3) | (25,3) |
| 128 | (89,67) | (25,3) |
| 256 | (217,195) | (25,3) |
| 4096 | (4057,1219) | (1561,3) |

At 128 the actual seed takes the other $q$ bit. This is exactly
$v_2(q-1)=6$. The second column of targets describes a local limit,
not a sequence of proven prime pairs.

### Doubling needs another test

Even fixing both seed coefficients modulo 4096 at their secp256k1
values leaves all six of the following behaviors. Each row uses
distinct prime norms and $v_2(q-1)=6$.

| $A$ | $B$ | $q$ | $v_2(\operatorname{ord}_q(2))$ |
|---:|---:|---:|---:|
| 69593 | 279747 | 63633277249 | 0 |
| 77785 | 62659 | 5102633281 | 1 |
| 81881 | 316611 | 81022751041 | 2 |
| 126937 | 332995 | 84729364801 | 3 |
| 20441 | 365763 | 126724170049 | 4 |
| 8153 | 353475 | 122129502529 | 5 |

The missing value 6 is excluded because $q=1\bmod8$ makes 2 a
quadratic residue. The odd-order test is $2^{(q-1)/64}=1\bmod q$.
Generating the full odd part additionally requires the exact order.
The examples rule out deciding this from the first twelve seed bits.

## 2. Higher phase structures on new pairs

Search for $q=1+3\cdot2^sR$, $\gcd(R,6)=1$, with $\lambda$
the residue of $\omega$ modulo $\pi-1$. Require
$$
\operatorname{ord}_q(2)=3R,\quad
\operatorname{ord}_q(2\lambda)=R,\quad
\operatorname{ord}_q(1-\lambda)=\operatorname{ord}_q(6+3\lambda)=q-1.
$$
The search rejects candidates by the odd-order test first. For a
surviving prime $q$ it constructs a norm-$q$ Eisenstein factor,
tries its six associates with conjugation to orient the seed, and
checks the adjacent prime and all four orders.

| $s$ | $p$ | $q$ | $R$ | Projected positions |
|---:|---:|---:|---:|---:|
| 6 | 2099263 | 2096449 | 10919 | 32 |
| 7 | 4431523 | 4433281 | 11545 | 64 |
| 8 | 47824243 | 47836417 | 62287 | 128 |
| 9 | 78274159 | 78269953 | 50957 | 256 |
| 10 | 799444339 | 799491073 | 260251 | 512 |
| 11 | 3038033419 | 3038042113 | 494473 | 1024 |
| 12 | 53588911867 | 53588668417 | 4361057 | 2048 |
| 13 | 23978931079 | 23978729473 | 975697 | 4096 |

The same construction works at each verified level. Set
$$
e=3R((3R)^{-1}\bmod 2^s),\qquad w=(1-\lambda)^e\bmod q.
$$
Then $W=[w]$ has order $2^s$ and $W^{2^{s-1}}=-1$. Doubling
generates the complementary odd subgroup of order $3R$, which
contains the CM rotation. The two coordinates give a unique
factorization $k=w^i 2^j$ for nonzero labels. On the projection
$c=1-3b/y^2$, the grid has $2^{s-1}$ rows and $R$ columns. This
recovers the signed wrap of note 153 without choosing a cubic phase.
These are separate finite examples. No compatible maps between their
point groups or infinitude of such primes are assumed.

## 3. Keep secp256k1 fixed and extend the fields

For $j\ge1$, factoring successive differences of squares gives
$$
v_2(q^{2^j}-1)=6+j,\qquad v_2(p^{2^j}-1)=4+j.
$$
Indeed $v_2(q+1)=1$, $v_2(p-1)=1$, $v_2(p+1)=4$, and the sum
with one after the first squaring has valuation one. Thus the scalar
field extension of degree two contains $\mu_{128}$ and degree four
contains $\mu_{256}$. The coordinate field needs degrees 8 and 16
respectively. Successive squaring of roots gives a compatible binary
tower. For $k$ still in $\mathbb F_q^\times$, its order still divides
$q-1$. Every homomorphism from those original labels into the larger
2-power roots has image of size at most 64. Choosing a square root in
a bigger field adds a choice, not another observed bit of $k$.

## 4. The actual point tower is two-dimensional

Let $E$ be the outer curve and $F$ its companion, with Frobenius
elements $\pi_E=\pi$ and $\pi_F=\overline{1-\pi}$. Use
$v(z)=v_2(\gcd(a,b))$ for $z=a+b\omega$. Inertness gives
$v_2(N(z))=2v(z)$. Thus the two invariant factors in the toolkit's
[group structure](../draft/curve.py) both have 2-adic valuation
$v(1-\pi_C^n)$ for curve $C$ over a degree-$n$ extension.

Both Frobenius elements have order three modulo 2. No 2-torsion
appears unless $3\mid n$. Directly from the seed we get

| Curve | $\pi_C^3\bmod16$ | $v(\pi_C^3-1)$ | $v(\pi_C^3+1)$ |
|---|---|---:|---:|
| $E$ | $1+6\omega$ | 1 | 1 |
| $F$ | $5+8\omega$ | 2 | 1 |

Every further squaring adds one to the minus valuation, because
after the first squaring the element is 1 modulo 4. Odd powers
preserve the valuation by the geometric series. Hence at degrees
$n=3\cdot2^j$, the complete 2-primary subgroups are
$$
E(\mathbb F_{p^n})[2^\infty]\simeq(\mathbb Z/2^{j+1})^2,
\qquad
F(\mathbb F_{q^n})[2^\infty]\simeq(\mathbb Z/2^{j+2})^2.
$$

| Degree over each base | Outer | Companion |
|---:|---|---|
| 3 | $C_2^2$ | $C_4^2$ |
| 6 | $C_4^2$ | $C_8^2$ |
| 12 | $C_8^2$ | $C_{16}^2$ |
| 24 | $C_{16}^2$ | $C_{32}^2$ |
| 48 | $C_{32}^2$ | $C_{64}^2$ |
| 96 | $C_{64}^2$ | $C_{128}^2$ |

This is a genuine inverse system under point doubling. Its limit
is rank two over $\mathbb Z_2$. A base point $P$ of odd order has
one half in its original group. Over the cubic extension its four
halves are that half plus the four points of $E[2]$. The CM rotation
cycles the three nonzero offsets because $\omega$ has no eigenline
over $\mathbb F_2$. Choosing one nonzero offset breaks the symmetry.
A halving history therefore has four choices per step, whereas the
phase tower has two. Even the infinite family of fields of degrees
$2^j$ alone never contains these additional halves.

Run `python3 -Werror -m notes.155_code.towers` for the certificates,
or append `--search` to regenerate the eight examples. The tests
lift the norm targets through modulus $2^{257}$, check the six
controls, build the marked pairs and check the signed wraps. They
also compare the point formulas with the toolkit invariant factors
through extension degree 99 and check the field valuations through
power-of-two degree $2^{64}$ by modular squaring.
