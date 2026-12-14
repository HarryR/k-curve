# Transport between the two 2-adic towers

[Experiment](156_code/transport.py) · [Three towers](155_two-adic-towers.md) ·
[The 32 positions](153_positions.md) · [The paired action](110_companion-curves.md)

## What can be matched?

Write $\mathcal O=\mathbb Z[\omega]$, $A_n=\mathcal O/2^n\mathcal O$.
Since 2 is inert, $A_1=\mathbb F_4$. Choose compatible primitive
torsion points $T_n$ on $E$ and $S_n$ on $F$, with $2T_{n+1}=T_n$
and similarly for $S$. At level one, $T_1,\omega T_1$ are independent
because $\omega$ permutes the three nonzero points. Lifting this
basis gives a basis over $\mathbb Z/2^n$ at every depth.
Here $[a+b\omega]T$ means $[a]T+[b]\phi T$ on the relevant curve.

The map in the orientation of note 110 is
$$
J_n([z]T_n)=[\bar z]S_n,\qquad
(a,b)\longmapsto(a-b,-b)\pmod{2^n}.
$$
It is an additive isomorphism. Conjugation twice restores the input.
Doubling to the preceding layer reduces the label, so
$2J_{n+1}(P)=J_n(2P)$. For a CM action $\alpha$,
$J_n[\alpha]=[\bar\alpha]J_n$. In particular a cubic rotation
on one curve becomes its inverse on the other.

The seed fixes the CM action but does not choose the two primitive
torsion points. After fixing a source basis, there are
$3\cdot4^{n-1}$ possible target generators at depth $n$. Requiring
the conjugate action still allows multiplication of $J_n$ by any
unit of $A_n$. The original odd-order marks cannot supply this basis
by scalar multiplication.

## The one-level displacement

For the secp256k1 pair at extension degree $3\cdot 2^j$ the full
2-primary parts are $E[2^{j+1}]$ and $F[2^{j+2}]$ by note 155.
Write $n=j+1$. Matching equal depths uses the subgroup
$F[2^n]\subset F[2^{n+1}]$, of index four. In level-$n+1$
coordinates the forward injection sends $z$ to $2\bar z$.
In the other direction, doubling followed by $J_n^{-1}$ is onto
with kernel $F[2]$. Their composition on $E[2^n]$ is doubling.
The inverse of the injection on its image instead divides an even
label by two, then conjugates modulo $2^n$.

Thus there is a bijection at equal depth, and a four-to-one map
from the larger group at equal field degree. A given image in the
latter case leaves two bits unspecified.

## The precise Frobenius law

Let $\pi_F=\overline{1-\pi_E}$. Then
$$
\boxed{J_n\operatorname{Fr}_E=(1-\operatorname{Fr}_F)J_n.}
$$
Both operators act on geometric torsion. This compares an endomorphism
with its complement. An identification commuting with the two
Frobenius maps themselves is impossible for $n\ge2$ on this pair.
Their determinants would coincide modulo four, but $p=3\bmod4$ and
$q=1\bmod4$. Changing bases cannot alter a determinant.

## Where the 32 positions reappear

Put $\tau=1-\omega$. On primitive torsion labels modulo the six
CM units, $\tau$ has order $2^{n-1}$ for $n\ge2$. Indeed,
$\tau^2=-3\omega$. An odd power cannot be a unit rotation, as
$\tau$ differs from the unit with the same residue modulo 2 even
after allowing a sign modulo 4. For even powers use the order
$2^{n-2}$ of $-3$ modulo $2^n$, obtained by repeated squaring.
Its powers are 1 modulo four and never equal $-1$ there.

At $n=6$ there are $3072/6=512$ primitive classes, arranged in
16 distinct 32-cycles. Here $\tau^{32}=\omega\bmod64$. In contrast,
the corrected rotation in note 153 returns with a minus sign.
The matching period alone does not identify the two actions.

There is also a basis-independent reading of a **ratio** of two
primitive labels. Given a unit $z$ (for instance the ratio to a
chosen reference), define
$$
N(z)=\pm 3^i\bmod 2^n,\qquad i\bmod 2^{n-2}.
$$
The sign and exponent are unique for $n\ge3$ since $-3$ generates
the units congruent to one modulo four. The reading survives
conjugation and changes of CM orientation. It advances by one under
$\tau$, and choosing one more bit of modulus lifts $i$ by one bit.

Why does this require modulus 128 for 32 positions? At modulus 64
the norm only has 16 cyclic slots after ignoring sign. In fact the
script verifies at both 64 and 128 that the norm kernel consists
exactly of the ratios $u/\bar u$. Every homomorphism out of the
unit group invariant under conjugation must kill them, hence factors
through the norm. The norm image at 64 has exponent 16.

### A test that rules out a direct identification

Use $\tau$ steps as in note 153. For an outer multiplier $a$ with
known scalar residue, compute its shift by comparing
$a^{(q-1)/32}$ to the 32 powers of $(1-\lambda)^{(q-1)/32}$ modulo $q$.
Compare with the norm reading at 128.

| Action | Original 32 positions | Local norm positions |
|---|---:|---:|
| $\tau$ | 1 | 1 |
| $\phi$ | 0 | 0 |
| $H$ | 3 | 3 |
| $[3]$ | 2 | 2 |
| $[5]$ | 15 | 22 |
| $[7]$ | 23 | 28 |

The obstruction at 5 goes beyond the norm formula. Modulo 64,
$\tau^{22}=5\omega^2$. More generally every odd integer is
$\pm3^r\bmod 2^n$, hence is a unit rotation times **an even power**
of $\tau$. Any local phase modulo 32 that ignores the six CM units and
advances by one under $\tau$ must assign even shifts to all odd
integers. The original action assigns 15 to 5. No increase in depth
can resolve this incompatibility. Also, doubling moves down a torsion
level and is invertible on the original odd-order group.

## Uses and costs

* **Symbolic transport.** Label storage takes $2n$ bits. Conjugation
  or level reduction uses $O(n)$ bit work. Products and norms need
  a constant number of $n$-bit multiplications. The simple norm-phase
  routine uses $O(n)$ modular multiplications by squaring the step
  at each bit. These operations require no large
  extension fields if labels are supplied.
* **Recovering a torsion label.** Given the torsion basis and point
  $P$, compute $2^{n-1}P$, compare with the four order-dividing-two
  possibilities, subtract the corresponding low digit, and repeat.
  The implemented decoder takes $O(n^2)$ extension-curve group
  operations and constant auxiliary point storage. Rebuilding on
  the other curve takes $O(n)$ group operations. This assumes supplied
  bases and excludes field construction and point generation.
* **Branch tracking.** A depth-$n$ halving history over a fixed
  odd-order point differs from its distinguished base-field lift by
  one point of $E[2^n]$. Tracking that offset costs two bits per step.
  Enumerating the histories costs $4^n$ outputs. To compare histories
  across curves, first supply the base point on each side. The map
  transports offsets only.
* **Explicit point representation.** The minimum extension degrees
  for full depth $n$ are $3\cdot2^{n-1}$ and
  $3\cdot2^{\max(n-2,0)}$. Dense uncompressed affine payloads below
  assume two coordinates, 32 bytes per base-field coefficient.
  Polynomial multiplication in the current extension implementation
  is quadratic in field degree. Storage alone understates runtime.

| Depth | Label bits | Outer degree | Companion degree | Outer point | Companion point |
|---:|---:|---:|---:|---:|---:|
| 6 | 12 | 96 | 48 | 6 KiB | 3 KiB |
| 7 | 14 | 192 | 96 | 12 KiB | 6 KiB |
| 10 | 20 | 1536 | 768 | 96 KiB | 48 KiB |
| 16 | 32 | 98304 | 49152 | 6 MiB | 3 MiB |
| 32 | 64 | 6442450944 | 3221225472 | 384 GiB | 192 GiB |

These are representation estimates, not benchmarks or storage lower
bounds. The exponential cost of explicit extensions is a reason to
keep the module coordinates for transport and compatibility tests.

## Reproduction

Run `python3 -Werror -m notes.156_code.transport`. On 97/79 the script
constructs the two full 4-torsion groups over extensions of degrees
six and three, decodes every label, checks all 256 additions, and
verifies doubling and the complementary Frobenius law. On secp256k1
it tests symbolic labels through level 64, exhausts units at moduli
64 and 128, and checks the phase comparison on known multipliers.
No large extension points are constructed on the named curve.
