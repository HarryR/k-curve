# Which zero-carry triangles come from Eisenstein symmetry?

[Affine carry](161_affine-carry.md) · [Toolkit](../draft/zero_carry.py) · [Reproduce](162_code/triangles.py)

**The cubic triangles persist at every depth. The six extra ratios at
79 close only through depth two.** The paired command selects a ratio
via Eisenstein reduction. A separate prime-square congruence decides
whether the normalized triangle closes.

## Remove the choice of curve

Let $m>3$ be prime and normalize the edges to $(1,r,-1-r)$. In note
161 the unit converting integer coefficients to Frobenius steps is
invertible. Thus it drops out of the zero test. At depth $d$ define
$$
T_d(a)=a^{m^{d-1}}\bmod m^d,\quad
B_d(r)=1+T_d(r)-T_d(1+r)\pmod{m^d}.
$$
Each additional powering by $m$ gains at least one digit of agreement
between representatives congruent modulo $m$, by binomial expansion.
So $T_d$ depends only on the residue and is compatible across depths.
For a unit it is the unique $(m-1)$st root of unity with that residue
(by Euler's theorem and simple-root lifting). Every triangle closes at
depth one. At depth two $B_2/m$ is the normalized carry before the
unit conversion. Higher depths here test the same Teichmüller labels
in the scalar ring. No extension-field points are required.

For $r\ne0,-1$ put $Q_m(a)=(a^{m-1}-1)/m\bmod m$ for the **integer**
arguments $a=r,r+1$. Then
$$
B_2(r)/m=rQ_m(r)-(1+r)Q_m(1+r)\pmod m.
$$
Equivalently this is $\sum_{k=1}^{m-1}(-1)^k r^k/k$ by the binomial
theorem. It is cheap to evaluate with two modular powers even though
the polynomial has degree $m-1$. No polynomial interpolation is needed.

| $m$ | $Q_m(11)$ | $Q_m(12)$ | $B_2(11)/m$ |
|---:|---:|---:|---:|
| 59 | 30 | 57 | 0 |
| 79 | 7 | 13 | 0 |
| 97 | 91 | 24 | 34 |

At 79, $11\cdot7-12\cdot13=-79$. At 59 the same triangle closes
although $3\nmid58$, ruling out a requirement for a nontrivial cubic
root in the scalar field. This control tests scalar arithmetic alone.

## Which triangles survive indefinitely?

Apart from $0,-1$, **exactly** the roots of $r^2+r+1=0$ close at
every depth. For such $r$, its lift $z$ is a primitive cube root and
$1+z=-z^2$ is already the lift of $1+r$.

Conversely, closure at every depth means $1+z=w$ in the $m$-adic
integers, with both $z,w$ roots of unity. The number field they
generate embeds into the complex numbers. There $|1+z|=|z|=1$
forces $\operatorname{Re}z=-1/2$, hence $z^2+z+1=0$. Reducing the
algebraic identity gives the claim. This proves eventual separation
for every other ratio, without a uniform bound on the first failure.

At any depth the three signed lifts sum to zero exactly when they do
after permutation and rescaling by a unit. This explains the six
ratios of a generic orbit by the six permutations alone. Two equal
edges give the three ratios $1,-2,-1/2$. Their depth-two test is
$2^{m-1}=1\pmod{m^2}$, the base-2 Wieferich condition. The cubic
orbit has size two since cyclic permutation is already a scaling.
These exhaust the shortened nondegenerate orbits since a stabilizing
permutation is a transposition or a three-cycle.

## Is the paired command special?

With $H=6+3\omega$, $H^2=27(1+\omega)$ and
$N(H^2-11)=553=7\cdot79$. So only these two primes can give
the literal residue 11 from this command. At 79, choosing $\omega=55$
gives 11 and the conjugate choice 23 gives 16, which fails depth two.
At 7 the residue is itself cubic. In the paired orientation at 97
the command gives 2, which also fails depth two.

At 79 the next digit gives $B_3(11)=18\cdot79^2\bmod79^3$.
All six ratios therefore separate at depth three. We tested the
**normalized** lift of the visible ratio. Applying the original CM
command to a lifted point also includes its own displacement from
note 161.

## Finite checks

Run `python3 -Werror -m notes.162_code.triangles` from the repository root.
For every prime from 5 through 4000 we enumerated all ratios, grouped
the extra roots and tested each at depth three.

| $m\bmod 3$ | Primes | No generic orbit | One | Two |
|---|---:|---:|---:|---:|
| 1 | 271 | 231 | 38 | 2 |
| 2 | 277 | 226 | 48 | 3 |

The repeated-edge orbit occurred at 1093 and 3511. No extra orbit
survived depth three in this range. The counts give no general depth
bound or asymptotic frequency.

A separate targeted scan evaluated both orientations of $H^2$ at every
split prime from 5 through 100000 (9568 evaluations). After removing
degenerate and cubic cases, the complete hits were

| $m$ | $\omega$ | $r$ | $B_3(r)/m^2$ |
|---:|---:|---:|---:|
| 79 | 55 | 11 | 18 |
| 9337 | 4937 | 2608 | 4517 |

These are tests of split primes, with no companion-prime requirement.
On the four named k1 curves, neither orientation of $H^2$ closed at
depth two on either prime. We did not enumerate their other ratios.

A supplied ratio costs $O(d\log m)$ modular multiplications on
$d\log_2 m$-bit residues. A full row still visits $m$ ratios. For an
unknown pair of affine points this classifies candidate relative
multipliers, leaving the mixed carry of note 161 unresolved.
