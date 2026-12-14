# Two loop displacements share a sixth root of unity

[Exact checks](137_code/harmonics.py) · [Angles and counts](136_angles-and-counts.md) ·
[Addition loop](135_addition-loop.md) · [Scalar loop](134_scalar-action.md)

Use the toolkit orientation on secp256k1. The common finite grid has
$C=Np$ ticks. A multiplier has two residues, one for each projection.
Write $A=W_A$ for the first addition loop and $B=W_H$ for the shortcut
loop at step 54. Let $I$ be the identity and set

$$
n=172481148941354156267757654979685249459,\\qquad d=3^{81}.
$$

## An exact identity before taking angles

The two first crossings have outer quotients $-\\omega$ and $+\\omega$.
The respective transported multipliers are $n$ and $H^{54}=-d$.
The two minus signs give the same normalized displacement.

$$
A=(1,1-\\beta/n),\\qquad B=(1,1-\\beta/d),
$$

$$
\\boxed{J=n(A-I)=d(B-I)=(0,-\\beta).}
$$

All divisions here are in the inner field. For the two-step comparison
in note 136, use $n(A^2-I)=d(A+I)(B-I)$. These are identities of
operators on the whole finite cover. They hold at every starting tick.

For $X=(P,Y)$ both normalized displacements give $(O,[-\\beta]Y)$.
Multiplying this result by $-\\omega^2$ restores $(O,Y)$ exactly.
This requires an observed **lifted** displacement. Both loops leave
the outer point fixed, so its displacement alone is always zero.

## The six orientations

Let $e=(0,1)$ be the inner projector. On the inner component the shared
factor satisfies the sixth cyclotomic equation

$$
J^2-J+e=0,\\qquad J^3=-e,\\qquad J^6=e.
$$

Restore the outer component with $U=(1,0)+J=(1,-\\beta)$. This unit
fixes the outer point and rotates the inner lattice by $-60^\\circ$ in
the convention $\\omega=e^{2\\pi i/3}$. Multiplying $s+t\\omega$ by
$-\\omega$ gives $t+(t-s)\\omega$. On the three inner turns this reads

$$
(s,t,s-t)\\longmapsto(t,-(s-t),s)\\pmod1.
$$

The third application negates all inner readings. The sixth returns
them. In the orbit numbering of [note 129](129_k1-common-phase.md)
the powers of $U$ visit classes $0,5,4,3,2,1$.

Put $m=(p-1)/6$. On secp256k1, $m\\equiv1\\pmod6$. The inner component
of $B$ has order $m$. Every nonzero inner label $y$ has a unique
factorization

$$
y=(-\\beta)^i v,\\quad 0\\le i<6,\\quad v^m=1.
$$

Since $y^m=(-\\beta)^i$, one power and six unit comparisons separate
the orientation. The residual $v$ belongs to the return subgroup.
This gives $v$ as a field element and leaves its exponent relative
to $B$ undetermined. For the addition loop $A$ the orientation factor
is $-1$. For $B$ the factor is $1$.

## Harmonics and the additive grid

The Fourier characters of the finite grid are
$\\chi_k(t)=\\exp(2\\pi i kt/C)$. For an affine motion $t\\mapsto ut+c$,

$$
\\chi_k(ut+c)=\\chi_k(c)\\chi_{ku}(t).
$$

Translation supplies a phase factor. An invertible multiplier permutes
the frequencies. Addition of positions corresponds to multiplication
of their character values. These facts give the harmonic interpretation
of the common torus. Both projected point groups retain their additive
laws. The multiplicative structure describes scalar composition.

The shared displacement identity now gives an equality at two harmonics
of every character, for the same input $t$:

$$
\\boxed{
\\left(\\frac{\\chi_k(At)}{\\chi_k(t)}\\right)^n
=
\\left(\\frac{\\chi_k(Bt)}{\\chi_k(t)}\\right)^d
=\\chi_k(Jt).
}
$$

The exponents act on the phase ratios. They do not count loop
iterations. In particular this does not imply $A^n=B^d$.
The experiment uses exact integer phase numerators throughout.

## What generalizes?

For a transported Eisenstein multiplier $z$ with outer quotient $q$,
write $W_z$ for the centered shortcut divided by the transported
multiplier. Then $z(W_z-I)=-\\rho q=(0,[q]_\\pi)$.
This follows by subtracting $z$ from $z-\\rho q$.
For the first positive integer crossing the quotient is a lattice unit.
Its order on the inner side varies across the named curves.

| Curve | Integer carry | First $H$ carry | Order of the integer carry |
|---|---|---|---:|
| secp160k1 | $-1-\\omega$ | $-1+\\omega$ | 3 |
| secp192k1 | $1$ | $3\\omega$ | 1 |
| secp224k1 | $-1$ | $-1$ | 2 |
| secp256k1 | $-\\omega$ | $\\omega$ | 6 |

Run `python3 -Werror -m notes.137_code.harmonics` to check the general
carry formula on all four curves and the secp256k1 identities on
the integer grid, the three turns and actual affine pairs.
