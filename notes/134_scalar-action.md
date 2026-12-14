# A scalar loop that fixes the outer point

[Toolkit](../draft/k1_phase.py) · [Experiment](134_code/actions.py) ·
[Common phase](129_k1-common-phase.md) · [Public trace](133_ecdsa-trace.md)

For secp256k1, compare two ways of applying the outer scalar of
$H^{54}$, with $H=6+3\\omega$. Center the scalar in the outer lattice,
apply that representative to both points, then undo the original 54
steps on both curves. The resulting map is exactly

$$
(P,Y)\\longmapsto (P,[\\gamma]Y),\\qquad
\\gamma=1-\\beta/3^{81}\\pmod p.
$$

Its order is $(p-1)/6$. It generates the entire set of return positions
of the original motion at a visited outer point with nonzero companion.
The chronological order of those returns can differ.

## Scalar choice on the common cover

Take $\\rho=\\pi-1$, $L=\\rho\\pi$ and $C=Np$. On the finite grid,
a common multiplier is a pair $(a,b)\\in\\mathbb F_N\\times\\mathbb F_p$,
encoded as one integer modulo $C$. It acts on a point pair by
$([a]P,[b]Y)$. The common lattice already contains the two projectors.

$$
\\pi\\mapsto(1,0),\\qquad -\\rho\\mapsto(0,1).
$$

They sum to one and multiply to zero modulo $L$. Fixing the outer
scalar leaves the inner multiplier free. For example $1$ and $1+N$
act identically outside but differently inside. A scalar action on this
finite group cannot move data between components by an additive map
because the group orders are coprime.

There is no lift from outer scalars that simultaneously preserves
one, addition and multiplication. Adding the lifted one $N$ times
would have to give zero, whereas the actual result is $(0,N\\bmod p)$.
For secp256k1 even multiplicativity and preservation of the common
negative sign conflict. Since $N=1\\bmod4$, some outer scalar squares
to $-1$. Its lifted inner component would have to square to $-1$
modulo $p$, impossible since $p=3\\bmod4$.

## A centered lift with a correction

Choose the nearest representative $r_a=a\\bmod\\rho$ and define
$B(a)=r_a\\bmod\\pi$ in the field. Then $S(a)=(a,B(a))$ respects sign
and the CM rotation because both preserve the hexagonal cell.
For $r_a r_b=r_{ab}+\\rho q$, we have

$$
S(a)S(b)-S(ab)=(0,-[q]_\\pi).
$$

The same formula holds for addition using the quotient of $r_a+r_b$.
Store a general multiplier as $S(a)+(0,\\delta)$. Recombining both
components before composing gives exact associative arithmetic.
Discarding $\\delta$ chooses a fresh representative at each step.

In the public ratios of [note 133](133_ecdsa-trace.md), lifting the
numerator and denominator separately gives $S(s)/S(r)$. Replacing $s$
by $N-s$ negates this ratio exactly. All three test ratios differ on
the inner side from first dividing modulo $N$ and then lifting. The
choice to center is a geometric convention.

## The first difference gives a loop

Let $h_N,h_p$ be the two multipliers for $H$. Write
$H^j=r+\\rho q_j$ for its outer reduction. The transported multiplier
is $(h_N^j,h_p^j)$ and the centered one is
$(h_N^j,h_p^j+[q_j]_\\pi)$. Their ratio is

$$
W_j=S(h_N^j)H^{-j}=(1,1+[q_j]_\\pi/h_p^j).
$$

At the first nonzero quotient on secp256k1, $q_{54}=\\omega$ and
$H^{54}=-3^{81}$ as in [note 108](108_secp256k1-scale.md).
This gives the stated formula. The following checks use the toolkit
orientation throughout.

| Curve | First $j$ | Outer quotient | Order of $W_j$ | Visits under $H$ per visited point |
|---|---:|---|---:|---:|
| secp160k1 | 34 | $-1+\\omega$ | $(p-1)/2$ | $(p-1)/15$ |
| secp192k1 | 41 | $3\\omega$ | $(p-1)/6$ | $(p-1)/6$ |
| secp224k1 | 47 | $-1$ | $p-1$ | $(p-1)/9$ |
| secp256k1 | 54 | $\\omega$ | $(p-1)/6$ | $(p-1)/6$ |

Each reported order $d$ passes $W_j^d=1$ and $W_j^{d/r}\\ne1$ for
every prime divisor $r$ of $d$, using the checked factorizations of
$p-1$. Where the last columns agree, the two return subgroups coincide
by uniqueness of subgroups of a given order in the cyclic field group.
On the other two curves the shortcut permits motions outside the original
return subgroup. No claim of a general equality is needed.

```python
from draft import K1Phase

k = K1Phase("secp256k1")
P = k.curve.generator().xy()
W = k.scalar_loop(54)
outer, gamma = k.labels(W)
assert outer == 1 and gamma != 1
assert k.scale_state(W, P, 1) == (P, gamma)
assert k.scale_state(pow(W, -1, k.modulus), P, gamma) == (P, 1)
assert k.lift_scalar(*k.split_scalar(W)) == W
```

## Combining the loop with addition

Let $T$ translate by the two marks $(G,S)$. Composing right to left,
$W T W^{-1} T^{-1}$ translates by $(O,[\\gamma-1]S)$.
For $\\gamma\\ne1$ this generates all $p$ additive positions, including
zero. In particular, raising this translation to the inverse of
$\\gamma-1$ modulo $p$ gives the pure inner unit step. Both this
commutator and the multiplicative loop were checked on affine point pairs.

The motion set matters. For secp256k1 the orbit quotient of note 129
has order six. Adjoining doubling to $H$ adds class 4, hence three
classes are reachable. Adjoining negation adds class 3 and reaches
all six. Since $H$ already covers every nonzero outer label, the
numbers of inner positions over each are $(p-1)/6$, $(p-1)/2$ and
$p-1$ respectively. These are choices of motion, independent of the
observed outer coordinates. A specified lift can be moved directly.
The loop alone cannot determine which lift was previously used.

Run `python3 -Werror -m notes.134_code.actions` from the repository root.
