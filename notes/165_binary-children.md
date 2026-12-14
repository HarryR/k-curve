# What distinguishes the binary children?

[Triangle identities](164_triangle-identities.md) · [Toolkit](../draft/zero_carry.py) ·
[Experiment](165_code/children.py)

Work modulo $n=m^d$ with $m>3$ prime and $d\ge2$. Write $T=T_d$,
$B(r)=1+T(r)-T(1+r)$ and $U(r)=f^{A_d(r)}=(1+T(r))/T(1+r)$
where defined. The two gaps are $B(2r)$ and $B(2r+1)$. They refer to
adjacent intervals after subdivision, with the same normalization as
in note 164.

## The reflection that exchanges the children

Set $S=B(2r)+B(2r+1)$ and $D=B(2r)-B(2r+1)$. Expanding and using
multiplicativity gives
$$
S=B(1)+T(2)B(r),\qquad
\boxed{D=T(2)(T(r)+T(r+1))-2T(2r+1).}
$$
Thus $D$ is twice the difference between the arithmetic midpoint of
the lifted endpoints and the lifted midpoint. The two children are
$(S+D)/2$ and $(S-D)/2$. These equations include zero and opposite edges.

The involution $r\mapsto-1-r$ negates the centered coordinate
$x=2r+1$. It preserves $B(r)$ and $S$, swaps the children and negates
$D$. At its fixed point $x=0$ the split is even. In note 164 the
mode difference $M_1-M_2$ was odd under **inversion**, a different
reflection. Neither symmetry alone implies the other.

On 79 at depth two, in units of 79 modulo 79:

| $r$ | $2r+1$ mod 79 | Parent | Left | Right | Difference |
|---:|---:|---:|---:|---:|---:|
| 11 | 23 | 0 | 41 | 0 | 41 |
| 67 | 56 | 0 | 0 | 41 | $-41$ |

The two closed parents give the same total. The gap moves to the
opposite child. Here 23 is a primitive cubic root, so the right child
of 11 stays closed through the entire tower.

## The missing phase is another triangle

For $x\ne0$, put $t=r/(r+1)$ when $r\ne-1$. Normalize the pair
$(r,r+1)$ by its second entry. Then
$$
\frac{T(r)+T(r+1)}{T(x)}=U(t),\qquad
\boxed{D=2T(x)\left(f^{A_d(t)-J_d(2)}-1\right).}
$$
For $r=-1$ swap the two entries and use $t=0$. At $x=0$ return
$D=0$ directly. The identity follows from $2=T(2)f^{J_d(2)}$.
For ordinary nonzero edges reflection inverts $t$, leaving $A_d(t)$
unchanged. The sign comes entirely from $T(x)$. Equal children occur
precisely at the fixed point or when the new phase equals $J_d(2)$.

For a primitive cubic ratio $r$, put $\delta=1+2T(r)$, so
$\delta^2=-3$. Here $T(r)+T(r+1)=\delta$ and
$J_d(\delta)=J_d(3)/2$ in the odd-order exponent ring. Hence
$$
D=2\delta\left(f^{-J_d(2)}-f^{-J_d(3)/2}\right).
$$
This special split uses just the calibrated doubling and norm-three
commands. Choosing the conjugate cubic root negates $\delta$.

## When two measurements suffice

A phase gives a relative error. A gap gives the same error in fixed
integer units. If both are retained for the parent, then
$$
B(r)=T(1+r)(U(r)-1).
$$
If $B(r)\ne0\bmod m^d$, let $v$ be its $m$-adic valuation. Both
factors to be divided have the same valuation $v<d$, so
$$
\boxed{r=\frac{B(r)/m^v}{(U(r)-1)/m^v}-1\pmod m.}
$$
Divide integers first, then invert a unit modulo $m$. This recovers the
ratio even if several low digits vanished. If only the exponent is
supplied, first compute $U=f^A$. An alternative with two normalized
phases uses $U(-1-r)-1=-B(r)/T(r)$. Their quotient
$-(U(r)-1)/(U(-1-r)-1)$ after cancellation reduces to $r/(1+r)$.

At zero gap these divisions become $0/0$. For nondegenerate ratios
other than cubic roots, note 162 proves that some depth eventually
has a nonzero gap. It supplies no uniform bound on that depth.
The formula requires both calibrated measurements. A kernel **point**
representing a multiple of a marked generator does not supply the
integer coefficient automatically. Computing either measurement from
an unrelated affine pair remains open in this approach.

## A counterexample even with the parent gap

At $m=1093$, $d=2$, the two primitive cubic roots are 151 and 941.
The base-2 Wieferich congruence gives $T(2)=2$, so $B(1)=0$ as well.
Cycling any of $1,151,941$ through the cubic action visits exactly
those three ratios. All three phases, hence all three modes, vanish
for every starting choice. The following values are divided by 1093
and reduced modulo 1093.

| $r$ | Parent | Left | Right | Difference |
|---:|---:|---:|---:|---:|
| 1 | 0 | 157 | 936 | 314 |
| 151 | 0 | 824 | 269 | 555 |
| 941 | 0 | 269 | 824 | 538 |

So even the complete depth-two triple plus the parent gap cannot
universally specify $D$. This counterexample concerns scalar arithmetic
at a split prime and requires no particular companion curve.

We tested the 148 split primes from 7 through 2000. Entries count
primes with at least two ratios sharing the indicated data and giving
different differences. The survey uses nonzero ratios with all three
phases defined. It compares relative units directly since the
Frobenius exponent is bijective on principal units. For chirality,
$M_1-M_2=(W^2-W)(A(wr)-A(w^2r))$, with an invertible prefactor.

| Depth | Triple | Parent gap and chirality | Parent gap and triple |
|---|---:|---:|---:|
| 2 | 46 | 84 | 1 |
| 3 | 1 | 1 | 0 |
| 4 | 0 | 0 | 0 |

The sole depth-two failure in the final column is 1093. Empty cells
of the search in higher precision give no general injectivity theorem.

Run `python3 -Werror -m notes.165_code.children`. Additional checks
cover every ratio on 97/79 at depths 2–4 and selected inputs on both
sides of the four named k1 pairs at depth four. Given $r$, the split
costs $O(d\log m)$ modular multiplications at $O(d\log m)$ bits.
The finite survey visits every ratio and is separate from that cost.
