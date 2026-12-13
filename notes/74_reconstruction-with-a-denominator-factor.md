# Reconstruction with a known factor in every branch denominator

Suppose a branch guarantees that its lifted abscissae $x=a/c$ in lowest
terms satisfy $N(a)\le U$, $N(c)\le V$ and $D\mid c$, with $D\ne0$
given before the query. Let $\pi$ be a split reduction prime of norm
$p$ where $D$ and the denominators are invertible. A signed public
point supplies the residue $\bar x$.

**Lemma.** At most one abscissa in that branch window reduces to
$\bar x$ whenever
$$
4UV < p\,N(D).
$$

Write $c=D b$. Reconstruct $a/b$ from the public residue
$\bar D\bar x$ in the bounds $N(a)\le U$, $N(b)\le V/N(D)$, then
divide by $D$. Indeed, if two candidates give this residue, $\pi$
divides $a_1 b_2-a_2 b_1$. The norm of that determinant is at most
$4UV/N(D)$. Under the stated condition it must vanish. This proves
uniqueness within the promised window. An exhaustive bounded search
is complete there. A faster reconstruction routine needs its own
completeness argument before a miss can exclude the branch.

For a cubic path starting with $v_t(x)=0$ on a model with $t\mid B$,
$t=1-\omega$, [Note 73](73_cubic-fold-denominator-orders.md) gives
$D=t^{2i}$ at depth $i$. Its norm is $9^i$. In a mixed path starting
with poles at both $(t)$ and $(2)$, $i$ cubic folds and $j$ doublings
supply an additional denominator factor of norm $9^i16^j$, beyond the
known initial parts at those primes. Thus these factors divide the
field-size **requirement for the same numerator and denominator
budgets**. Computational cost and the fraction of targets covered
require separate accounting.

The budgets can be chosen before seeing a target. For example, the
homogeneous cubic map sends a family with norm caps $(U,V)$ into caps
$$
U'=\big(U^{3/2}+4|B|V^{3/2}\big)^2,\qquad V'=9U^2V.
$$
Here $|B|=\sqrt{N(B)}$. Passing to lowest terms can only decrease
the caps. On the fixed seed of Note 73 the logarithmic height grows
as $\Theta(3^i)$, while $\log N(D)=i\log 9$. The sufficient
reconstruction horizon therefore still has depth $\log_3\log p+O(1)$.

## One signed branch checked end to end

On $E_3$ take the family $S=\{(u,\pm2):u^3=1\}$ over the Eisenstein
field. The first signed fold is
$$
(u,y)\ \longmapsto\
\left(\frac{13u}{t^2},\,\frac{-23y}{t^3}\right).
$$
The input bounds are $(1,1)$ for $x$. The output abscissa bounds
are $(U',V')=(13^2,9)$, with $D=t^2$ throughout the family.
Multiplying $\bar x$ by $\bar t^2$ leaves an integral numerator.
Under $4U'<p$ it is the unique representative in its disk and is
recovered by the existing nearest-lattice lift. Check that it is
$13$ times a cube root of unity, then check the signed ordinate.
With one registered seed rather than the whole family, check its
particular root and ordinate.

We tested every signed target including infinity on two prime-order
reductions. On the smaller one, $4U'<p<4U'V'$, so only the factored
bound certifies this window. On the larger one both bounds hold.
The accepted sets equal the independently computed signed forward
images, with coverage $6/n$ on each curve. The improvement here is
an exact factor of nine in the sufficient modulus threshold. Direct
lookup of this fixed family already uses six entries.

The factor depends on a proposed branch. An unrestricted public target
may be outside every promised window. Comparing several branches also
requires accounting for overlaps between their signed forward images.
Run the exhaustive check from the repository root.
`python3 notes/74_code/known_denominator.py`. [Verification code](74_code/known_denominator.py)
