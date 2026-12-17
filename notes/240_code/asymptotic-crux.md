# Why the interpolation nodes run out

[Note 240](../240_relation-and-gaussian-lattices.md#grouped-sphere-calculation) · [Experiments in note 241](../241_cm-interpolation.md)

The December 16 construction has two independent size tests. The first
asks how many multiples of the base point are distinct. The second asks
how many nonzero residues the coefficient ring has. The ten eight-bit
models all take the early exit. If we deliberately plan a sphere beyond
that exit, every group also fails the second test.

Use the manuscript's $q=p^m$ for **field size** and $r$ for **point
order**. In much of the CM notebook the letter $q$ denotes the other
prime. Substituting it here would count nodes in the wrong field.

## Which part of the algorithm would run?

With $n=3+\lceil\log_2 q\rceil$, [Section 4][order] sets

$$
a=\lceil\sqrt n\rceil,\quad d=\left\lceil\sqrt{12n/\lceil\log_2 n\rceil}\right\rceil,
\quad g=\lceil a/d\rceil,\quad
B=2^{2\lceil n/(2a)\rceil}+1,\quad Y=B^g.
$$

The direct test stops at $r\le8aB$. All models here have $m=1$,
$128<p<256$, $n=11$, $a=4$, $d=6$, $g=1$, $B=Y=17$. The threshold
is 544, above even the Hasse upper bound for these fields. The
[planner](check.py) uses certified orders and skips enumeration.
It measures a specified query in isolation.

[Section 5][family] also needs $s$ nodal parameters $u_j$ distinct
up to inversion, excluding $0,\pm1$. In odd characteristic there are
$(q-3)/2$ such pairs. These specify the moving **points**. They are
a different list from the interpolation nodes.

## Why does Section 7 ask for so many values?

1. After projection, the polynomial $G(S)$ has degree at most $K$.
   The prescribed choice has $K\ge\max(4Y^2,128s^2(e_0+1))$.
   Here $s$ counts transformed columns and $e_0$ clears net denominators.
   Even $4Y^2=1156$ exceeds every $p-1$ in the cohort.
2. For one chain summand, ordinate branch and slope choice, [Section
   7][lift] computes a different polynomial. Its guarantee is
   $\widehat H(t)\equiv D_{\rm w}H_{\rm can}(t)\pmod{t^{K+1}}$.
   A truncated unit and its truncated inverse multiply to one through
   degree $K$. Their ordinary product can have a tail. Evaluation at a
   unit does not discard that tail.
3. The shift $J_0=C^2+1$ makes both powers positive for each of $r_0$
   pairs. Here $C$ bounds the integer variables on the quadratic
   constraints. It is independent of the symbol used for the sphere
   center. With $E_*$ bounding the explicit exponent on the signed
   support, the sufficient sample count is

$$
N=1+E_*+3Kr_0J_0,\qquad \deg \widehat H<N.
$$

The ordinary tail can contaminate even the constant coefficient.
After interpolation keep degrees $0,\ldots,K$, undo the shell
denominator, sum groups, substitute $t(S)$, restore the branch
multipliers and project. Only then evaluate $G(1)/D(1)^{e_0}$.
Taking one value of $\widehat H$ at $t=1$ skips these operations.

## Why exactly $q-1$?

Write $D_{\rm w}=p^eD'$ with $p\nmid D'$. The lift
$R=(\mathbb Z/p^{e+1}\mathbb Z)[t_0]/(\widetilde f)$ has residue
field $k=\mathbb F_q$. An element is invertible exactly when its
residue is nonzero.

* Separating the two sides of a signed difference can introduce
  negative exponents of the node $\lambda$. Thus $\lambda$ must be
  a unit, even though the combined polynomial has no negative powers.
* The Vandermonde determinant is a product of node differences.
  It is a unit exactly when the residues are pairwise distinct.

Hence **$N\le q-1$ is necessary and sufficient for this node list**.
Each residue has many lifts when $e>0$. Two lifts of one residue have
a noninvertible difference. Increasing precision adds no usable slots.

There is a concrete obstruction even if every unit lift is sampled.
For $N>q-1$ both zero and

$$
F(t)=p^e(t^{q-1}-1)
$$

have degree below $N$ and give zero at every unit of $R$. Reduction
of the unit gives $\bar\lambda^{q-1}=1$, so the remaining factor of
$p$ kills the value. Both obey low-coefficient divisibility by $p^e$.
After the prescribed division their constants differ by $-1/D'$ in
$k$. This proves ambiguity for the general interpolation problem.
It leaves open how much structure the actual group polynomials have.

## Two ways of enlarging a field

**Fix the entire original group calculation.** For the same polynomial
and the same $N$, the smallest relative residue degree is

$$
d_{\min}=\min\{j\ge1:q^j-1\ge N\}=\lceil\log_q(N+1)\rceil.
$$

Adjoin to $R$ a root of a monic lift of a degree-$d_{\min}$
irreducible over $k$. Embed the original coefficients unchanged.
Interpolate over this larger ring. Uniqueness ensures that the answer
lies in the embedded $R[t]$, so descend before dividing low coefficients.
This is a possible extension of the experiment. The [manuscript][fallback]
uses consecutive multiples if the required residues are unavailable.

**Change the input field.** Recompute $n,B,Y$, the group cardinality,
block projections, chain and budgets. A point already defined over the
smaller field keeps its original order under inclusion. Changing fields
alone cannot move these points past the small-order test. The fixed
polynomial calculation above supplies no crossover for new inputs.

## What the asymptotic statement buys

With $D_*=2^{O(\sqrt n)}$ denoting the manuscript's small factors,
$N\le Y^2D_*$ and $\log_2Y=O(\sqrt{n\log n})$. Hence
$\log_2N=o(n)$ while $\log_2 q=n-O(1)$. Eventually enough residues
exist. For a particular group the exact test remains $N\le q-1$.

The [cost schedule][arrays] returns one ring element per node, charges
up to $D_*NK$ operations for evaluating the representatives, $O(N^3)$
for ordinary Lagrange interpolation and $D_*(K+N)$ live bits for the
long arrays. This excludes the local work at each node. [Section
8.1][crt] reconstructs a value **at one node** using auxiliary primes.
In a power basis of absolute degree $m$ its integer polynomial bound is
$D_Z=(m-1)W$. Moving node arithmetic to absolute degree $md_{\min}$
changes that bound to $(md_{\min}-1)W$ in the corresponding presentation.

From the repository root run

~~~sh
python3 -IBS notes/240_code/check.py --all --sphere 0 2 5
~~~

Counting each slope group once across branches gives 138 budgets
from $508\,420\,385\,293\,805\,466$ to
$247\,143\,004\,852\,881\,472\,333\,038\,626$.
The same node list can be reused across groups. Each group still needs
its own values. [Note 241](../241_cm-interpolation.md) computes the
degree histogram and tests how far the bounds can be reduced.
These are symbolic budgets. No interpolation arrays were allocated.

[order]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/search.tex#L27-L68
[family]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/tate.tex#L7-L42
[lift]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/lifting.tex#L7-L59
[fallback]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L140
[arrays]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/cost.tex#L9-L40
[crt]: ../../stuff/kzoacn-math/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/build/arithmetic.tex#L3-L15
