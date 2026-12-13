# The signed residue window in a shared CM frame

Write $t=1-\omega$. Work first on the common lift $E_B:y^2=x^3+B$
at $(t)$, with $B\ne0$ integral and $t\mid B$. In the group formulation
take a minimal model, as on the fixture $E_3$. Use smooth-reducing points.
There are two sign questions about $T=H+[t]^iS$ for $i\ge1$.

* Which smooth residue does $T$ occupy? It inherits the residue of $H$
  for both $S$ and $-S$.
* Within that residue, in which direction does $T$ leave $H$ at depth
  $i$? Changing $S$ to $-S$ reverses this direction.

## A translated subgroup is the window

Let $E_1$ be the points reducing to the identity, and $E_j$ for $j\ge1$
the formal neighborhood where $v_t(z)\ge j$, including the identity,
with $z=-x/y$. For a smooth-reducing point define $\rho$ by reduction
to the smooth group of the cuspidal cubic. Here that group consists
of $O,(1,1),(1,-1)$ over $\mathbb F_3$. Label them by $0,-1,1$,
respectively. Thus $\rho$ is additive, its kernel is $E_1$, and
$\rho(S)=\overline{z(S)}$ on either affine smooth residue. These are
the usual smooth reduction sequence and formal parameter at the
identity. [Silverman, *The Arithmetic of Elliptic Curves*, VII.2](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=204)

For $\rho(S)\ne0$, the window occupied at offset $H$ is the shell
$(H+E_i)\setminus(H+E_{i+1})$. Its first internal digit is
$\overline{z(T-H)/t^i}=\rho(S)$. Indeed the signed cubic map gives

$$
 z([t]P)=t\,z(P)\frac{x(P)^3+4B}{x(P)^3-8B}.
$$

The fraction is a unit congruent to one at $t$ when $x(P)$ is a
unit or has a pole. Thus the first signed digit persists under
iteration. On $E_1$ the same identity increases positive depth by one.

For a competing center $H'=H+[t]^i V$ with $V$ smooth-reducing,
subtraction gives an exact *relative* window test:

$$
 T-H'=[t]^i(S-V),\qquad
 T\in H'+E_{i+1}\quad\Longleftrightarrow\quad \rho(S)=\rho(V).
$$

If the two residues agree, $S-V$ is in $E_1$ and the competing shell
of **exact** depth $i$ is excluded. If they differ, $S-V$ has nonzero
residue and the competing shell survives. This test covers every
descendant with the indicated seed residue. It only requires relative
orientation when both reference residues are registered. In the other
case where $\rho(H')\ne\rho(H)$, the two centers already lie in
different cosets of $E_1$.

For comparison with the signed abscissa shell in Note 75, let
$H=(u,w)$ have nonzero smooth residue. For $P=[t]^iS$, the leading
term of $x(H+P)-u$ is $-2wy(P)/x(P)^2$ by the translation formula.
Dividing it by $z(P)$ gives $2w\,y(P)^2/x(P)^3\equiv 2w$ at $t$.
Since $\bar u=1$ and $\bar w=\pm1$, $2\bar w=\rho(H)$. Hence

$$
 \overline{(x(T)-u)/t^i}=\rho(H)\rho(S).
$$

This identifies the earlier coordinate digit with a product of two
local frame labels. For $r=-\omega$, $\rho(rP)=-\rho(P)$. Given
registered rational orbit references $H_0,S_0$ and their local
residues, a relative phase $a_S-a_H$ supplies the factor
$(-1)^{a_S-a_H}$ in the product. A common rotation cancels. A canonical
CF frame at the **public** prime by itself supplies neither registered
local residue. [Note 75](75_translating-a-folded-lift.md)

## A prefix and its whole subtree

Choose three signed digit representatives $D_d$ on the common lift, with
$\rho(D_d)=d$ for $d\in\mathbb F_3$. For example use $O,G,-G$, labelling
each by its actual residue. A word defines the family
$$
 H_{\boldsymbol d}+[t]^k U,\qquad
 H_{\boldsymbol d}=\sum_{j=0}^{k-1}[t]^jD_{d_j},\qquad U\in E_0.
$$
Here $E_0$ denotes the group of smooth-reducing points. If two words
first differ at position $j$ starting from zero, their group difference
is $[t]^j(D_{d_j}-D_{e_j}+[t]W)$ for some $W\in E_0$. The point inside
the parentheses has residue $d_j-e_j\ne0$. The difference therefore
has exact depth $j$, taking depth zero to mean nonzero smooth residue.
This is independent of both remaining tails. A shared prefix of length
$k$ puts all its descendants in the coset $H_{\boldsymbol d}+E_k$.
Pairwise group subtraction verified the first differing depth for
every pair of three-digit words with two different tails in the fixture.

On the prime-order public line of the fixture, $[t]$ is a permutation.
Allowing just the rational tails $U=[m]G$ already gives **every public
point under every prefix**: the reductions of those tails span the line,
and multiplication by $[t]^k$ followed by translation permutes it.
Thus a sparse registered tail family, or another supplied relation
restricting it, changes the routing problem materially. The local prefix
result gives the geometry of a branch; it does not locate an unmarked
public query in that branch.

## Operation sequence on the shared quartet

1. On $E_3$ take $H=G=(1,2)$. The offsets $G,2G$ have opposite
   $\rho$, so their signed residue windows are disjoint from the first
   fold. Use $G,-2G$ as the harder control. They have the same
   $\rho$ and $-2G=G+[t]^2[\omega^2]G$. At depth two the decision
   is exactly whether $\rho(S)=\rho(G)$.
2. Reduce at $p=79$ on the prime-order group of order $97$. Put the
   registered $H,S$ at vertices $A,B$ of the four-point fixture of
   Note 55, with the conjugate CM marking for its construction. The
   supplied observations are the finite sextic orbits of the vertices
   and the labelled sextic orbits of their pairwise sums. The script
   uses the source group directly. The solver sees neither construction
   coefficients nor either translated child.
3. Solve the relative phase constraints in $\mathbb Z/6$ and project
   the supported assignments to $(-1)^{a_B-a_A}$. Apply that parity
   to the registered local frame labels, then test the competing shell.
   The table gives the number of possible relative signs on the
   deliberately ambiguous marking.

| Observations and markings | Relative signs left out of two |
|---|---:|
| All six edges, with every edge reduced separately modulo two before solving | 2 |
| Full sextic masks on five edges, withholding $CD$ | 2 |
| All six full sextic masks | 1 |
| Five full masks, first nonterminal CF digit at $D$, and oriented $A$ | 1 |
| Same five masks and digit, with the common orientation free | 2 |

With $a_A=0$ the five-edge assignments are $(0,0,0,0)$ and
$(0,5,0,5)$. The marked prefix cone at $D$ allows $\{0,1\}$ in
this reference frame. Without an oriented $A$, each relative solution
can rotate its $D$ into that cone. The six-edge result survives all
independent re-markings of $H,S$. The verification also plants each
possible seed phase behind fixed references and checks the prediction.
The local identities were checked on both signs, cubic rotations,
three depths, and offsets of both residue orientations.
[Quartet construction](55_aligned-trace-product.md) · [Reproduce the checks](76_code/shared_tangent.py)

## Same public observations, opposite shell decisions

On this same curve choose two rational seeds
$S=[-2-5\omega]G$ and $S'=[1+6\omega]G$. Their coefficients differ
by $3+11\omega$. This vanishes on the chosen finite line
($\lambda=35\bmod97$), while it is nonzero modulo $t$.
Consequently the **signed public seed is identical**. All finite
quartet observations, the marked CF prefix, and even the signed public
child agree. But $\rho(S)=-\rho(S')$. The first seed's child survives
the competing exact shell at $-2G$, and the second seed's child is
in the next neighborhood there and excludes that shell. Exact number-field
addition checks each decision independently.

The experiment establishes a geometric split for registered lifts.
A public observation that selects the intended lift class, or a branch
promise that fixes its residue across all admissible lifts, is still
needed to route an unrestricted query. The quartet is a constructed
orientation test and gives no measured gain in uniform-target coverage.
