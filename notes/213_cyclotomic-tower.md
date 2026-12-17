# A cyclotomic tower from an abscissa

[Split checks](213_code/tower.py) · [Norm-one checks](213_code/plus.py) ·
[Factor tables](210_named-pairs.md) · [Half-generator templates](211_half-generator-search.md) ·
[Motion test](212_cyclotomic-filter.md)

Start with the public mark $G$, its unique half $H$ and $x=x(H)$.
The question here is whether the abscissa has a distinctive order
profile. Use the common high bits from note 211 only to choose nearby
controls. They do not encode a field operation.

## First choose a reading, then choose the tower

One candidate is $v=\Phi_9(x)=x^6+x^3+1$ in the coordinate field
$\mathbb F_p$. Its dependence on $x^3$ makes it constant on a sixfold
CM orbit. It can also merge distinct orbits. A zero is a separate
flag outside the multiplicative group. Testing whether $v$ is a
seventh power is different from asking whether $x$ has order nine.

For any nonzero reading $v$ in a cyclic group of order $N$, use each
exact prime power $\ell^e\parallel N$ to form one branch

$$
w_0=1,\qquad w_i=v^{N/\ell^i},\qquad
w_i^\ell=w_{i-1},\qquad 1\le i\le e.
$$

At level $i$ the order is a divisor of $\ell^i$. The exact layer
is the unique $j\in[0,i]$ satisfying $\Phi_{\ell^j}(w_i)=0$.
For $j=0$ test $w_i=1$. Otherwise test
$w_i^{\ell^j}=1$ and $w_i^{\ell^{j-1}}\ne1$.
No large polynomial expansion or logarithm is needed. For example,
in the field of 97 the reading $5^4$ gives orders $1,1,2,4,8$ on
the five binary levels of 96.

The top order on each branch gives the corresponding prime power in
$\operatorname{ord}(v)$. Their product gives that order. Write
$I_N(v)=N/\operatorname{ord}(v)$ for the subgroup index. The first
$\min(e,v_\ell(I_N(v)))$ levels are trivial. Storing just the orders
loses the phase. Retaining every top **value** instead reconstructs
$v$: for $m=\ell^e$ raise its top value to $(N/m)^{-1}\bmod m$ and
multiply these corrected values over all prime powers. The total
exponent is one modulo every $m$, hence one modulo $N$.

## Which factors are shared?

Across the four named models the gcds of the four sets of orders are

| Local order | Gcd across the four names | Input |
|---|---:|---|
| $p-1$ | 42 | Outer field reading |
| $p+1$ | 2 | Outer norm-one reading |
| $q-1$ | 6 | Companion field reading |
| $q+1$ | 2 | Companion norm-one reading |

Thus a common first comparison on the outer split side is at 2, 3
and 7. For the seventh-power filter test $v^{(p-1)/7}=1$. The
complementary nontrivial readings are roots of $\Phi_7$. Each of
these four $p-1$ has exactly one factor of seven. Exact index seven
also requires full order at every other prime power.

## Apply it to the signed halves

All entries in the first three numeric columns are indices in the
outer split group. For the last two columns hold every bit above the
low byte of $x(H)$ fixed. Try all 256 bytes, keep field elements
admitting an affine point, and apply the same tests to $\Phi_9(x)$.

| Model | $x(H)$ | $\Phi_9(x(H))$ | $\Phi_9(x(G))$ | Seventh powers / valid | Exact index 7 / valid |
|---|---:|---:|---:|---:|---:|
| secp160k1 | 1 | 7 | 6 | 22/136 | 6/136 |
| secp192k1 | 6 | 1 | 2 | 21/126 | 7/126 |
| secp224k1 | 12 | 2 | 1 | 16/119 | 6/119 |
| secp256k1 | 2 | 7 | 7 | 23/119 | 6/119 |

On both models with $b=7$ the half gives exact index seven. The
surviving bytes in hex are

- secp160k1 — 14, **62**, 9b, a2, bb, e8
- secp256k1 — 0d, 0e, **63**, 7d, a5, b3

For secp256k1 this agrees with [note 131](131_ninth-cyclotomic.md):
raising an element of order $(p-1)/7$ to the sixth power gives
order $(p-1)/42$. The same index survives doubling on secp256k1
but changes on secp160k1. The two other named halves fail even the
first seventh-power test. This is an exploratory comparison selected
after inspecting the data. It neither determines a unique last byte
nor establishes a historical selection algorithm.

## The plus side needs a chart

One reproducible choice on these models uses $j^2=b$. The coefficient
$b$ is nonsquare since otherwise the curve would have a point of
order three at $x=0$. For the same reading $v$ use

$$
u=\frac{1+vj}{1-vj},\qquad u^p=u^{-1}.
$$

The previous tower now applies with $N=p+1$. Changing the sign of
$j$ inverts $u$ and preserves all orders. Changing the chart can
change them. For the companion repeat over $\mathbb F_q$ using its
own abscissa and model coefficient. The control $B$ below is the
toolkit companion mark from note 210, not an inferred point above $H$.

| Model | Outer plus index at H | Outer plus index at G | Companion plus index at B |
|---|---:|---:|---:|
| secp160k1 | 2 | 1 | 2 |
| secp192k1 | 1 | 4 | 2 |
| secp224k1 | 1 | 2 | 10 |
| secp256k1 | 2 | 16 | 26 |

Intersecting both tests on the two $b=7$ models gives the index pair
$(7,2)$. Of the six split survivors per curve, the plus test leaves
**62**, bb on secp160k1 and 0e, **63**, a5 on secp256k1 (hex).
The bold entries are the observed low bytes. This second filter still
allows alternatives and depends on the specified chart.

See [the last-byte comparison](214_cyclotomic-search-space.md) for how these filters affect a scan starting at 0x62.

## What would make it a cover?

Each transition down a branch is a homomorphism for multiplication
of the **readings**. That alone gives no update law for curve
addition or doubling. To claim a smaller dynamical cover we must
also show equal retained readings have equal successors under the
specified point motion. Note 212 gives a counterexample for raw
$\Phi_9$ on the full toy cover. Neither the local order profiles nor
the common factors imply that the two curves supply each other's
readings.

Run `python3 -Werror -m notes.213_code.tower` and
`python3 -Werror -m notes.213_code.plus` from the repository root.
