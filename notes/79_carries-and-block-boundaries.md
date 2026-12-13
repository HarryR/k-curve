# The boundary of a balanced cubic digit block

For a branch template $B$, [Note 78](78_which-object-to-frame.md)
asks which symmetries preserve it exactly. A separate quantity measures
how far a specific move is from a symmetry. For a translation by $h$ put
$b_h(B)=|\{x\in B:x+h\notin B\}|$. These exits and the corresponding
entrances are the two parts of the symmetric difference. The carry at
the end of a digit block identifies which descendants cross its boundary.

Work first in $R=\mathbb Z[\omega]$ with $t=1-\omega$ and
$$
 D_k=\left\{\sum_{j=0}^{k-1}d_jt^j:d_j\in\{-1,0,1\}\right\},
 \qquad M=|D_k|=3^k .
$$
The balanced digits represent the three residues modulo $t$; successive
division proves uniqueness modulo $t^k$. The operation acts on the whole
branch, so testing the identities requires no unknown scalar.

## Aligned translation

To add one, start with $c=1$. At each digit choose the unique
$e\in\{-1,0,1\}$ with $e\equiv c+d\bmod t$ and pass
$c'=(c+d-e)/t$. After $k$ digits the identity is
$x+1=x'+t^k c_k$ with $x'\in D_k$. Thus $x+1$ exits exactly when
$c_k\ne0$. Zero is absorbing. Negation exchanges digit $d$ with $-d$,
so pair each nonzero carry with its negative. Direct division gives
the entire reachable table. Entries count digit choices.

| Current type | Zero | $\pm1$ | $\pm(2+\omega)$ | $\pm(1+\omega)$ |
|---|---:|---:|---:|---:|
| $\pm1$ | 2 | 0 | 1 | 0 |
| $\pm(2+\omega)$ | 0 | 0 | 0 | 3 |
| $\pm(1+\omega)$ | 0 | 1 | 0 | 2 |

The nonzero submatrix has characteristic polynomial $X^3-2X^2-3$.
It is irreducible with a self-loop, so its positive leading root
$\lambda\simeq2.485584$ governs the number $E_k=b_1(D_k)$ of
surviving words. Equivalently $E_0=1,E_1=1,E_2=3$ and
$E_{k+3}=2E_{k+2}+3E_k$. Therefore
$$
 b_1(D_k)=\Theta(M^{\log_3\lambda}),\qquad \log_3\lambda\simeq0.828780 .
$$
Its fraction of the block is $\Theta(M^{-0.171220})$. The count takes
$O(k)$ constant-width updates in integer arithmetic. Enumerating the
exiting digit paths may stop exploring a path as soon as its carry
vanishes; the nonzero path prefixes over all levels number $O(E_k)$.
Materializing every output as a length-$k$ word incurs its writing cost.

## Which seed tails can absorb a carry?

For a finite set of seed coefficients $S$, the full family is
$F_k=D_k+t^kS$. Let $m_k(c)$ count the digit words with terminal
**signed** carry $c$. Then
$$
 b_1(F_k)=\sum_{c\ne0}m_k(c)\,|\{s\in S:s+c\notin S\}|.
$$
Indeed, translating a word with tail $s$ gives the normalized output
word with tail $s+c$. The output word is unique modulo $t^k$,
so these counts have no double counting. The seven signed carry
states separate the digit calculation from the geometry of the
sampled tails. This statement is on the coefficient lattice; a
finite reduction can merge distinct outputs.

## Two controls and the routing limitation

* **Cubic rotation.** For $x\mapsto\omega x$ use $c_0=0$ and replace
  $c+d$ by $c+\omega d$ in the update. The states $0,\mu_6$ are
  closed. For each of these seven states exactly one of the three
  input digits gives zero outgoing carry, verified by substitution
  in the finite table. The last digit thus gives
  $|\omega D_k\setminus D_k|=2M/3$ for every $k\ge1$.
* **Actual low-digit siblings.** Their sets are $tD_k$ and $1+tD_k$.
  They occupy distinct residues modulo $t$, hence every point exits
  under translation by one on the lift. Translation of $tD_k$ by
  $t$ has exactly $E_k$ exits. The direction and scale of the
  translation relative to the digit block are essential.
* **Finite projection.** On the toy prime-order lines, send
  $x\mapsto[x]G$. Each public aligned exit needs at least one lifted
  exit, so the lifted count is an upper bound. It is exact when
  reduction is injective on $D_k\cup(1+D_k)$. At order 1093 and depth
  four the public block had 21 aligned exits per 81 points, and all
  81 points exited the low-digit sibling. At depth five the latter
  ratio became $231/243$ under reduction.

For two translated public sets of equal size $M'$ with $b$ exits,
the union contains $M'+b$ points, and exactly $2b$ belong to only
one branch. Thus a cheaply listed boundary of size $o(M')$ can
update an already represented neighboring block, while at most
$2b/(M'+b)$ of covered targets have a unique choice between those
two blocks. The experiment supplies a dimension of branch *change*.
A fresh public point does not supply its digit path, and these counts
give no cheap first membership test.

The [exhaustive check](79_code/block_boundary.py) compares carry counts
with explicit lattice sets through depth eight, includes three tail
families, and constructs public branches independently by curve
translations and the cubic endomorphism.
