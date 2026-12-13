# What the reduced denominator records through a cubic fold

Take a signed point on a fixed lift $E_B:y^2=x^3+B$ over
$K=\mathbb Q(\omega)$, with nonzero integral $B$. Write $x=a/c$
in lowest terms in $\mathbb Z[\omega]$. Here $c$ is the denominator of
the **abscissa**. In weighted coordinates $x=A/C^2$ with coprime
$A,C$, it is $C^2$ up to a unit. Put $t=1-\omega$ and write
$v_\mathfrak q$ for the prime valuation normalized to take value one
on a uniformizer. All statements about finite abscissae assume the
indicated points are affine.

## A denominator valuation counts folds

If $v_\mathfrak q(c)>0$, the following identity holds for either
$\gamma=t$ or $\gamma=2$.

$$
v_\mathfrak q(c([\gamma]P))=v_\mathfrak q(c(P))+2v_\mathfrak q(\gamma).
$$

**Proof.** The homogeneous abscissa updates before cancellation are

$$
[t]:(a,c)\longmapsto (a^3+4Bc^3,\ t^2a^2c),\qquad
[2]:(a,c)\longmapsto (a^4-8Bac^3,\ 4c(a^3+Bc^3)).
$$

The first comes from the cubic map of [Note 59](59_cf-frobenius-residue-and-sextic-modes.md).
The second follows from the tangent slope $3x^2/(2y)$.
At a prime dividing $c$, the numerator of each update is a unit,
since $a$ is a unit there. In the second denominator the factor
$a^3+Bc^3$ is also a unit. Taking valuations proves the identity
after reduction to lowest terms. The pole persists under both maps.
The curve equation gives $2v_\mathfrak q(y)=3v_\mathfrak q(x)$ there,
so the local ordinate denominator grows by $3v_\mathfrak q(\gamma)$.

Suppose the starting abscissa has a pole at both $(t)$ and $(2)$.
The latter is prime in the Eisenstein ring. After $i$ cubic folds and
$j$ doublings in any order, the two abscissa denominator orders are

$$
(v_t(c_0)+2i,\quad v_2(c_0)+2j).
$$

This distinguishes the two counts on the rational lift. All words with
the same counts give the same endpoint because the endomorphisms commute.
For the pure cubic path there is also an integral starting case. If
$t\mid B$ and $a,c$ are both $t$-units, the first cubic numerator
is a unit and the denominator has order two. Hence $v_t(c_i)=2i$
starting at depth zero. Negation preserves these orders.

## Cancellation and the reconstruction horizon on the test model

For $B=3$ the common divisor in one cubic update, up to a unit, is

$$
\prod_{\substack{q\in\{2,t\}\\q\mid a}} q^2 .
$$

Indeed, a common prime cannot divide $c$. Away from $t$ it must
divide $a$, hence also $12$. At either $q=2,t$ one has $v_q(12)=2$.
If $q\mid a$, the two numerator terms have valuations at least three
and exactly two, while the denominator has valuation at least two.
If $q\nmid a$, the numerator is a unit. The resulting primitive
numerator is therefore a unit at both primes. **Every subsequent cubic
update is already primitive.**

Let $H_i=\log\max(N(a_i),N(c_i))$. On this fixed model,
$H_{i+1}=3H_i+O(1)$. To see both bounds, normalize the complex pair
to $\max(|a|,|c|)=1$. The maximum modulus of the two cubic forms is
bounded above and bounded away from zero on this compact set. They
have no common projective zero. Undo the scaling, square to get norms,
and account for the bounded gcd above. From $P_0=(1,2)$, the valuation
identity gives $N(c_i)\ge 3^{2i}$, hence $H_i\to\infty$. Once $H_i$
exceeds half the constant in $|H_{i+1}-3H_i|\le C$ by a positive
amount, iterating the two inequalities gives $H_i=\Theta(3^i)$.

For reduction at a split prime of norm $p$, bounds $N(a)\le U$,
$N(c)\le V$ give uniqueness of a bounded abscissa if $4UV<p$
and the denominators are invertible at that prime. Two fractions with
the same reduction have determinant divisible by the reduction prime,
and the determinant norm is at most $4UV$. Thus the *largest directly
certifiable depth using this sufficient bound* for this fixed seed is
$\log_3\log p+O(1)$ as $p$ grows. This holds for symmetric caps
and for optimally chosen asymmetric caps, since
$H_i\le\log(N(a_i)N(c_i))\le 2H_i$ on this path. On prime-order
base curves $n=\#E\asymp p$, so the same expression uses $n$.
Verifying the sign uses the ordinate of the public point and the
declared model. Identification with a **particular path** also needs
its height promise or a signed forward check against its seed.

## What a signed public point determines

Fix good split reduction away from $2,3$ on which $[t]$ permutes
the subgroup containing the reduction of $(1,2)$.
Let $T$ be the period of that signed point. Depths $i$ and $i+T$
give the **same signed public point on the same model from the same
seed**, yet their rational denominator orders differ by $2T$.
Thus no function of that public point alone returns the unrestricted
integer depth. A promised range shorter than the period removes this
particular ambiguity. It supplies neither a bounded rational
representative nor a procedure to select a seed.

The executable checks both update formulas on primitive fractions,
the exact cancellation law, and mixed words on a signed finite curve
using point addition for the independent abscissa check. Run
`python3 notes/73_code/denominator_orders.py` from the repository root.
[Verification code](73_code/denominator_orders.py)
