# Canonical Eisenstein CF — proof of existence, uniqueness and prefix-closure

**Status: PROVED.** Self-contained proof (below). It does **not** use the cusp-stabiliser
census or any literature. Verified computationally against `draft/eis_canon.py`: the §3
counterexample is canonical with the stated denominators and an open-edge tie at $k=3$,
growth $N(q_k)\ge3N(q_{k-1})$ holds, and `address` round-trips. Three statements in the
earlier handover are corrected in §6.

## 0. Conventions

$\mathcal O=\mathbb Z[\omega]$, $\mu_6=\mathcal O^\times$, $\tau=1-\omega$. Norms of elements of
$\mathcal O$ lie in $\{0,1,3,4,7,\dots\}$ (2, 5, 6 are not represented).

$\mathbb P^1(\mathcal O)$ = primitive vectors of $\mathcal O^2$ modulo $\mu_6$; $\infty=[(1,0)]$.
Two points are **adjacent** if representatives have $\det\in\mu_6$.

For a word $w=[a_0;a_1,\dots,a_n]$ put $V_{-2}=(0,1)$, $V_{-1}=(1,0)$,
$V_k=a_kV_{k-1}+V_{k-2}=(p_k,q_k)$, so $\mathrm{fold}(w[:k{+}1])$ has columns $(V_k,V_{k-1})$,
$\det(V_k,V_{k-1})=(-1)^{k+1}$, $q_0=1$, and $c_k=[V_k]$. These vectors are honest elements of
$\mathcal O^2$ determined by the word (no unit ambiguity), and are the same for every prefix.

**The domain $H$.** Let $\mathrm{Hex}=\{z:\operatorname{Re}(z\bar u)\le\tfrac12\ \forall u\in\mu_6\}$
(closed Voronoi cell; inradius $\tfrac12$, circumradius $1/\sqrt3$). Its boundary consists of

- open half-edges: $z=\zeta(\tfrac12+it)$, $\zeta\in\mu_6$, $0<|t|<\tfrac1{2\sqrt3}$;
  call it *positive* if $t>0$;
- six midpoints $\zeta/2$; six vertices $\zeta/\tau$.

Define
$$H_0=\operatorname{int}\mathrm{Hex}\ \cup\ \{\text{positive open half-edges}\},\qquad
B=\{\tfrac12,\tfrac\omega2,\tfrac{\omega^2}2,\tfrac1\tau,-\tfrac1\tau\},\qquad H=H_0\cup B.$$

**Definition.** $w$ is **canonical** if for every $1\le k\le n$: $q_k\ne0$ and
$\rho_k:=q_{k-1}/q_k\in H$. (The empty word and all one-letter words are canonical.)

## 1. Three lemmas

**Lemma 1 (words = walks).** $w\mapsto(c_0,\dots,c_n)$ is a bijection from words of length
$n+1$ onto sequences in $\mathbb P^1(\mathcal O)$ with $c_k$ adjacent to $c_{k-1}$
($c_{-1}=\infty$).

*Proof.* Given $V_{k-1},V_{k-2}$ with unit determinant, they form a basis of $\mathcal O^2$.
A primitive $W=\alpha V_{k-2}+\beta V_{k-1}$ has $\det(W,V_{k-1})=\alpha\det(V_{k-2},V_{k-1})$,
so $[W]$ is adjacent to $c_{k-1}$ iff $\alpha\in\mu_6$ iff $[W]=[V_{k-2}+aV_{k-1}]$ with
$a=\alpha^{-1}\beta$. If $V_{k-2}+aV_{k-1}=u(V_{k-2}+a'V_{k-1})$ then $u=1$, $a=a'$ by
independence. So the neighbours of $c_{k-1}$ are parametrised bijectively by the digit
$a_k\in\mathcal O$; induct on $k$. ∎

**Lemma 2 ($H$ is an exact translation domain; $H_0$ is rotation-invariant).**

1. Every class of $\mathbb C/\mathcal O$ meets $H$ in exactly one point.
2. $\theta H_0=H_0$ for all $\theta\in\mu_6$.
3. For $r_1\ne r_2$ and $q\neq0$ with $r_1/q,\ r_2/q$ the two points of a class on open
   half-edges: $r_1/q\in H_0\iff\operatorname{Im}(\bar r_1r_2)>0$, and this sign is unchanged
   under $(r_1,r_2,q)\mapsto(\alpha r_1,\alpha r_2,\beta q)$, $\alpha,\beta\in\mu_6$.

*Proof.* (1) $\mathrm{Hex}$ tiles under $\mathcal O$, interior points are alone in their class,
so only $\partial\mathrm{Hex}$ matters. *Half-edges:* the class of $e=\zeta(\tfrac12+it)$,
$t\ne0$, meets $\mathrm{Hex}$ in exactly $e$ and $e-\zeta=(-\zeta)(\tfrac12-it)$; exactly one
has positive parameter. *Midpoints:* classes are $\{\zeta/2,-\zeta/2\}$; $B$ contains
$\zeta/2$ for $\zeta\in\mu_3$, one from each. *Vertices:* the class of a vertex $v$ meets
$\mathrm{Hex}$ in $\{v,\omega v,\omega^2v\}$ (differences $v(1-\omega^{\pm1})\in\mathcal O$ since
$v\tau\in\mu_6$, while $2v\notin\mathcal O$); so there are two classes, exchanged by $-1$, and
$B$ contains $\pm1/\tau$, one from each.
(2) Rotation by $\theta$ sends $\zeta(\tfrac12+it)$ to $(\theta\zeta)(\tfrac12+it)$: $t$ is preserved.
(3) With $e=r_1/q=\zeta(\tfrac12+it)$ and $r_2/q=e-\zeta$:
$\operatorname{Im}(\bar r_1r_2)=N(q)\operatorname{Im}(\bar e(e-\zeta))=N(q)\operatorname{Im}(e\bar\zeta)=N(q)\,t$.
Invariance: $\overline{\alpha r_1}\,\alpha r_2=\bar r_1r_2$, and $q$ enters only through $N(q)$. ∎

**Lemma 3 (growth; where the special boundary lives).** Let $w$ be canonical. Then

1. $N(q_k)\ge3N(q_{k-1})$ for $k\ge1$; hence $N(q_k)\ge3^k$, and $N(q_k)=1\iff k=0$.
2. $\rho_k$ is a midpoint or a vertex of $\mathrm{Hex}$ $\iff$ $N(q_k)\in\{3,4\}$ $\iff$
   ($k=1$ and $N(a_1)\in\{3,4\}$). In particular for $k\ge2$, $\rho_k\in H_0$.
3. $\rho_1=1/a_1$, and $\rho_1\in H\iff a_1\in A_1:=\{N(a)\ge7\}\cup\{2,2\omega,2\omega^2,\tau,-\tau\}$.

*Proof.* (1) $H\subset\mathrm{Hex}\subset\{|z|\le1/\sqrt3\}$.
(2) $\gcd(q_{k-1},q_k)=1$ because $\det(V_k,V_{k-1})=\pm1$. If $\rho_k=\zeta/2$ then
$2q_{k-1}=\zeta q_k$ with coprime entries, so $q_{k-1}\in\mu_6$, $q_k\in2\mu_6$; likewise
$\rho_k=\zeta/\tau$ gives $q_{k-1}\in\mu_6$, $q_k\in\tau\mu_6$. By (1), $q_{k-1}\in\mu_6$ forces
$k=1$. Conversely if $N(q_k)\in\{3,4\}$ then $N(q_{k-1})\le4/3$, so $q_{k-1}$ is a unit, $k=1$,
$q_1=a_1$, $\rho_1=1/a_1$ has modulus $1/\sqrt3$ or $1/2$; a point of $\mathrm{Hex}$ of modulus
$1/\sqrt3$ is a vertex, and $1/(2u)$ is a midpoint.
(3) $q_1=a_1$. $N(a_1)\ge7\Rightarrow|\rho_1|<\tfrac12$, interior. $N(a_1)\in\{3,4\}$: $\rho_1$
is a vertex/midpoint, in $H$ iff in $B$, i.e. $a_1\in\{2,2\omega^2,2\omega\}\cup\{\pm\tau\}$.
$N(a_1)\le1$: $a_1=0$ is excluded ($q_1\neq0$) and units give $|\rho_1|=1$. ∎

## 2. Theorem

> **Theorem.** Every $c\in\mathbb P^1(\mathcal O)$ is the endpoint of exactly one canonical
> word $\mathrm{addr}(c)$. If $\mathrm{addr}(c)=[a_0;\dots,a_n]$ then
> $\mathrm{addr}(c_j)=[a_0;\dots,a_j]$ for every $j\le n$.

*Proof.* A nonempty canonical word has $q_n\ne0$ (for $n=0$, $q_0=1$), so $\infty$ is the
endpoint of the empty word only. Let $c=[(p,q)]$, $q\ne0$; induct on $N(q)$, proving existence
(E) and uniqueness (U) together. Note $N(q_n)=N(q)$ for any word ending at $c$.

**Case $N(q)=1$.** (E) $[p/q]$. (U) By Lemma 3.1 a canonical word ending at $c$ has $n=0$,
and $V_0=(a_0,1)$ forces $a_0=p/q$.

**Case $N(q)\in\{3,4\}$.** Let $z=p/q\in\mathbb C$. (U) A canonical word ending at $c$ has
$n=1$ (Lemma 3.2), so $z=a_0+1/a_1$ with $1/a_1\in B$ (Lemma 3.3). $B$ has at most one point
per class of $\mathbb C/\mathcal O$ (Lemma 2.1), so $1/a_1$, hence $a_1$ and $a_0$, are
determined by $z$. (E) $z\in q^{-1}\mathcal O\setminus\mathcal O$. If $q\in2\mu_6$, $z$ lies in
one of the three nonzero classes of $\tfrac12\mathcal O/\mathcal O$, represented by
$\tfrac12,\tfrac\omega2,\tfrac{\omega^2}2$; if $q\in\tau\mu_6$, in one of the two nonzero classes
of $\tau^{-1}\mathcal O/\mathcal O\cong\mathbb F_3$, represented by $\pm1/\tau$. So $z=a_0+b$ with
$b\in B$, and $[a_0;1/b]$ is canonical with value $z$.

**Case $N(q)\ge7$.** Fix a representative $v=(p,q)$ and a neighbour vector $w_0$ with
$\det(w_0,v)\in\mu_6$. The neighbours of $c$ are the points $[w_0+sv]$, $s\in\mathcal O$,
pairwise distinct (Lemma 1's argument), with denominator ratios
$$x_s=\frac{q(w_0)+sq}{q}=x_0+s .$$
Changing representatives ($v\to\beta v$, $w\to\alpha w$) multiplies the ratio by a unit. So the
set $\mu_6x_s\subset\mathbb C$ depends only on the pair of points $(c,[w_0+sv])$.

*No $x_s$ is a midpoint or vertex:* $x_s$ is a fraction in lowest terms with denominator $q$
(as $\det(w_0+sv,v)$ is a unit), and midpoints/vertices have reduced denominator in
$2\mu_6\cup\tau\mu_6$, contradicting $N(q)\ge7$.

Hence by Lemma 2.1 there is exactly one $s^\ast$ with $x_{s^\ast}\in H$, and $x_{s^\ast}\in H_0$.
By Lemma 2.2, $\mu_6x_{s^\ast}\subset H_0$, while for $s\ne s^\ast$,
$\mu_6x_s\cap H=\emptyset$ (if $\theta x_s\in H$, it is in $H_0$, so $x_s\in H_0$, so
$s=s^\ast$). Thus:

> $(\ast)$ $c$ has exactly one neighbour $c'$, call it $\pi(c)$, such that the denominator ratio
> $q(c')/q(c)$, computed with **any** representatives, lies in $H$.

$q(\pi(c))\neq0$ (else $x_{s^\ast}=0$ would have reduced denominator 1) and
$N(q(\pi(c)))\le N(q)/3<N(q)$.

(E) By induction $\pi(c)$ has a canonical word $w'$; by Lemma 1 there is a digit $a$ with
$w'+[a]$ ending at $c$. Its last ratio $\rho_n=q_{n-1}/q_n$ is a denominator ratio of
$(\pi(c),c)$, so $\rho_n\in H$ by $(\ast)$; the earlier conditions are those of $w'$.

(U) Let $w$ be canonical ending at $c$, $n\ge1$ by Lemma 3.1. Then $c_{n-1}$ is a neighbour of
$c$ with $\rho_n\in H$, so $c_{n-1}=\pi(c)$ by $(\ast)$. The prefix $w[:n]$ is canonical (its
conditions are a subset of $w$'s, with the same $q_k$) and ends at $\pi(c)$, so by induction
$w[:n]=\mathrm{addr}(\pi(c))$. The last digit is then determined by Lemma 1.

**Prefix-closure.** $w[:j{+}1]$ is canonical (sub-conjunction) and ends at $c_j$; apply (U). ∎

*Remark (role of $\mu_6$-invariance).* The definition of "canonical" needs no invariance:
$\rho_k$ is a number once the word is given. Invariance is what makes $(\ast)$ true, i.e. what
makes "parent" a function of the **point** rather than of the path that reached it. $H$ itself is
not $\mu_6$-invariant (it cannot be: $B$); the proof works because the non-invariant part $B$ is
only ever tested at $k=1$, where $\rho_1=c_1-c_0$ is an honest number.

## 3. The tie lemmas as stated in the handover

- **(T0), corrected.** For $k\ge2$, $\rho_k$ is never a midpoint or vertex (Lemma 3.2). It **can**
  lie on an open half-edge: $[1{+}\omega;\,-1{+}\omega,\,-1{-}2\omega,\,2{+}\omega]$ is canonical with
  $q_2=4+3\omega$, $q_3=4+8\omega$, $N(q_2)=13=N(q_2+\omega q_3)$ (and $13/48\in(\tfrac14,\tfrac13)$).
- **(T1).** Lemma 2.3 (well-defined, $\mu_6$-invariant, selects exactly one of the two).
- **(T2).** Case $N(q)\in\{3,4\}$ of the theorem.

## 4. The algorithm is the theorem's recursion (E, constructive)

`address` computes $\pi$ iteratively: with $(X,Y)$ = (current vector, a neighbour), one Euclid
step $X=bY+R$ chooses $R$ so that $q(R)/q(Y)\in H$ — a unique nearest candidate is interior;
two tied candidates on half-edges are split by $\operatorname{Im}(\bar r_1r_2)>0$ (Lemma 2.3),
legitimately although $X,Y$ carry unknown unit factors; midpoint/vertex ties occur only when
$N(q(Y))\in\{3,4\}$ and are resolved by testing $a_1\in A_1$ on the finished word (Lemma 3.3).
Termination: $N(q(R))\le N(q(Y))/3$. The chain $X=bY+R$ reproduces
$V_k=b_kV_{k-1}+V_{k-2}$ up to the alternating unit twist $a_k=b_k\mu^{\pm1}$ fixed by
$V_{-1}=(1,0)$, $q_0=1$.

## 5. Corollaries

**Digit set.** For $k\ge2$, $a_k=1/\rho_k-\rho_{k-1}$, so $|a_k|\ge\sqrt3-1/\sqrt3=2/\sqrt3$,
$N(a_k)\ge4/3$, hence $N(a_k)\ge3$. For $k=1$, Lemma 3.3. Necessary, not sufficient.

**Depth.** $N(q)\ge3^n$: word length $n+1\le\log_3N(q)+1$.

**Local admissibility (`child_ok`).** Let $w$ be canonical of length $n+1\ge2$, $x=a+\rho_n$.
Then $w+[a]$ is canonical iff $x\ne0$ and $1/x\in H_0$ (Lemma 3.2 for $k=n+1\ge2$). Since
$\operatorname{Re}(\bar u/x)\le\tfrac12\iff|x-u|\ge1$:
$$1/x\in\mathrm{Hex}\iff x\notin\textstyle\bigcup_{u\in\mu_6}D(u,1)\quad(\text{open discs}).$$

- $N(a)\ge7$: $N(a-u)\ge3$ for all units (else $a\in\mu_6\cup(\mu_6+\mu_6)$, norms $\le4$), so
  $|x-u|\ge\sqrt3-1/\sqrt3>1$: interior, always admissible.
- $N(a)\le1$: never ($a=0$: $|1/x|\ge\sqrt3$; $a=u$: $|x-u|=|\rho_n|<1$).
- $N(a)\in\{3,4\}$: test $q_n/(aq_n+q_{n-1})\in H_0$, i.e. $N(q_n)\le N(q_n-u\,q_{n+1})$ for all
  $u$, with equality allowed only if $\operatorname{Im}(\overline{q_n}(q_n-uq_{n+1}))>0$. This is
  exactly the code's test.

For length 1 the test is $a\in A_1$; for length 0 every $a_0$ is allowed. So the tree generated
top-down by `child_ok` is exactly the set of canonical words, and by the theorem it hits every
point once.

## 6. Corrections to the earlier handover

1. **$H$ is a fundamental domain for $\mathcal O$ (translations), not for
   $\mu_6\ltimes\mathcal O$.** A sextant is the wrong object: $\rho_k$ is not reduced modulo
   rotation. What is needed is that the tie rule be rotation-*invariant* ($\theta H_0=H_0$), so
   the parent is a function of the point. See the Remark in §2.
2. **(T0) is false as written** (open-edge ties do occur for $k\ge2$); only midpoints and vertices
   are confined to $k=1$. Also the covering bound is attained only at vertices; midpoints have
   $N(q_{k-1})=N(q_k)/4$.
3. **(U) does not need the cusp-stabiliser census.** The proof above never compares two folds;
   it shows the parent point is forced. The census claim $t\in\{0\}\cup\mu_6\cup\tau\mu_6$ is
   neither used nor proved here.

Not addressed: the sofic/automaton description of the $\rho$-regions, and the literature
attributions (Schmidt, Nakada–Natsui), unchecked.
