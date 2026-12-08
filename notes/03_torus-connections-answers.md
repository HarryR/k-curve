# Rank-4 cyclotomic torus — answers (verified)

Resolution of the five questions in [02_torus-connections.md](02_torus-connections.md). The
answer is arithmetic-geometric (the torus's "traffic" is to abelian surfaces), so unlike
the question it uses curves / abelian varieties. **Independently verified against
`draft/torus.py`** (numbers below); one correction to the source draft is flagged in Q3.

## The one fact everything hangs on

$$\mathbb Z[\zeta_{12}] = \mathbb Z[\omega]\otimes_{\mathbb Z}\mathbb Z[i],\qquad\text{two complex places},\qquad\text{unit rank }1$$

(tensor legitimate since $\operatorname{disc}\mathbb Q(\omega)=-3$, $\operatorname{disc}\mathbb Q(i)=-4$
are coprime). The tensor controls Q1/Q3/Q5; the unit rank ($0$ for $\mathbb Z[\omega]$, $1$ for
$\mathbb Z[\zeta_{12}]$) controls Q2/Q4 and is the whole difference between the two rings.

## Q1 — the $i$-component is the second factor of an abelian surface

$1-\pi\in\mathbb Z[\omega]$ acts diagonally on the tensor, so
$$\operatorname{Fix}(\pi)=\mathbb Z[\zeta_{12}]/(1-\pi)=\big(\mathbb Z[\omega]/(1-\pi)\big)\otimes_{\mathbb Z}\mathbb Z[i]=G\otimes_{\mathbb Z}\mathbb Z[i].$$
This is the **Serre tensor** $E\otimes_{\mathbb Z}\mathbb Z[i]$, realized by $A=E\times E$ over
$\mathbb F_p$ with $[i]:(P,Q)\mapsto(-Q,P)$ (order 4, defined over $\mathbb F_p$, commuting with
the diagonal Frobenius $\pi$). So $A(\mathbb F_p)=\operatorname{Fix}(\pi)$ and
$\operatorname{End}_{\mathbb F_p}(A)\supseteq M_2(\mathbb Z[\omega])$ contains
$\mathbb Z[\omega][J]\cong\mathbb Z[\zeta_{12}]$, $J=\big(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\big)$.
The $i$-component is **an isomorphic copy of $E$**, not redundant/conjugate/twist; the content
is the coupling — $[i]$ is the operator upgrading the CM from $\mathbb Z[\omega]$ to
$\mathbb Z[\zeta_{12}]$. Two commuting operators: $J=[i]$ (order 4, complex structure) and
$c:i\mapsto-i$ (Galois, order 2), dihedral $cJc=J^{-1}$; $\operatorname{Fix}(\pi)^c=G\oplus0$ is
the distinguished real copy, the $i$-part is the $(-1)$-eigenspace. The natural pairing is the
Weil pairing of the product polarization on $E\times E$ ($[i]$ an isometry).

## Q3 — the twelve $\mu_{12}$-twists split 6 + 6

$\mu_{12}=\mu_6\sqcup i\mu_6$:
- $u\pi$ ($u\in\mu_6$): stays in $\mathbb Z[\omega]$ — the **doubled sextic twists**, each
  $E_u\times E_u$, non-simple. *Verified:* $\#\operatorname{Fix}(u\pi)=\{9,16,49,81,144,169\}=\{3,4,7,9,12,13\}^2$ (the six sextic-twist orders, squared).
- $iu\pi$ ($u\in\mu_6$): generates the quartic field and is a Weil $p$-number (all four
  $|\cdot|=\sqrt p$, *verified* for $p=7$). By Honda–Tate it is the Frobenius of an
  $\mathbb F_p$-**simple abelian surface** with CM by $\mathbb Z[\zeta_{12}]$; since $(iu\pi)^2=-(u\pi)^2\in\mathbb Z[\omega]$ it is **geometrically split** over $\mathbb F_{p^2}$. *Verified:*
  the six orders are $\{37,52,61\}$ (conjugate pairs), all non-squares — genuinely 2-dimensional.

**Correction to the source draft.** It stated "$\#B=11$" for $p=7$. The characteristic
polynomial of $i\pi$ is $x^4+11x^2+49$ (note $a_1=a_3=0$, the geometric-split signature), so
$\#B=P(1)=1+11+49=\boxed{61}$. The "$11$" is the middle coefficient $a_2$, not the point count.

## Q4 — $1+\zeta_{12}$ is dynamics, not Frobenius

A unit, hence **not a Weil number**: abs values $\{1.93,0.52,0.52,1.93\}\ne\{\sqrt q\}$
(*verified*; min poly $x^4-4x^3+5x^2-2x+1$, norm 1). No abelian variety over any finite field
has it as Frobenius. On the characteristic-0 CM torus it is a holomorphic automorphism of
**infinite order** (not polarization-preserving: $N_{K/K^+}(1+\zeta_{12})=2+\sqrt3\ne1$,
*verified*; by Kronecker only $\mu_{12}$ preserves the polarization). The count
$\#\operatorname{Fix}(U^n)=N(1-U^n)$ is the Artin–Mazur zeta of a **hyperbolic toral
automorphism**, entropy $=\log M(U)=\log(2+\sqrt3)$ (*verified*: Mahler $=3.732$). Dichotomy:
$\pi$ (non-unit Weil) $\Rightarrow$ Frobenius / Honda–Tate surface; $1+\zeta_{12}$ (unit)
$\Rightarrow$ infinite-order automorphism / algebraic dynamics. $\mathbb Z[\omega]$ cannot
produce the latter — its unit group $\mu_6$ is finite (unit rank 0).

## Q2 — the rank-4 CF does not inherit the clean tree; the obstruction is Q4's unit

$\mathbb Q(\zeta_{12})$ is norm-Euclidean, so a nearest-integer algorithm exists, but the
$\mathbb Z[\omega]$ tree does not lift:
- $\mathbb Z[\omega]$: $\mu_6$ finite $\Rightarrow$ "slopes mod units" compact, Gauss map on a
  compact fundamental domain (hexagon sextant), hole $=\{0\}\cup\mu_6$ finite. That finiteness is
  what made the canonical tree and its proof work.
- $\mathbb Z[\zeta_{12}]$: Minkowski image in $\mathbb C^2$; $\mu_{12}$ acts as
  $(\zeta_{12},\zeta_{12}^5)$ — $30^\circ$ in one plane, $150^\circ$ in the other — twisting the
  two $A_2$ factors, carving out no sextant. Worse, the true norm-$\le1$ hole
  $\{0\}\cup\mathcal O^\times=\{0\}\cup\mu_{12}\varepsilon^{\mathbb Z}$ ($\varepsilon=1+\zeta_{12}$) is
  **infinite**, accumulating along the hyperbolic $\log|\cdot|$ direction.

A canonical CF must quotient the full unit group: fundamental domain $=$ (compact $\mu_{12}$
sector) $\times$ (half-open log-interval for $\varepsilon$); the right object is a Gauss map on a
Hilbert-modular-type quotient (or rank-4 Minkowski/LLL reduction), not a slope tree. So
$\mu_{12}\cup\{0\}$ is necessary but far from sufficient — the obstruction is exactly the
$1+\zeta_{12}$ dynamics of Q4. Unit rank $0\to1$ is the jump from imaginary-quadratic CF to
higher-rank Hurwitz/Hermite theory.

## Q5 — the arrows, and the one that crosses

For $\mathbb Z[\omega]\subset\mathbb Z[\zeta_{12}]$, $U\in\mathbb Z[\omega]$, beyond $\#\operatorname{Fix}=\#G^2$:
1. **Serre-tensor realization** $\operatorname{Fix}_4=G\otimes\mathbb Z[i]=A(\mathbb F_p)$,
   $A=E\times E$ — a functor, not a number.
2. **Trace–inclusion split** $\operatorname{Tr}_{\mathcal O_4/\mathcal O_2}:\operatorname{Fix}_4\twoheadrightarrow\operatorname{Fix}_2$ and $\operatorname{Fix}_2\hookrightarrow\operatorname{Fix}_4$ (the real half) — the norm tower promoted from a cardinality identity to actual $\mathbb Z[\omega]$-module maps.
3. **The two operators** $J=[i]$, $c$ (Galois) — endomorphisms of $\operatorname{Fix}_4$ whose eigenspaces are the two copies; $O(1)$ to apply.
4. **The twist torsor** (Q3): the $\mu_{12}$-action linking the fix groups of all twelve twists.
5. **The Weil pairing** — the unique nondegenerate bilinear arrow, $[i],c$ acting as
   (anti-)isometries. It is the honest answer to "more than counting" and it **crosses**: any
   nondegenerate $\mathbb Z[\zeta_{12}]$-bilinear form lands in $\mu_n\subset\bar{\mathbb F}_p^\times$
   — this is the Weil pairing and the MOV / Frey–Rück bridge, bilinear hence DL-preserving. No
   nondegenerate pairing out of the position side avoids $\mu_n$; that is the polarization, not a gap.

## Verification stamp

Checked in `draft/torus.py`: $1+\zeta$ min poly / norm / abs values / $N_{K/K^+}=2+\sqrt3$ /
entropy $\log(2+\sqrt3)$; $i\pi$ a Weil 7-number (all $|\cdot|=\sqrt7$), norm 49,
$(i\pi)^2=-\pi^2$, generates the quartic; old-twist orders $\{9,16,49,81,144,169\}$ and
new-twist orders $\{37,52,61\}$; char poly $x^4+11x^2+49$ giving $\#B=61$ (correcting the
source's "11"). CM-type imprimitivity of $\mathbb Q(\zeta_{12})$ (all four induced from
$\mathbb Q(i)$/$\mathbb Q(\omega)$) is a standard fact, not re-derived here.
