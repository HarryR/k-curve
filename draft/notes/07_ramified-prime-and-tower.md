# The ramified prime 3: residue orders, the valuation, and the tower bridge

> **Mechanism implemented and verified; one core left open (parent-side).** Supports
> `torus.py` (`unit_residue_orders`, `fix_order_valuation`). Continues
> [06_torus-subfield-decomposition.md](06_torus-subfield-decomposition.md); the open core is
> HYPEROPS.md open question 4 (`sbt-cycles`).

The live thread was the one piece that is *not* classical: the `p`-adic tower limit versus
Frobenius, at the ramified prime `3`. Pulling it gives a clean local picture and a concrete
bridge, and isolates exactly what stays open.

## The prime-by-prime mechanism of `fix_order`

$\mathrm{fix\_order}(n)=N_{K/\mathbb Q}(1-U^n)$, $K=\mathbb Q(\zeta_{12})$, $U$ the unit. For a
rational prime $p$,
$$p\mid \mathrm{fix\_order}(n)\iff U^n\equiv 1\ \text{in some residue field }\mathcal O/\mathfrak p,\ \mathfrak p\mid p\iff \operatorname{ord}_{\mathfrak p}(U)\mid n\ \text{for some }\mathfrak p.$$
The orders come from factoring $\Phi_{12}\bmod p$ (`unit_residue_orders`). Examples for $U=1+\zeta$:

| $p$ | factor type of $\Phi_{12}\bmod p$ | residue orders of $U$ | divisibility rule |
|---|---|---|---|
| $3$ | one deg-2 factor, **mult 2** (ramified) | $(8)$ | $3\mid\mathrm{fix\_order}(n)\iff 8\mid n$ |
| $2$ | one deg-2 factor, mult 2 (ramified) | $(3)$ | $2\mid\cdot\iff 3\mid n$ |
| $13$ | four linear (split, $13\equiv1$) | $(2,3,4,12)$ | $\iff\gcd(n,6)>1$ |
| $5,7,11$ | two / one deg-2 (inert-ish) | $(8,24),(48),(120)$ | $\iff 8\mid n$, etc. |

So the general story is classical: the orders are an "embedding-degree-like" datum, and
divisibility is lifting-the-exponent in those orders.

## The ramified prime `3` is the anomaly

$(3)=\tau^2$ with $\tau=1-\omega=\sqrt{-3}$ (the different generator, the smallest CF digit, the
hole boundary). The residue field is $\mathbb F_9$ and **$U=1+\zeta$ is a primitive root**
($\operatorname{ord}=8=|\mathbb F_9^\times|$). The valuation carries the ramification ($e=2$):
$$v_3(\mathrm{fix\_order}(n))=\begin{cases}0 & 8\nmid n\\ 2+4\,v_3(n/8) & 8\mid n,\end{cases}$$
a **doubled** lifting-the-exponent (`fix_order_valuation`; verified $n\le48$). The "anomaly" at
$n=24,48,72$ is this $e=2$ correction — the k-curves shadow of the fact that the clean
`Galois = Frobenius` law ($p\nmid12$) has no honest form at the ramified `3`.

## The bridge to the tower

`fix_order(j)` is exactly the set of **Schröder-linearisation denominators** of the tetration
germ (HYPEROPS §10.8): our factorisations of `fix_order(2..11)` match that table on the nose.
Hence the ramified prime `3` enters the tetration germ's linearisation **precisely when
$8\mid j$** — i.e. exactly when $U^j\equiv1$ in $\mathbb F_9$. The appearance of the special
prime in the tower's linearisation is *governed by the torus unit's residue-field order*. That
is a concrete tower$\leftrightarrow$torus link, confirmed against the parent's own data.

## What stays open (the core)

The link runs through the **denominators of the linearisation** (the Schröder/Koenigs
coordinate), not through the tower **limit** $2\uparrow\uparrow\infty\in\mathbb Z_3$ itself — the
fixed point of $\exp_2$. The $\exp_2$ dynamics (tetration) and the $U$-unit dynamics
(multiplicative) remain different `3`-adic systems, and `3` is ramified, so there is no honest
Frobenius to identify the limit against. So HYPEROPS open-Q4 is *advanced* (we now know the
`fix_order` side governs the ramified-prime denominators via $U$'s $\mathbb F_9$ order) but its
core — the limit versus Frobenius at the ramified prime — is untouched, and lives in the
tetration/parent territory.

## Implemented here

`torus.py`: `Torus.unit_residue_orders(p)` (the orders, surfacing the mechanism) and
`Torus.fix_order_valuation(p, n)` (exact $v_p$, with the ramified-3 formula documented). Both
are general in the torus's unit `U`. Demo checks: `unit_residue_orders(3)==(8,)`,
`(13)==(2,3,4,12)`, the divisibility rule across $p\in\{2,3,5,7,13\}$, and the $v_3$ formula.

## Provenance

HYPEROPS.md §4 (Galois = Frobenius, breaking at 3), §5 (the $\mathbb Z_3$ tower limit), §10.7–10.8
(the Pell/denominator norms). The residue-order mechanism and the exact ramified valuation
formula are the part worked out here and feedable up.
