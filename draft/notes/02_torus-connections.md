# Rank-4 cyclotomic torus — connection question (handover)

> **Answered** — verified resolution in
> [03_torus-connections-answers.md](03_torus-connections-answers.md). (The question below is kept
> as posed.)

A self-contained question for an outside reader: **how can the rank-4 cyclotomic torus
be connected into more than a counting map?**

## Setup

$T = (\mathbb Z[\zeta_{12}] \otimes \mathbb R)/\mathbb Z[\zeta_{12}]$, with an automorphism
$U \in \mathbb Z[\zeta_{12}]^\times$. The fixed points of $U^n$ form a finite abelian group
$$\mathrm{Fix}(U^n) = \mathbb Z[\zeta_{12}]/(1-U^n),\qquad \#\mathrm{Fix}(U^n)=N(1-U^n).$$
Two natural choices of $U$:

- **(a)** $U = 1+\zeta_{12}$, a fundamental unit ($N_{\mathbb Q(\zeta_{12})/\mathbb Q}(U)=1$),
  intrinsic to the ring;
- **(b)** $U = \pi$, a prime element of the quadratic subring $\mathbb Z[\omega]\subset\mathbb Z[\zeta_{12}]$
  ($\omega=\zeta_{12}^4$), with $N(\pi)=p$ a rational prime $\equiv1\bmod3$ (so $p$ splits in
  $\mathbb Z[\omega]$).

## The splitting that motivates the question

For case (b), since $\mathbb Z[\zeta_{12}] = \mathbb Z[\omega]\oplus\mathbb Z[\omega]\,i$ and
$1-\pi\in\mathbb Z[\omega]$, the quotient splits:
$$\mathrm{Fix}(\pi)\ \cong\ \big(\mathbb Z[\omega]/(1-\pi)\big)\cdot 1\ \oplus\ \big(\mathbb Z[\omega]/(1-\pi)\big)\cdot i\ =\ G\oplus G,$$
where $G=\mathbb Z[\omega]/(1-\pi)$ is the rank-2 fixed group — a cyclic $\mathbb Z[\omega]$-module
of order $N(1-\pi)$. So the rank-4 fixed group is **two copies** of the rank-2 one; a fixed
point is a pair $(e_0,e_1)$ with $e_0,e_1\in G$, and the $i$-component-zero half is a
distinguished copy of $G$. (Verified: $\#\mathrm{Fix}(\pi)=\#G^2$ and the structure is $G$ doubled.)

At present the object yields only orders and group structures; its single external tie is the
subring inclusion $\mathbb Z[\omega]\subset\mathbb Z[\zeta_{12}]$ giving $\mathrm{Fix}(\pi)\cong G\oplus G$
(so $\#\mathrm{Fix}=\#G^2$). The question is what further natural arrows exist.

## Questions

1. **The $i$-component.** $\mathrm{Fix}(\pi)=G\oplus G\cdot i$, with the $1$-component equal to
   $G$. Does the $i$-component carry an independent meaning — a Galois conjugate, the
   $\mathbb Z[i]$-structure — or is it a redundant copy? Is there a natural pairing or map
   coupling the two components that $U$ induces?
2. **A rank-4 descent.** $\mathbb Z[\zeta_{12}]$ is norm-Euclidean, so it has a nearest-integer
   continued fraction / Euclidean descent. What would its tree address, and does its central
   hole $\mu_{12}\cup\{0\}$ play the role that $\mu_6\cup\{0\}$ plays for the $\mathbb Z[\omega]$
   descent? (The rank-2 $\mathbb Z[\omega]$ canonical CF is worked out; the $\mathbb Z[\zeta_{12}]$
   analogue is open.)
3. **The $\mu_{12}$-orbit.** The rank-2 side has the six multiples $u\pi$, $u\in\mu_6$. Do the
   twelve $uU$, $u\in\mu_{12}$, form a meaningful family?
4. **The intrinsic case.** $U=1+\zeta_{12}$ is not of the form $\pi$ drawn from the subring.
   Does its fixed-point dynamics arise from any standard arithmetic construction, or does extra
   structure appear only for $U\in\mathbb Z[\omega]$?
5. **General pattern.** Given a rank-4 object sitting over a rank-2 one via a quadratic
   extension $\mathbb Z[\omega]\subset\mathbb Z[\zeta_{12}]$, what are the natural arrows that give
   it traffic, besides the norm-tower map $\#\mathrm{Fix}=\#G^2$?

## Pointers (implementation, for anyone who wants to compute)

`draft/torus.py` (`Z12`, `Torus`, `Torus.fix_order/fix_structure`, `Z12.from_omega`); the
square-group structure of $\mathrm{Fix}(U^n)$ for $U=1+\zeta$ is settled in
`square-group-question.md`; the rank-2 $\mathbb Z[\omega]$ canonical CF (question 2's model) in
`draft/notes/01_canonical-cf-proof.md`.
