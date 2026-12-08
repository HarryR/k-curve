# Complex-CF canonicalization — SOLVED (ported)

**Status: solved and ported.** A canonical, prefix-closed Eisenstein continued-fraction
addressing of $\mathbb P^1(\mathbb Z[\omega])$ is implemented in `draft/eis_canon.py`.
`Frame` uses it for `address`, `parent`, and `child`, with the exact scale stored
alongside the direction word.
Verified: round-trip, agreement with an independent brute parent-recursion, **every
prefix canonical**, a large uniqueness census (no slope addressed twice), idempotent
canonicalisation, and it holds on slopes of large norm (word length $\sim\log_3 N$).
The written proof is in [note 01](01_canonical-cf-proof.md).

## The normal form

For a word $[a_0;a_1,\dots,a_n]$ with convergent denominators $q_k$ ($q_0=1,q_{-1}=0$),
the word is **canonical** iff for every $k\ge1$
$$\rho_k:=q_{k-1}/q_k\ \in\ H\quad(\text{the half-open Voronoi hexagon of }\mathbb Z[\omega]),$$
i.e. $q_{k-1}$ is the least-norm residue of its class mod $q_k$ — the parent of each
convergent is its Farey neighbour of minimal denominator norm. Consequences:
- **Digit set:** $N(q_{k-1})\le N(q_k)/3$ forces $N(a_k)\ge3$ for $k\ge1$ ($a_0$ free). The
  forbidden hole $N\ge3$ falls out — but it is *not sufficient* on its own (see below).
- **Depth** $\le\log_3 N(q)+1$.
- **Ties** live only on $\partial H$: open edges ($k\ge2$) resolved by a $\mu_6$-invariant
  chirality rule ($\operatorname{Im}(\bar r_1 r_2)>0$); midpoints/vertices occur only at
  $k=1$ ($N(a_1)\in\{3,4\}$), fixed by $a_1\in\{2,2\omega,2\omega^2,\pm\tau\}$.

## The method (why nearest-integer *can* work, via reversal)

The forward nearest-integer CF is **suffix-closed**, not prefix-closed — that is why no
tie-break helps. Run the nearest-integer Euclidean algorithm on the **denominators,
backward** instead: since $q_n/q_{n-1}=[a_n;a_{n-1},\dots,a_1]$, the reversed tail is the
nearest-integer expansion of $q_n/q_{n-1}$, so Euclid's *suffix* property becomes the
*prefix* property. The $\mu_6$ unit factor is untwisted explicitly at the end. Two Euclid
passes (one xgcd for a Farey neighbour, one vector Euclid with the tie rules), $O(\log N)$,
no recursion on prefixes. Admissibility `child_ok` is $O(1)$ from the fold state $\rho$
(only $N\in\{3,4\}$ digits are ever constrained); it is **not** a finite forbidden-block
list (minimal forbidden words of length 3 and 4 exist — the language is sofic, not a
shift of finite type of order $\le2$).

## Why it works — the structural reason (now proved)

Full proof: `01_canonical-cf-proof.md`. The mechanism, stated correctly:

$H$ is an exact fundamental domain for $\mathcal O=\mathbb Z[\omega]$ acting by **translation**
(every class of $\mathbb C/\mathcal O$ meets $H$ once). The prefix property does **not** require a
sextant / a fundamental domain for $\mu_6\ltimes\mathcal O$ — that was the wrong object. What is
required is only that the interior-plus-edge part $H_0$ be **rotation-invariant** ($\theta H_0=H_0$
for $\theta\in\mu_6$), so that "which neighbour is the parent" is a function of the **point**, not
of the unit representative of the denominators. $H$ itself is not rotation-invariant (its finite
exceptional set $B=\{\tfrac12,\tfrac\omega2,\tfrac{\omega^2}2,\pm\tfrac1\tau\}$ breaks it), but $B$
is only ever consulted at the **first** partial quotient, where $\rho_1=c_1-c_0$ is an honest
number rather than a $\mu_6$-class. That is exactly `normalize`/untwist + the $A_1$ rule in the
code.

The word$\to$point map is still many-to-one — the fibre is the cusp stabiliser
$\mu_6\ltimes\mathcal O$ — and that is *why* a canonical choice is needed; but the proof never
compares two folds or uses the stabiliser census. The defect is genuinely not a boundary tie (a
positive proportion of divergences have a strict, non-tie selection gap), which is why no tweak of
the forward nearest-integer map repairs it.

## Status / what is left

- **The written proof is done** (`01_canonical-cf-proof.md`): existence, uniqueness, prefix-closure,
  with the digit-set, depth, and `child_ok` corollaries. It corrects three claims of an earlier
  draft (the sextant framing; that edge ties avoid $k\ge2$ — they do occur; that uniqueness needs
  the stabiliser census — it does not).
- Still open, if wanted: the sofic/automaton description of the $\rho$-regions, and checking the
  literature attributions (Schmidt complex Farey; Nakada–Natsui $\tau$-submodule).
- The conventions ($A_1$ set, edge chirality) are **arbitrary**: any rotation-invariant $H_0$ with
  a boundary convention gives a valid tree, but changing it changes the addresses.
- `address` is **not** `cf_word(slope)`; the canonical convergents are not the nearest-integer
  convergents. (Nothing in the code depends on that; `xy`/`fold`/`glv`/`frame`/point recovery are
  unchanged.)
