# Aligned addition on the trace quotient: the consumer for the nontrivial modes

> **Built + verified** (expert-supplied identity; all 169 target pairs + 144 point pairs
> on `toy(7,3)`, `k=12`; [55_code/aligned_trace.py](55_code/aligned_trace.py)). New API:
> `CMTrace.modes` / `CMTrace.trace_of_sum`. Answers note
> [34](34_cm-orbit-fourier-capability.md)'s "consumer?" and closes the alignment gap of
> notes [37](37_cm-quotient-ladder-is-xtr.md)/[38](38_quotient-survival-orientation-levels.md).

## The identity

The nontrivial CM-orbit Fourier modes `A_1, A_2` (note 34's `Π_j`) had no realized
consumer — only `A_0 = S(P)` (the XTR trace, `CMTrace`) was used. They have one. With
`σ(t)=t^{p^{k/3}}` and the unnormalized modes `A_j(t)=Σ_r η^{−jr} σ^r(t)` (`A_0=S`),
finite-Fourier inversion gives

```
3·S(tu) = S(t)S(u) + A_1(t)A_2(u) + A_2(t)A_1(u).
```

The cross terms of `Σ_j A_j(t)A_{−j}(u)` vanish by character orthogonality except the
three with the **same** conjugate index. Since `e(P+R,Q)=e(P,Q)·e(R,Q)=tu`, this computes
`S(P+R)` from the **oriented modes** of `P` and `R` — **no new pairing**. Verified on all
169 ordered pairs of the order-13 target.

## What it resolves

Notes 37/38 found that the trace `S` supports **powering** (the `O(log m)` XTR ladder
`S↦S([m]P)`) but **not** binary addition: from `S(P), S(R)` alone you cannot tell which
of `S(P+R), S(P+ψR), S(P+ψ²R)` is meant — the relative orbit **alignment** is missing.
The identity supplies exactly that: the nontrivial modes `(A_1,A_2)` carry `P`'s orbit
**orientation**, and the aligned product reads off `S(P+R)`. So the trace quotient has
**both** operations — powering (`trace_ladder`, needs only `S`) and addition
(`trace_of_sum`, needs the modes). Rotating both inputs by the CM action `ψ` leaves
`S(P+R)` fixed; rotating one changes it (picks a different orbit member of `P+R`) —
alignment is relative, and orientation is **never recovered from the trace**, only
carried from the marked point (notes 38/39 stand).

## The API (`draft/cmtrace.py`)

- `modes(P)` → `(A_0, A_1, A_2)` of `t=e(P,Q)`, one pairing; `A_0 == trace(P)`.
- `trace_of_sum(modes(P), modes(R))` → `S(P+R)`, no new pairing, via the identity.
- `modes_of_sum(modes(P), modes(R))` → the **full** `A(P+R) = A(P)⋆A(R)` (`Z/3`
  convolution `(a⋆b)_j=⅓Σ_i a_i b_{j−i}`); `trace_of_sum` is its **`j=0` slice**.
- `modes_of_multiple(modes(P), m)` → `A([m]P)=A(P)^{⋆m}` by binary exponentiation from
  `A(O)=(3,0,0)`, `O(log m)`, no pairing — the oriented counterpart of `trace_ladder`.

Verified (self-test): `trace_of_sum == trace(P+R)` on all 144 point pairs; `A_0==trace`;
`modes_of_sum == modes(P+R)` and `modes_of_multiple == modes([m]P)`; the
both-rotate-fixed / one-rotate-changes alignment behaviour. **No efficiency win** over
powering `t` (note 56: `t=(A_0+A_1+A_2)/3`); these are the tidy operator form, kept for
API symmetry and callers that propagate orientation.

## Shipping scope (honest, per the expert)

This is a genuine computation for `A_1, A_2`, but **not** a new hardness assumption or a
demonstrated compression win, and **not** a reason for a general `WeilRep` class on
performance grounds:

- if a caller already holds `t, u`, multiplying and taking the trace is simpler;
- if storage is the goal, three full modes are redundant (inverse Fourier recovers `t`;
  an orbit of 3 needs only a 2-bit branch label beyond its trace);
- the real use is **alignment-sensitive trace arithmetic**: a caller that *retains modes*
  and needs aligned products/correlations (e.g. accumulating `S` of a sum of oriented
  points without re-pairing). `modes`/`trace_of_sum` is that helper; nothing larger is
  justified yet. Reference: [XTR and tori](https://eprint.iacr.org/2021/1659.pdf).

## Reproducible code

[55_code/aligned_trace.py](55_code/aligned_trace.py) — the identity on all 169 target
pairs, `trace_of_sum==trace(P+R)` on 144 point pairs, and the relative-alignment check.
