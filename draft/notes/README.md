# draft/notes

Supporting documentation for the `draft/` package — the maths behind specific
modules. (Research half-thoughts live in the repo top level, not here.)

| Note | Supports | What it is |
|---|---|---|
| [canonical-cf-proof.md](canonical-cf-proof.md) | `eis_canon.py`, `topograph.py` (`AffineTopograph`) | **Proof** that the canonical Eisenstein CF addressing of P¹(ℤ[ω]) exists, is unique, and is prefix-closed (so the slope tree is a genuine rooted tree). Includes the digit-set, depth, and `child_ok` corollaries. |
| [complex-cf-canonicalization.md](complex-cf-canonicalization.md) | `eis_canon.py`, `topograph.py` | The problem, the diagnosis of why the plain nearest-integer CF is not prefix-canonical, and the reversal-trick fix — the "why" that `canonical-cf-proof.md` proves. |
| [torus-connections.md](torus-connections.md) | `torus.py` | **Handover (answered).** The rank-4 cyclotomic torus `Fix(Uⁿ) = Z[ζ₁₂]/(1−Uⁿ)`; for `U = π ∈ Z[ω]`, `Fix(π) ≅ G ⊕ G`. The question: how to give it traffic beyond `#Fix = #G²`. |
| [torus-connections-answers.md](torus-connections-answers.md) | `torus.py` | **Answer (verified).** `Fix(π)` is the Serre tensor `E⊗Z[i] = E×E` (the `i`-part is the second factor, `[i]` upgrades the CM); `μ₁₂` twists split 6+6 (doubled sextic + genuinely-2-dim simple surfaces); `1+ζ` is a toral automorphism (dynamics, not Frobenius); rank-4 CF is blocked by the infinite unit rank; the Weil pairing is the one arrow that crosses (MOV/Frey–Rück). |
