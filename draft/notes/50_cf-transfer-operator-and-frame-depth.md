# The CF transfer operator: frame depth is Θ(log N), worst case the regulator unit

> **Verified** (`eis_canon` / `frame.py` sampling). Takes up note
> [49](49_moves-in-the-frequency-domain.md)'s one un-pinned move — the nonlinear CF-tree
> descent — and measures its transfer-operator growth constants, tied **concretely to the
> `draft/` encoding**: the faithful-frame depth is `Θ(log N(v))`, and its worst-case
> constant is the fundamental unit `ε=2+√3=e^{regulator}` — the *same* unit as the Pell
> torus move (notes [24](24_regulator-is-toral-entropy.md)/49). Runnable:
> [50_code/cf_transfer_operator.py](50_code/cf_transfer_operator.py).

## Why this ties to the code

The CF descent is `eis_canon.address` / `Frame.from_vector`: a direction `v∈P¹(Z[ω])` is
encoded as a canonical word `W`, and `Frame.depth = len(W)`. Every frame operation
(`walk_to_root`, the `D₆` star re-encodings, `parent`/`child`) costs `O(depth)`. So the
transfer operator's growth rate is literally the **encoding cost** of the repo's frame —
the quantitative content of the project's polylog-ceiling invariant.

## Typical cost — the Lévy constant

Along a word, the convergent `p(W[:k])` grows in norm; the per-digit rate is the Lévy /
Lyapunov constant. Measured over random directions (`log N(convergent)/len`, median):

```
c ≈ 2.04      (e^c ≈ 7.7 per-digit norm growth)
⇒  frame depth ≈ (1/c)·log N(v) ≈ 0.49·log N(v).
```

`c` is the transfer operator's leading log-eigenvalue on the Gauss-measure-typical
direction: `log N(v) = Σ_k [log N(p_k) − log N(p_{k−1})]`, so `depth = log N / (mean
per-digit growth)`. A direction of norm `N` gets a frame of depth about `0.49·log N`.

## Worst case — the fundamental unit `ε = 2+√3`

The longest words come from the **slowest** canonical digit. Each digit `q∈A1_SMALL`
generates a periodic word `q,q,…` whose per-digit norm growth is the squared spectral
radius of its single-digit step matrix:

| digit | per-digit growth | depth/`log N` |
|---|---|---|
| `2ω`, `−2−2ω` | **`3.7321 = 2+√3 = ε`** | `0.759` |
| `±(1−ω)` | `4.3093` | `0.685` |
| `2` | `5.8284` | `0.567` |

The slowest is `2ω` (and its conjugate), with growth **exactly `ε=2+√3`** — step-matrix
spectral radius `√ε = 1.9319`, which is precisely the **Pell torus move's expanding
eigenvalue** (note 49). Hence

```
frame depth ≤ log N(v) / log(ε) ≈ 0.759·log N(v),     log ε = 1.31696 = the regulator of Q(√3).
```

`Θ(log N)` worst case, not just typical. Empirically the max depth/`log N` over sampled
directions is `≈0.66`, under the `0.76` bound.

## What it opens up: frame.py ↔ torus.py share the unit `ε`

The decisive concrete fact: the CF descent's worst-case constant is the **same fundamental
unit `ε=2+√3`** that governs the Pell torus move (notes 24/49 — the hyperbolic class,
entropy `log ε` = regulator). Two moves that looked unrelated — the frame's nonlinear CF
descent and the torus's hyperbolic Pell automorphism — are extremally governed by one
object:

- **torus Pell move** (note 49): eigenvalues `√ε, 1/√ε`; entropy `log ε` = the mixing/growth
  rate of the toral dynamics.
- **frame CF descent** (this note): slowest canonical digit has step-spectral-radius `√ε`;
  worst-case encoding cost `log N/log ε`.

So the "irreducibly squiggly" CF move is pinned after all — not by a single eigenvalue, but
by the transfer operator whose slowest cylinder is the `ε`-unit direction. The regulator
`log(2+√3)` is simultaneously the toral entropy (torus.py) and the worst-case CF rate
(frame.py / eis_canon).

## Concrete payoff for `draft/`

1. **Quantified polylog-ceiling for the frame:** `Frame.depth(v) = Θ(log N(v))`, typically
   `0.49·log N`, worst-case `≤ log N/log(2+√3) ≈ 0.76·log N`. Every frame operation is
   `O(log N)` with these explicit constants — the project's polylog invariant, measured.
2. **A unit shared across modules:** `eis_canon`'s slowest digit `2ω` and `torus.py`'s Pell
   unit `1+ζ₁₂` have the same spectral radius `√ε`; the regulator `log(2+√3)` is the common
   constant. A cross-module structural identity, not two coincidences.
3. **The transfer operator's leading eigenvalue is `e^c≈7.7`** (typical growth) with the
   slowest cylinder at `ε=2+√3` — the spectral object note 49 left as a sampled measure, now
   a measured constant.

## Reproducible example

```python
import cmath, math, random, statistics
from draft import eis_canon
from draft.eisenstein import Eis, eis_gcd
OMEGA, EPS = complex(-0.5, math.sqrt(3) / 2), 2 + math.sqrt(3)

def digit_growth(q):                                  # per-digit norm growth of q,q,...
    A, B, C, D = eis_canon._fold([q]); toc = lambda e: e.a + e.b * OMEGA
    M = [[toc(A), toc(B)], [toc(C), toc(D)]]
    tr, det = M[0][0] + M[1][1], M[0][0]*M[1][1] - M[0][1]*M[1][0]
    d = cmath.sqrt(tr*tr - 4*det)
    return max(abs((tr+d)/2), abs((tr-d)/2))**2

# worst-case canonical digit grows exactly as eps = 2+sqrt(3); log(eps) = the regulator
slow = min(digit_growth(q) for q in eis_canon.A1_SMALL)
assert abs(slow - EPS) < 1e-6 and abs(math.log(EPS) - 1.31696) < 1e-4

# typical frame depth ~ 0.49 log N (Levy constant c ~ 2.0)
random.seed(50); ratios = []
for _ in range(1200):
    R = 10 ** random.randint(3, 6)
    v0, v1 = Eis(random.randint(-R, R), random.randint(-R, R)), Eis(random.randint(-R, R), random.randint(-R, R))
    g = eis_gcd(v0, v1)
    if g == Eis(0): continue
    W = eis_canon.address(v0 / g, v1 / g)
    if len(W) < 4: continue
    A, _, C, _ = eis_canon._fold(W); N = max(A.norm(), C.norm())
    if N > 1: ratios.append(len(W) / math.log(N))
print(f"frame depth ~ {statistics.median(ratios):.3f} log N (typical); "
      f"<= {1/math.log(EPS):.3f} log N (worst case = inverse regulator)")
```
