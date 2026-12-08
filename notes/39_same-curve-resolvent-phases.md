# Resolvent phases on two levels of the same curve

On the marked curve y² = x³ + 3 over F₇, take ψ(x,y) = (2x,y) and η = 2.
Use the geometric control x(ψP)/x(P) = η on every tested nonzero point.
With σ the generating order-three power of arithmetic Frobenius on the pairing target,
predict that mode j changes by η^(ej), where ψ on the source line corresponds to σ^e
on the target. This tests covariance with a marked coordinate. The canonical
Eisenstein frame constructor currently takes base-field coordinates.

| Level | Torsion field degree | Target degree | Frobenius eigenvalue | ψ scalar | e | Distinct A₁, A₂ values on nonzero inputs |
|---|---:|---:|---:|---:|---:|---|
| 13 | 12 | 12 | 1 | 3 | 2 | 12, 12 |
| 13 | 12 | 12 | 7 | 9 | 1 | 12, 12 |
| 19 | 9 | 3 | 5 | 7 | 1 | 7, 6 |
| 19 | 9 | 3 | 9 | 11 | 2 | 7, 6 |

The Frobenius polynomial is X²+5X+7. Its roots at 19 both have order nine.
On this marking ψ = π+2 (the two candidates for π are ω−2 and its conjugate;
the rational order-13 line distinguishes them). Use σ(t)=t^(7^(k/3)) for target
degree k. Pair each source point against a fixed generator of the opposite line.
The script samples torsion in the extension, checks the actual Frobenius and CM
equations, and evaluates the repository pairing on the point and its rotation.

Every tested value obeyed the phase equation. At level 19, A₁ vanished on some
nonidentity inputs. A₂ never vanished there but took only six distinct values.
Each σ-eigenspace in F_(7³) has dimension one over F₇, so a single mode can take
at most seven values. This forces collisions on the eighteen nonidentity inputs.
The vanishing mode depends on the choice of η and on the mode labeling.
Level 19 tests the cubic resolvents, whereas level 13 also has the degree-12 XTR setup.

Run [two_levels.py](39_code/two_levels.py) with Python 3 from the project root.

**Follow-up ([note 40](40_line-frame-content-ideal-predicts-phase.md)).** The phase
prediction here used the marked geometric `x`-coordinate. Note 40 replaces that source with
the **content ideal** `(ℓ, π−r)` of the repo's integral Eisenstein frame
(`Frame.line_frame`): the frame of the *eigenspace* predicts the resolvent phase with no
eigenline discrete log and no marked coordinate, reproducing the `λ_r`/`e` columns above
(48 checks at level 13, 72 at level 19).
