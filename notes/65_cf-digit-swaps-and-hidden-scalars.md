# CF digit swaps and the hidden-scalar boundary

The [missing-digit solver](64_exact-cf-gap-recovery.md) works on
partially disclosed point frames. Here we edit a fixed slot in the
frame and check whether the result is a valid point frame.

## Adjacent swaps as partial permutations

Fix a slot and swap its two adjacent digits. Write $L$ for the
visible prefix fold, $(u,v)$ for the first column of the visible
suffix fold, and $a,b$ for the two digits. The change in the exact
coordinate lifts at scale $s$ is

$$
sL\bigl(M(b)M(a)-M(a)M(b)\bigr)
  \begin{pmatrix}u\\v\end{pmatrix}
=s(b-a)L\begin{pmatrix}v\\-u\end{pmatrix},
\qquad
M(a)=\begin{pmatrix}a&1\\1&0\end{pmatrix}.
$$

The visible frame fixes the vector that the displacement is a
multiple of. The Eisenstein digit difference is the multiplier. For a
point frame the swap must preserve canonicality, the exact lift
cell, and the curve equation. On the domain where all three pass,
the same swap is its own inverse. Fixing all other points extends
it to a permutation of the point set.

The toy scan over $\mathbb F_{2281}$ counts distinct-digit swaps
by slot, with both directions counted. Slot 1 swaps the first two
digits.

| Slot | Eligible points | Canonical word | Exact lifts | Curve points |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2,322 | 298 | 244 | 0 |
| 2 | 1,977 | 1,031 | 732 | 2 |
| 3 | 1,153 | 661 | 456 | 0 |
| 4 | 118 | 44 | 22 | 0 |

The only nontrivial cycle swaps $(375,2271)$ with $(1910,2271)$.
Both words have scale $-2$ and prefix $[0]$. The adjacent pair
$(-2-2\omega,2\omega)$ is reversed. With the suffix empty, the
displacement formula has zero vertical component for this prefix.

- **Construct paired fixtures.** Prescribe the visible frame and an
  exact Eisenstein multiple of $sL(v,-u)^{\mathsf T}$. This fixes the
  difference $\delta=b-a$. Set $b=a+\delta$ and solve the two curve
  conditions in the field value of $a$. The endpoint coordinates are
  at most quadratic, so one curve equation has degree at most six.
  Subtracting the two equations cancels the cubic in the shared
  horizontal coordinate and gives degree at most four. The resulting
  candidates still need the exact frame checks. In the toy fixture,
  prescribing $\delta=2+4\omega$ gives a linear GCD and constructs
  the swap above from the visible prefix and scale.
- **Test canonicalization and folding.** Keep the same scale, word
  length, visible digits, and digit multiset, then vary order only.
  The three pass counts distinguish rejection by the address rule,
  by the lift cell, and by the curve equation. Valid swaps give
  round-trip fixtures with an explicit predicted coordinate change.
- **Build a reversible operation on a finite catalogue.** A fixed
  slot gives disjoint two-cycles wherever both endpoints are valid.
  Several slots give reversible moves whose reachable points can be
  measured by their connected components. The toy census shows how
  sparse those moves can be when the scale and exact lifts are fixed.

## Scope for hidden scalars

The point frame is a public function of $P=[k]G$. Its missing-digit
problems describe a partially disclosed point. A fully disclosed
point with an unknown $k$ has a complete frame, and the swap
displacement above is in the coordinate lifts. It supplies no
known increment in the scalar index. The existing projection
experiments found the expected CM-unit action and no
projection-to-scalar signal for the other operations tested.
[Scalar versus projection](16_scalar-vs-projection-ops.md)

An independent uniform additive mask makes each disclosed point
uniform over the subgroup for every value of its original scalar.
This holds for every deterministic frame feature. If a uniform mask
is shared, the individual scalars retain a common-offset ambiguity.
The difference survives as the public point $Q-P=[d]G$ with
$d=k_Q-k_P$ when $P$ and $Q$ are the masked points.

For that shared-mask model, let $s(P,Q)$ be any symmetric score
such as shared-prefix length. Conditional on $d$, the first point
is uniform. The distribution of $s(P,P+[d]G)$ is identical for $d$
and $-d$ by translating the uniform first point by $[d]G$ and
exchanging the two arguments. Such a score cannot orient the
offset even if it varies with its magnitude. A directional claim
would require an ordered statistic with an advantage over the
same prior and public point baselines. The swap census measures
validity of address edits and does not measure that advantage.

For a curve-compatible fold of the navigation itself, the rank-two
$S_3$ fiber at order-four torsion gives a Möbius step on a quotient.
Two steps close there while their oriented lift translates by
the corresponding order-two point. The Frobenius CF residue tells
when the quotient step is defined over the base field.
[Order-four navigation](59_cf-frobenius-residue-and-sextic-modes.md#folding-order-four-navigation-to-a-möbius-map)

## Reproduction

Run from the repository root.

```sh
python3 notes/62_code/fold_spectrum.py --canonical-gaps
```

[Experiment script](62_code/fold_spectrum.py)
