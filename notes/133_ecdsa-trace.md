# The public ECDSA trace in the marked frame

[Relative trace](132_relative-trace.md) · [Checks](133_code/trace.py) ·
[Public fixtures](133_code/fixtures.py)

Use secp256k1 with generator $G$, prime order $N$ and field size $p$.
Let $Q$ be a validated public key and $z$ the message representative.
The experiment uses SHA-256. For a valid signature $(r,s)$ the
[SEC 1 verification equation, §4.1.4](https://www.secg.org/sec1-v2.pdf#page=52)
computes the signed point

$$
R=[z/s]G+[r/s]Q,\\qquad x(R)\\bmod N=r.
$$

All outer divisions use inverses modulo $N$. The point must be finite,
and $r,s$ are nonzero residues. The coordinate test links the coefficient
of $Q$ back to the affine geometry. It checks an abscissa, not a scalar
label of $R$.

## The center and the normalized trace

In the notation of note 132,

$$
Q=[-z/r]G+[s/r]R,\\qquad C=[z/(s-r)]G.
$$

If $s=r$ the map is a translation. Otherwise $Q-C=[s/r](R-C)$.
The center depends on the signature. To compare different signatures
under the same key, define

$$
c_i=z_i/r_i,\\qquad A_i=[c_i]G,\\qquad U_i=[s_i/r_i]R_i.
$$

Then $U_i=Q+A_i$. Every displacement has a known scalar in the
privileged frame, even if the scalar of the common offset is unknown.

$$
\\boxed{U_j-U_i=A_j-A_i=[c_j-c_i]G.}
$$

The index $i$ labels signatures in any chosen order. These points
need not come from iterating a single motion. Their triangle closes by
addition. This equality follows from verification and gives no independent
equation for the offset's scalar. The translation is an elliptic-curve
translation, so Euclidean chord lengths in an affine plot can change.

## Reflection and the inner lift

Under the mathematical ECDSA symmetry $s\\mapsto N-s$, $R$ becomes
$-R$ and the normalized point $U$ stays fixed. The abscissa is unchanged.
This is a property of the verification equation, independent of any
protocol's signature encoding restrictions.

Set the common tick of $G$ to 1. Write $\\alpha$ for the chosen inner
label of $Q$ and $y$ for the inner label of $R$. A lift of the verification
equation using the displayed integers requires

$$
sy-z-r\\alpha=0\\pmod p.
$$

Since $0<r,s<N<p$, any $\\alpha$ selects one $y$ for each signature.
The signatures do not choose $\\alpha$. Replacing $(s,y)$ by $(-s,-y)$
preserves this equation. Replacing it by $(N-s,-y)$ adds a discrepancy
of $-Ny$ modulo $p$. This is exactly where an outer sign convention can
change an inner reading.

## Which orbit information survives?

One convention lifts $c_i$ as $z_i r_i^{-1}\\bmod Np$. Then the inner
label of $U_i$ is $\\alpha+c_i\\bmod p$. The chosen origin cancels in
$c_j-c_i$, so we can evaluate the [sixfold class](129_k1-common-phase.md)
of each unit displacement. A second convention uses the least nonnegative
representative of $c_i\\bmod N$ as its common tick. This preserves the
outer trace but changes the assignment of inner labels.

| Edge | Ratio modulo $Np$ | Reverse | Outer ratio lifted as an integer |
|---|---:|---:|---:|
| 1 to 2 | 3 | 0 | 4 |
| 1 to 3 | 3 | 0 | 0 |
| 2 to 3 | 1 | 4 | 4 |

These class numbers are specific to the three local fixtures. The
reverse column adds 3 modulo 6 by negation. The last column illustrates
why the absolute orbit classes of these displacements need a specified
lift. ECDSA supplies the outer relations alone.

Run `python3 -Werror -m notes.133_code.trace`. The experiment uses only
public data from three locally generated signatures, verified at creation
with Python's cryptography library.
