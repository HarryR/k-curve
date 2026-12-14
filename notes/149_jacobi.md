# Jacobi sums between adjacent Eisenstein primes

[Experiment](149_code/jacobi.py) · [Unit product](148_unit-product.md) · [Lock-step](146_lockstep.md)

## What the Lean sources actually use

The entry point [CubicGauss/JacobiSums](../stuff/math/lean/OAI/NumberTheory/CubicGauss/JacobiSums.lean)
imports the proofs from [CubicGram/Jacobi](../stuff/math/lean/OAI/NumberTheory/CubicGram/Jacobi.lean).
The [definitions](../stuff/math/lean/OAI/NumberTheory/CubicGram/Definitions.lean)
take primary to mean congruent to **one** modulo 3. In cubicSymbolAtPrime
the modulus comes first. Three useful steps are

* cubicResidueCharE_euler identifies the Eisenstein character after
  reduction with the finite-field power.
* primeJacobi_eq_neg gives $J(\chi,\chi)=-z$ for the primary prime $z$.
* gaussAtPrime_cube gives $-z/\sqrt{N(z)}$ for the cube of the
  normalized complex Gauss sum. Cubing discards a choice of root.

The [reciprocity file](../stuff/math/lean/OAI/NumberTheory/CubicGauss/Reciprocity.lean)
also has cubic_jacobi_card_relation for two distinct characteristics.
[FrequencyGauss](../stuff/math/lean/OAI/NumberTheory/CubicGram/FrequencyGauss.lean)
uses the inverse character when the additive frequency is scaled.
Below we use the same change of variable with a geometric observable.
These are source readings. The specializations and Python tests here
have not been checked by Lean.

## A calibration in both directions

Write $\rho=\pi-1$, $N(\rho)=q$, $N(\pi)=p$ for distinct split primes
above 3. The reductions of $\omega$ at $\rho,\pi$ are $\lambda,\beta$.
Define $C:\mathbb F_q\to\mathbb F_p$ by $C(0)=0$ and
$C(k)=\beta^j$ when $k^{(q-1)/3}=\lambda^j$. Define the reverse
character by interchanging the fields. Write

$$
J_{q\to p}=\sum_t C(t)C(1-t).
$$

Both $\pi$ and $\pi-1$ are units modulo 3. Thus $\pi$ reduces to
$-1$ modulo $1-\omega$, and modulo 3 there are just three choices
$\pi\equiv-\omega^i$. Then $\rho\equiv\omega^{-i}\pmod 3$ by
$1+\omega+\omega^2=0$ (for $i=0$, use $-2\equiv1$).
For $\pi=A+B\omega$ we have $i=-B\bmod3$.

The primary associates are $\omega^i\rho$ and $-\omega^{-i}\pi$.
Negate each as in primeJacobi_eq_neg, then reduce at the other prime.
Since $\rho=-1\bmod\pi$ and $\pi=1\bmod\rho$, this gives

$$
\boxed{J_{q\to p}=\beta^i,\qquad J_{p\to q}=\lambda^{-i}.}
$$

The rotations cancel under the identification of the cube roots.
This pairs three units, without identifying the two full fields.
The independent cardinality test is
$(qJ_{q\to p})^{(p-1)/3}C(p)=1$ in $\mathbb F_p$, and conversely.

| Pair | Forward | Reverse |
|---|---|---|
| 97/79 | 1 | 1 |
| secp160k1 | $\beta$ | $\lambda^2$ |
| secp192k1 | $\beta^2$ | $\lambda$ |
| secp224k1 | 1 | 1 |
| secp256k1 | 1 | 1 |

For 97/79, $\rho=-8+3\omega$ is already primary. The Jacobi sum
$8-3\omega$ reduces to $8-3\cdot55=1\bmod79$.

## Point addition gives a convolution identity

Use $C_G([k]G)=C(k)$, including zero at the identity. At any point $P$,

$$
\boxed{\sum_{Q\in E(\mathbb F_p)} C_G(Q) C_G(P-Q)
      =J_{q\to p} C_G(P)^2.}
$$

For $P=[k]G\ne O$ substitute $Q=[tk]G$. At zero the sum of the
nontrivial squared character vanishes. Convolving once more gives
$C_G*C_G*C_G=J_{q\to p}(q\delta_O-\mathbf1)$, since
$C^2*C$ has value $q-1$ at zero and $-1$ elsewhere (use $t/(1-t)$).
The distinction between convolution and pointwise powers matters.
The first equation sums all decompositions of $P$. It does not
give the phase from one chord. Replacing $C_G$ by $\beta C_G$
preserves both equations. Fixing $G$ sets the orientation.

## A sum for the same phase as the product

Assume the transitive $H$ walk of note 148 and $q=7\bmod9$.
Write $L=(q-1)/6$ and $h=6+3\lambda$. Set

$$
X(P)=\sum_{j=0}^{L-1} C(h)^j x(H^jP),\qquad
Y(P)=\sum_{j=0}^{L-1}(-1)^j v(H^jP),
$$

where $v=y$ for odd $L$ and $v=x^3$ for even $L$.
Both sums use only known weights and point operations.
The full sum $\sum_{a\ne0}C(a)x([a]P)$ is $6X(P)$ because
$C(\lambda)=\beta^2$ cancels the rotation of $x$, and negation
fixes both factors. For the quadratic weights the same grouping
gives $6Y(P)$ because the sign at $-1$ is $(-1)^L$.
Changing variables $a\mapsto ak$ now yields

$$
X([k]G)=C(k)^{-1}X(G),\qquad
Y([k]G)=\left(\frac{k}{q}\right)Y(G).
$$

Provided both mark sums are nonzero, the two normalized sums are
exactly $B_x,B_y$ of note 148, since $L=1\bmod3$. Their product
is the raw tangent ratio. A zero mark sum would annihilate the
whole corresponding reading. Nonvanishing is checked only on
the examples below.

| $q$ | $p$ | $X(G)$ | $Y(G)$ |
|---:|---:|---:|---:|
| 97 | 79 | 59 | 41 |
| 1231 | 1213 | 659 | 1112 |
| 1447 | 1483 | 587 | 547 |
| 4021 | 3931 | 1199 | 647 |
| 7477 | 7603 | 4572 | 3243 |

Run `python3 -Werror -m notes.149_code.jacobi`. Both Jacobi sums are
enumerated on all five toy pairs. The convolution and weighted sums
are checked at all applicable endpoints on the first three and
selected endpoints on the last two. The named pairs use the primary
associates and cardinality tests only. The constant $J$ is cheap,
but evaluating either weighted sum directly still requires $L$
samples. The character $C(k)$ at an unknown label is the quantity
being sought, so the reciprocity formula alone cannot be evaluated
on that missing argument.
