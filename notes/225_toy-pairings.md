# One scalar field, three pairing examples

The smallest BN and BLS12 seeds both give $r=13$. A third $j=0$
example keeps that subgroup order and halves the embedding degree.
This isolates the scalar arithmetic while we change the geometry.

| Family | Seed | $p$ | $b$ | $\#E$ | $r$ | $h$ | $k$ | $P$ | CM eigenvalues |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| BN | −1 | 19 | 3 | 13 | 13 | 1 | 12 | (1, 2) | (3, 9) |
| BLS12 | −2 | 37 | 4 | 39 | 13 | 3 | 12 | (24, 29) | (9, 3) |
| Direct control | | 43 | 6 | 39 | 13 | 3 | 6 | (35, 28) | (3, 9) |
| BN | 1 | 103 | 21 | 97 | 97 | 1 | 12 | (2, 21) | (61, 35) |
| BLS12 | 4 | 727 | 319 | 723 | 241 | 3 | 12 | (327, 685) | (15, 225) |

Run `python3 -Werror -m notes.225_code.pairings` from the repository
root to [generate and check all five examples](225_code/pairings.py).

## Build a pairing

```python
from draft import BLS12_381, BN254, Curve, ToyPairing

print(list(ToyPairing.seeds(BLS12_381, limit=5)))  # [-2, 4, -5]
bn = ToyPairing.from_family(BN254, -1)
bls = ToyPairing.from_family(BLS12_381, -2)
control = ToyPairing(Curve.toy(43, 6), 13)
```

The family names identify [the polynomials](../draft/family.py).
The seed sets the size. Each model is $y^2=x^3+b$, with the sextic
twist chosen to match the prescribed trace. In particular the BLS12
base group has order $hr$ and the pairing uses $r$. The embedding
degree is the smallest $k$ with $r\mid p^k-1$.

[The constructor](../draft/toy_pairing.py) chooses three marks.

* $P$ (G1) is the first nonzero cofactor-cleared point from a scan of
  base abscissas. It satisfies $\pi P=P$ for Frobenius $\pi$.
* $Q$ (G2) comes from a seeded extension point multiplied by
  $\#E(\mathbb F_{p^k})/r^2$. On the resulting torsion, the projection
  $(\pi-1)/(p-1)$ selects the line $\pi Q=[p]Q$, with division modulo $r$.
* $t$ (GT) is the reduced Tate pairing $e_r(P,Q)$. We check
  $t\ne1$ and $t^r=1$.

The direct constructor supports $2\le k\le16$ and requires the exact
$r$-part of the extension curve order to be $r^2$. The examples use
the full extension for G2. This is a toy implementation.

## The mixed term

```python
for T in (bn, bls, control):
    E, P, Q = T.EC, T.G1, T.G2
    X, U, V = E.mul(5, P), E.mul(3, P), E.mul(4, Q)
    result = T.pair(X, Q) * T.pair(U, V)
    assert result == T.GT**4
```

The common calculation is $5+3\cdot4=17\equiv4\pmod{13}$. Each
example represents that exponent in its own target. The shared scalar
field supplies no identification of the target generators without a
choice of marks. As in [note 224](224_geometric-transfer.md), the
second multiplicand comes from G2 and the result lives in GT.

## What survives the CM rotation?

Write $\phi(x,y)=(\beta x,y)$ using the toolkit's cube root.
On the two lines the tests compute $\phi P=[\lambda_1]P$ and
$\phi Q=[\lambda_2]Q$. The two roots exchange roles between the
smallest BN and BLS12 examples. Changing $\beta$ to its inverse
exchanges them again. In each example $\lambda_1\lambda_2=1\pmod r$,
so bilinearity gives

$$e_r(\phi P,\phi Q)=t^{\lambda_1\lambda_2}=t.$$

A single rotated input exposes the corresponding exponent in GT.
Rotating both removes the orientation from the pairing value.
