# A calibrated angle and two loop counts

[Checks](136_code/calibration.py) · [Common phase](129_k1-common-phase.md) ·
[Return slots](109_torus-visits.md) · [Addition loop](135_addition-loop.md)

The common torus already fixes the orientation, zero and scale for
positions. The separate issue is how many iterations of one generator
correspond to a single iteration of another. Equal subgroups give a
unique conversion modulo the order once the generators are fixed.

## Recover the signed displacement directly

Write $C=Np$, $L=\\pi(\\pi-1)$ and $A$ for the constant coefficient of
$\\bar L$. The first angle at a supplied tick $t$ is
$\\theta(t)=At/C\\pmod1$. A loop $W=(1,\\gamma)$ multiplies the tick,
so $\\theta(Wt)=W\\theta(t)\\pmod1$. Adding a fixed tick instead would
translate every angle by a fixed amount.

For an inner label $y=t\\bmod p$ the change is particularly simple.
Let $B$ be the constant coefficient of $\\bar\\pi$. Then

$$
\\boxed{\\theta(Wt)-\\theta(t)=-B(\\gamma-1)y/p\\pmod1.}
$$

Indeed $\\bar L=(p-N)\\bar\\pi-p$ gives $A=-NB\\bmod p$, and
$(W-1)t$ is zero modulo $N$ and $(\\gamma-1)y$ modulo $p$.
The outer label cancels. The next angular change is the previous
one multiplied by $\\gamma$ modulo one. This measures a displacement
given an inner label, including when the outer scalar is unknown.

For any two nonidentity loops starting at the **same state**, the
second change equals the first multiplied by
$(\\gamma_2-1)/(\\gamma_1-1)\\bmod p$. This gives a direct conversion of
angular displacements, since they are integer multiples of $1/p$.

```python
from draft import K1Phase

k = K1Phase("secp256k1")
n = k.first_integer_crossing()
H = k.scalar_loop(54)
A2 = pow(k.addition_loop(n-1, 1), 2, k.modulus)
p = k.curve.p
ratio = (A2-1)*pow(H-1, -1, p) % p
for y in (1, 3, 11):
    assert (k.loop_turn_change(A2, y) - ratio*k.loop_turn_change(H, y)) % 1 == 0
```

Starting each trajectory at tick 1 on secp256k1 gives these signed
changes in turns, rounded for display.

| Action | First change | Second change |
|---|---:|---:|
| $W_H$ | −0.339889 | −0.306517 |
| $W_A^2$ | +0.368367 | −0.468886 |

## Relating the clocks

The original walk in note 109 uses $M$ for the outer point period,
$T$ for the inner period, $g=\\gcd(M,T)$ and $m=T/g$. If $h_p$ is
its inner multiplier, one angular slot corresponds to
$D=(1,h_p^g)$. One chronological return is $V=H^M=D^{M/g}$.
This stride was already calibrated. The shortcut loop $W_H$ in
[note 134](134_scalar-action.md) is a different generator from $V$.

On secp256k1 take $U=W_A^2$ and on secp192k1 take $U=W_A^3$.
In each case $U,W_H,D,V$ have exact order $m$. To count $U$ steps
in units of $W_H$, find the unique $e$ modulo $m$ satisfying

$$
 U=W_H^e,\\qquad U^j=W_H^{ej}.
$$

This is a multiplicative discrete logarithm of fixed public constants
in the inner field. It is independent of the starting point. The
conversion of angular displacements above does not evaluate this log.

For a divisor $d$ of $m$, raising both generators to $m/d$ gives an
exact check on $e\\bmod d$. The experiment verifies the following
partial strides, all measured in units of the projected $W_H$.

| Curve | $d$ | $U$ | $D$ | $V$ |
|---|---:|---:|---:|---:|
| secp192k1 | 77 | 17 | 69 | 72 |
| secp256k1 | 94087 | 55367 | 81260 | 73190 |

These residues exclude equal and reversed numbering. For secp256k1
the remaining factor $m/94087$ is a 237-bit prime. The full numeric
stride remains uncomputed. No such conversion is needed to place
either loop on the original torus at a given count.

Run `python3 -Werror -m notes.136_code.calibration` for the exact checks.
