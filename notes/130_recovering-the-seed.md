# Recovering the seed from two primes

[Toolkit](../draft/cover.py) · [Checks](130_code/inverse.py) ·
[Seed family](128_seeded-construction.md) · [k1 phase](129_k1-common-phase.md)

Use $p$ for the outer field size and $q$ for its group order, called $N$
in earlier notes. The companion exchanges them. There are two inverses.
The integer seed of note 128 exists only on its family. The oriented
Eisenstein parameter works on all four named k1 pairs.

## Recover the geometry on the k1 curves

Write $\\pi=A+B\\omega$ with $B>0$. Its two norm equations are

$$
p=A^2-AB+B^2,\\qquad q=(A-1)^2-(A-1)B+B^2.
$$

Subtracting gives the trace $t=p+1-q=2A-B$. Substituting back gives

$$
B=\\sqrt{(4p-t^2)/3},\\qquad A=(t+B)/2.
$$

The square root and division must be exact. The other sign conjugates
the lattice. With our orientation fixed, the answer is unique.
Exchanging the primes gives $\\overline{1-\\pi}$.

The single Eisenstein parameter regenerates both primes, the outer
period $\\rho=\\pi-1$ and the common period

$$
L=\\pi(\\pi-1)=(p-q)\\pi-p.
$$

For secp256k1 the recovered coefficients are

```text
A = 367917413016453100223835821029139468249
B = 303414439467246543595250775667605759171
```

Write $L=C+D\\omega$. On the common integer grid of note 129,
$\\omega$ acts as $r=-C/D\\bmod pq$. The inverse of $D$ exists since
a prime dividing both $D$ and the norm $pq$ would divide $C$ too,
contradicting squarefreeness. This gives the following direct check
against the two separately constructed roots.

```python
from draft import K1Phase, frobenius_from_orders

phase = K1Phase("secp256k1")
p, q = phase.curve.p, phase.curve.order
pi = frobenius_from_orders(p, q)
L = pi*(pi-1)
r = -L.a * pow(L.b, -1, p*q) % (p*q)
assert (r*r + r + 1) % (p*q) == 0
assert L == phase.period
assert (6 + 3*r) % (p*q) == phase.multiplier
```

Only the two integers enter the reconstruction. The named curve supplies
test data and an independent comparison for the common multiplier.
The choice of step $H=6+3\\omega$ is external. Any other specified
$U+V\\omega$ gives $U+Vr\\bmod pq$ just as directly.

`frobenius_from_orders` checks the norm equations using integer arithmetic.
`EisensteinCover.from_primes(p, q)` additionally checks primality and
builds a marked cover. Its default model and point choices can differ
from the named curve. Primes alone do not specify a particular affine
equation, generator, or starting visit. Supply `constants=` and `marks=`
to reproduce a chosen calibration.

## Recover the specific integer seed of note 128

Here $7f=3u^2-6$, $p=7f^2+5f+1$ and $q=7f^2+10f+4$.
The quadratic terms cancel in the difference.

$$
q-p=5f+3,\\qquad \\boxed{u^2=\\frac{7(q-p)+9}{15}}.
$$

This leaves at most one positive seed. Require $q>p$, exact division
and a perfect square. Check the absolute size $p$ too, since shifting
both inputs by the same amount leaves their difference unchanged.
Finally rerun the forward construction to check admissibility, both
prime norms and both curve orders. Its conventions reproduce the marks.

```python
from draft import SeededWalk

walk = SeededWalk.from_primes(6151100359, 6151248577)
assert walk.seed == 263
```

The gap is 148218, giving $u^2=69169$. For comparison the secp256k1
pair has $q<p$. Even reversing the order, the numerator has remainder
6 modulo 15. None of the four named k1 pairs fits this family in
either orientation. The obstruction comes from the particular
parametrization, independently of the bit size.

## Checks

```sh
python3 -Werror -m notes.130_code.inverse
python3 -Werror -m notes.130_code.inverse 6151100359 6151248577
```

The positive cases include an independently selected family member
with two 256-bit primes, generated from $u=17000000000000201657$.
The inverse takes the resulting primes alone. It reconstructs the
original period, step, curve constants and marks without trying seeds.
The tests also reject a shifted pair, invalid norm equations and
parameters that fail the forward primality or twist checks.
