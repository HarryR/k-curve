# Addition and multiplication at the same outer endpoint

[Toolkit](../draft/k1_phase.py) · [Experiment](135_code/routes.py) ·
[Scalar loop](134_scalar-action.md) · [Addition on the cover](125_addition-through-the-cover.md)

On secp256k1 the first positive integer crossing gives a loop of order
$(p-1)/3$. Its even powers cover the entire return subgroup of the
$H$ walk. Halfway around the loop the companion changes sign while the
outer point remains fixed.

## Control and comparison

Take a lifted state $(P,Y)$ and write $S(a)$ for the centered common
multiplier of the outer scalar $a$ from note 134. The control is ordinary
integer multiplication. Adding $(P,Y)$ to itself $n$ times and applying
the integer multiplier $n$ agree on both curves. A binary addition chain
computes this without visiting $n$ intermediate points.

Now compare applying $S(a+b)$ with adding the two results of $S(a)$
and $S(b)$. In the outer hexagon put $r_a=a\\bmod\\rho$ and write

$$
r_a+r_b=r_{a+b}+\\rho u.
$$

The carry $u$ is zero or a unit. Since $\\rho=\\pi-1$, the centered
result minus the sum is

$$
D(a,b)=S(a+b)-S(a)-S(b)=(0,[u]_\\pi).
$$

On the original state the observable difference is $(O,[[u]_\\pi]Y)$.
It is independent of $P$. The experiment repeats the comparison with
different outer points and inner marks, including $Y=O$. The six rotated
input pairs produce all six unit carries.

## Locating the first crossing without a scan

The six faces of the outer cell bisect the segments from zero to
$\\rho v$ for the six units $v$. The positive integer $n$ is closer to
$\\rho v$ than to zero precisely when
$n\\operatorname{Tr}(\\rho v)>N$. Thus the first crossing is

$$
n_* = 1+\\left\\lfloor\\frac{N}{\\max_v\\operatorname{Tr}(\\rho v)}\\right\\rfloor.
$$

For the named curves the maximum lies strictly between 1 and the prime
$N$, so there is no boundary tie. This calculation takes six traces and
one integer division. Write $n=n_*$. Then $S(n-1)+S(1)=n$, and the
ratio of the two routes is the common multiplier

$$
W_A=\\frac{S(n)}{S(n-1)+S(1)}
    =\\left(1,1+\\frac{[u]_\\pi}{n}\\right).
$$

A general sum need not be invertible. The additive difference remains
defined in that case.

| Curve | Bits of $n$ | Carry at $n$ | Order of $W_A$ | Order of first $H$ loop |
|---|---:|---|---:|---:|
| secp160k1 | 80 | $-1-\\omega$ | $p-1$ | $(p-1)/2$ |
| secp192k1 | 96 | $1$ | $(p-1)/2$ | $(p-1)/6$ |
| secp224k1 | 112 | $-1$ | $(p-1)/18$ | $p-1$ |
| secp256k1 | 128 | $-\\omega$ | $(p-1)/3$ | $(p-1)/6$ |

The last column uses the toolkit orientation. Each addition loop order
$d$ is verified by powering to $d$ and to $d/r$ for every prime $r$
dividing $d$, using the checked factorizations in note 129.

## Two paths to the same secp256k1 point

```python
from draft import K1Phase, W

k = K1Phase("secp256k1")
n = k.first_integer_crossing()
assert n == 172481148941354156267757654979685249459
assert k.addition_carry(n-1, 1) == -W
assert k.addition_carry(n+1, -1) == 0
loop = k.addition_loop(n-1, 1)
p = k.curve.p
assert k.labels(pow(loop, (p-1)//6, k.modulus)) == (1, p-1)
```

In the notation of [note 132](132_relative-trace.md), set
$R=[(n-1)/2]G$. Then $Q=G+[2]R=[n]G$. Starting from the marked pair
$(G,Y)$, the route through $R$ has inner endpoint $[n]Y$. The centered
shortcut has inner endpoint $[n-\\beta]Y$. The difference is one
negative CM rotation of the companion in the common orientation.

Approaching from the other side, $S(n+1)+S(-1)=S(n)$ exactly.
So the same outer endpoint admits a route with zero discrepancy.
Changing the lift convention to $S'(a)=S(a)+(0,f(a))$ changes the
inner difference by $f(a+b)-f(a)-f(b)$. For a fixed convention the
carries telescope under regrouping, as verified by the identity

$$
u(a,b)+u(a+b,c)=u(b,c)+u(a,b+c).
$$

## Opposite additive shifts and a twofold extension

The first $H$ crossing has $S(h_N^{54})-H^{54}=(0,\\beta)$.
The two additive corrections cancel on the same lifted input.
The ratios have different denominators, so their product is not one.

Let $m=(p-1)/6$. The two loops satisfy

$$
\\operatorname{ord}(W_A)=2m,\\qquad W_A^m=(1,-1),\\qquad
\\langle W_A^2\\rangle=\\langle W_H\\rangle.
$$

The last equality follows from uniqueness of the order-$m$ subgroup
in the cyclic inner field units. Since $m$ is odd, the odd powers of
$W_A$ give the negatives of the even powers. This gives an exact
twofold extension of the original return subgroup. It specifies which
states can be reached from a given lifted input. An outer point alone
cannot identify the input sheet or the route taken.

Run `python3 -Werror -m notes.135_code.routes` for the affine and
integer checks on all four named curves.
