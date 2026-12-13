# The scale of H on secp256k1

Run `python3 -Werror -m notes.108_code.scale` for the [exact checks](108_code/scale.py).
Write $p$ for the field prime and $N$ for the order of the rational
group. The curve and generator parameters are in [SEC 2, §2.4.1](https://www.secg.org/sec2-v2.pdf#page=13).
We use the Eisenstein basis $1,\omega$ with $\omega^2+\omega+1=0$.

## Scale and first reduction

In the [toolkit convention](../draft/curve.py), $\pi=A+B\omega$ with

```text
A = 367917413016453100223835821029139468249
B = 303414439467246543595250775667605759171
```

Here $\mathrm{Nm}(\pi)=p$ and $\mathrm{Nm}(\pi-1)=N$. For
$H=3(1-\omega^2)=6+3\omega$, $\mathrm{Nm}(H)=27$. The two exact
length ratios are $\sqrt{27/p}$ and $\sqrt{27/N}$, both approximately
$1.5270119547257972\cdot10^{-38}$. The exponents where the lengths
match are $\log_{27}p$ and $\log_{27}N$, both about $53.839339$.

For $m=p,N$ we have $4\cdot27^{53}<m<27^{54}$. Thus every power
up through $H^{53}$ lies strictly inside the inscribed circle of both
nearest-representative cells. The first nonzero nearest quotient in
each case occurs at $H^{54}=-3^{81}$ and equals $\omega$. At that step
the centered remainders differ by exactly $\omega$.

## When do the two nearest quotients diverge?

Let $q_p(j)$ and $q_N(j)$ be the nearest Eisenstein integers to
$H^j/\pi$ and $H^j/(\pi-1)$ respectively. At every step through 107
the quotients agree. For common quotient $q$, the remainders satisfy

$$
(H^j-q(\pi-1))-(H^j-q\pi)=q.
$$

At $j=108$ the first difference is $q_p-q_N=1+2\omega$, of norm three.
The calculation checks strict inequalities against all six neighbours of
each selected lattice site for every exponent from 0 through 108.

The distance between the two unrounded quotients is exactly

$$
\left|\frac{H^j}{\pi-1}-\frac{H^j}{\pi}\right|
=\sqrt{\frac{27^j}{pN}}.
$$

At 108 it is about 1.6981, greater than the diameter $2/\sqrt3$ of
a unit Eisenstein nearest cell. A common quotient is impossible from
that step onward. Smaller separations could have straddled a boundary,
which is why the earlier steps were checked individually. These are
reductions of the powers of $H$, independent of any starting point.

## Point and tangent periods

For $\phi(x,y)=(\beta x,y)$ and $\phi=[\lambda]$ on the rational
group, the [transported vector](107_tangent-walk.md) multiplier is
$h_p=6+3\beta\bmod p$. The point multiplier is $h_N=6+3\lambda\bmod N$.
The toolkit takes $\beta=-A/B\bmod p$ and $\lambda=(1-A)/B\bmod N$.

```text
h_p = 0x8F43C17DCF8BEACEB4D32923FB636143292F23A0C71F633EBC53BB84AB40F297
h_N = 0x05D4F819BEEB6D5E108DABF867C8D2F0842474284DC46CD122CA9B187ECB08EE
```

The libsecp256k1 [field root](https://github.com/bitcoin-core/secp256k1/blob/master/src/field.h)
and [scalar root](https://github.com/bitcoin-core/secp256k1/blob/master/src/scalar_impl.h)
are the squares of this pair. Using them in the same expression replaces
each multiplier by $9-h$ in its respective field. The script checks both
root pairs on the generator.

| Choice of roots | Point period | Tangent period | GCD |
|---|---:|---:|---:|
| Toolkit | $N-1$ | $(p-1)/2$ | 3 |
| Conjugate | $N-1$ | $p-1$ | 6 |

The checks use complete factorizations of $p-1$ and $N-1$. For each
reported order $d$ they verify $h^d=1$ and $h^{d/q}\ne1$ for each
prime $q$ dividing $d$. PARI independently confirmed the factors'
primality and the four orders.

For either convention a nonidentity point with nonzero initial vector
has joint period $(N-1)(p-1)/6$, a 510-bit integer. The orbit visits
$(p-1)/6$ different tangent vectors over each point. A zero initial
vector remains zero. The vector is transported state, so a point alone
does not identify the visit.

The order-97 identity $H^2=[2]$ fails here. Indeed
$\mathrm{Nm}(H^2-2)=679$, too small to be divisible by $N$. The small
lattice crossing exponents and the long modular periods measure
different aspects of the motion.
