# Two curves carrying one motion

[CompanionPair](../draft/companion.py) carries the tangent coefficient of
[note 109](109_torus-visits.md) as a point on a second curve. Run the
[example and checks](110_code/paired.py) from the repository root.

```sh
python3 -Werror -m notes.110_code.paired --example
python3 -Werror -m notes.110_code.paired
```

Take $E:y^2=x^3+3$ over $\mathbb F_{79}$ and $F:y^2=x^3+5$ over
$\mathbb F_{97}$. They have orders 97 and 79 respectively. Mark
$R=(50,5)$ and $S=(1,43)$. Write $D$ for doubling both points and
$\mathcal H$ for $H=6+3\omega$ acting on $E$ together with its conjugate
on $F$. The main example starts at $Z=(R,S)$. The last two columns use
the [note 101](101_tangent-cover.md) readings $c=1-3b/y^2$ and $d=-2y/x^2$.

| State | $P$ on $E$ | $Y$ on $F$ | $(c_E,d_E)$ | $(c_F,d_F)$ |
|---|---|---|---|---|
| $Z$ | (50,5) | (1,43) | (67,6) | (47,11) |
| $\mathcal H Z$ | (25,67) | (27,26) | (75,53) | (6,30) |
| $\mathcal H^2 Z$ | (78,9) | (38,13) | (36,61) | (21,20) |
| $\mathcal H^{96} Z$ | (50,5) | (8,56) | (67,6) | (46,71) |
| $\mathcal H^{98} Z$ | (78,9) | (28,61) | (36,61) | (56,9) |
| $D Z$ | (78,9) | (59,61) | (36,61) | (56,64) |

The last two rows have identical projected coordinates. One rotation of
the companion sends $(28,61)$ to $(59,61)$. Every subsequent simultaneous
doubling preserves this relation. **Adding the same marked pair $Z$ to
both rows exposes the difference immediately.** The first points both
become $(1,2)$. The companion points become $(90,27)$ and $(86,41)$,
giving $c_F=88$ and $46$ respectively.

## Why conjugate the action?

More generally let $p,N>3$ be distinct split primes. Use $j=0$ curves
$E/\mathbb F_p$ of order $N$ and $F/\mathbb F_N$ of order $p$. The
toolkit chooses the Frobenius representative with positive $\omega$
coefficient. Since $1-\pi_E$ has norm $N$ and trace $N+1-p$, this gives

$$
\pi_F=\overline{1-\pi_E},\qquad \pi_F-1=-\overline{\pi_E}.
$$

The point and tangent multipliers of $\alpha=A+B\omega$ on $E$ are
its residues modulo $\pi_E-1$ and $\pi_E$, respectively. Conjugation
exchanges these roles on $F$. For the marked pair the data are

| Curve | Frobenius | field root $\beta$ | point root $\lambda$ | action | point multiplier | tangent multiplier |
|---|---|---:|---:|---|---:|---:|
| $E$ | $-7+3\omega$ | 55 | 35 | $6+3\omega$ | 14 | 13 |
| $F$ | $11+3\omega$ | 61 | 23 | $3-3\omega$ | 13 | 14 |

Using $H$ unchanged on $F$ would give point multiplier 75. With the
conjugate action, any choice of nonzero $S$ identifies the tangent group
in the invariant frame of [note 107](107_tangent-walk.md) with the product

$$
J_S(P,a)=(P,[a]S),\qquad
J_S(\alpha P,(A+B\beta_E)a)=(\alpha P,\bar\alpha [a]S).
$$

This preserves addition because $S$ has order $p$. In reverse, writing
$P=[b]R$ makes $b$ the transported coefficient on $F$. The two components
can be separated exactly. Under the paired action, $\pi_E$ sends $(P,Y)$
to $(P,O)$ and $1-\pi_E$ sends it to $(O,Y)$.

## The return to one point

For nonzero starting points and invertible multipliers $s,h$, put
$M=\operatorname{ord}_N(s)$ and $T=\operatorname{ord}_p(h)$. The joint
period is $\operatorname{lcm}(M,T)$. Returning to the first point advances
the second by $[h^M]$, of order $L=T/\gcd(M,T)$. Its cyclic subgroup
meets the six CM units in exactly $\gcd(L,6)$ elements. Thus one orbit
above a fixed first point gives $L/\gcd(L,6)$ distinct companion readings
$c$. Swapping the curves conjugates the chosen step.

| First field | Second field | $M$ | $T$ | Visits | Distinct companion readings |
|---:|---:|---:|---:|---:|---:|
| 79 | 97 | 96 | 39 | 13 | 13 |
| 97 | 79 | 39 | 96 | 32 | 16 |
| 67 | 73 | 24 | 66 | 11 | 11 |

The last row uses $E_2/\mathbb F_{67}$ and $E_{13}/\mathbb F_{73}$.
In the reverse 97 to 79 example, the returns 16 visits apart are negatives.
In the forward example $13^{96}=10\pmod{79}$. All 78 nonzero companions
above $R$ have a unique expression

$$
Y=[10^j]\,\epsilon\,\phi_F^k S,\qquad
j\bmod 13,\quad k\bmod 3,\quad \epsilon=\pm1.
$$

These factors have pairwise coprime orders. One return increments $j$.
The other two labels select one of six disjoint paired orbits of length
1,248. Each orbit covers all $16\cdot13=208$ projected pairs six times.
Indeed the projected periods are 16 and 13, and $\mathcal H^{208}$ acts
by $(-\phi_E,\phi_F^2)$. The 13 successive companion readings above
$R$ in the orbit starting at $Z$ are

```
47  46  70  21  56  27  11  88  6  61  78  22  59
```

They distinguish visits within this marked orbit. Computing a visit index
from an arbitrary observation is a separate inversion problem.

## Doubling and the extra rotation

On this pair $\mathcal H^2$ acts by $(2,11)$ while $D$ acts by $(2,2)$.
Their ratio fixes the first point and acts on the second by
$2/11=72=10\cdot23\pmod{79}$. The factors are the return multiplier
and the eigenvalue of $\phi_F$. Consequently

$$
\boxed{D=(1,\phi_F)\mathcal H^{98}},\qquad
D^3=\mathcal H^{294},\qquad D^{48}=\mathcal H^{960}.
$$

The final identity follows from $2^{48}=10^{10}\pmod{79}$ and
$2^{48}=1\pmod{97}$. In the labels above, $D\mathcal H^{-2}$ increments
both $j$ and $k$, preserving the sign. No single power of $\mathcal H$
equals $D$, since 72 has order 39 and all first-point returns have order
dividing 13. These exponents depend on this pair and this step.

## Three projected readings resolve the orientation

On either curve, let $S$ now denote any fixed nonzero reference on that
curve. For prime group order $q>19$ under the hypotheses above, the map

$$
Y\longmapsto\big(c(Y),c(Y+S),c(Y+[5]S)\big)
$$

is injective, including $c(O)=1$. This concerns access to translated
observations. Forming the translates requires a shared frame.

To prove it, suppose distinct $Y,Y'$ agree at offsets $0,1,t$ with
$t\ne0,1$. None of the six translated points can be $O$, since its
reading has a singleton fiber. Each other fiber consists of the six
unit multiples. Hence for units $u,v,w$ acting as scalars modulo $q$,

$$
Y'=uY,\qquad Y'+S=v(Y+S),\qquad Y'+tS=w(Y+tS).
$$

None of the units can be 1. Subtracting the equations shows they are
pairwise distinct, since the offsets are distinct. Eliminating $Y$ gives

$$
t=\frac{(u-w)(v-1)}{(u-v)(w-1)}.
$$

The 60 ordered choices in the Eisenstein ring give just 15 rational values.
The script multiplies numerator and denominator by the conjugate denominator
to compute them exactly. Unit differences have norms 1, 3 or 4, so reduction
modulo $q$ preserves this calculation.

$$
-3,-2,-1,-1/2,-1/3,1/4,1/3,1/2,2/3,3/4,4/3,3/2,2,3,4.
$$

For each reduced fraction $a/b$ with $b>0$, $1\le5b-a\le19$. Hence
$t=5$ avoids all collisions for $q>19$. The checks test every third
offset on four small groups. On the order-79 group, one, two and three
readings give 14, 69 and 79 distinct labels. On the order-97 group the
counts are 17, 87 and 97.

## What the first point can tell us

Every additive map from the first group to the second is zero because
their orders are coprime. Even dropping additivity, a rule $f(P)$
transported by $\mathcal H$ would have to satisfy
$f(P)=f([14^{96}]P)=[10]f(P)$, forcing $f(P)=O$. The same obstruction
holds for doubling alone since $2^{48}=38\pmod{79}$.

For a scalar example, $[k]Z$ and $[k+97]Z$ have the same first point
and differ by $[18]S$ on the second. Every trace computed solely from
the first point agrees for these two histories. The companion records
extra information when it is independently carried or observed. Three
translated readings can resolve its orientation, while recovering a
scalar from a point remains a separate question.

Forward evaluation of a supplied step count uses two modular powers
and two point multiplications. It needs no orbit table. The exhaustive
enumeration here verifies the small examples.
