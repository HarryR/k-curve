# Doubling the point and rotating the marked walk

Run [the exact experiments](99_code/doubling.py) with
`python3 -Werror -m notes.99_code.doubling`. These are full-walk controls.
The question is whether a **short recursion** can replace those walks.

Use the [abscissa primitive](98_residual-primitives.md)
$U_Q(O)=0$, $U_Q(P+Q)-U_Q(P)=x(P)$, taking $x(O)=0$ for measurements.
The fixtures have $E:y^2=x^3+b$ over $\mathbb F_p$, $p>3$, and the
whole rational group has prime order $N\ge7$, $N\ne p$. Write
$\phi(x,y)=(\beta x,y)$ for the cubic CM automorphism and
$\phi Q=[\lambda]Q$. Values are in $\mathbb F_p$. Step indices are
modulo $N$. For the marked case $p=79,b=3,N=97,Q=(25,67)$ we have
$\beta=55$ and $\lambda=35$.

## 1. Which step is held fixed?

Take $P=4Q=(39,25)$. Then $2P=8Q=(53,53)$.

| Observation | Value |
|---|---:|
| $U_Q(P)$ | 11 |
| $U_Q(2P)$ | 42 |
| $U_{2Q}(2P)$ | 67 |
| $U_{2Q}(2P+Q)$ | 54 |
| $U_Q(\phi P)$ | 27 |
| $U_{\phi Q}(\phi P)$ | 52 |

For $P=jQ$ the first doubled reading has $2j$ terms. The second has
$j$ terms and visits every other position. Splitting into even and odd
indices gives

$$
\boxed{U_Q(2P)=U_{2Q}(2P)+U_{2Q}(2P+Q).}
$$

The second summand starts counting from $Q$, with no constant offset
because $U_{2Q}(Q)=0$ by the half-point identity. Here $67+54=42$
in the field. Whole circuits contribute zero, so the split survives wraparound.

CM behaves differently. On moving both point and step, each abscissa
is multiplied by $\beta$. Simultaneous negation preserves it. Hence

$$
U_{\pm\phi Q}(\pm\phi P)=\beta U_Q(P),\qquad
U_Q(\phi P)=\beta U_{\phi^2 Q}(P).
$$

The signs in the first formula agree. The marked example gives
$55\cdot11=52$ modulo 79. Holding the step fixed gives 27 instead.

For comparison the [crossing primitive](98_residual-primitives.md)
obeys $V_{dQ}(dP)=V_Q(P)$ whenever $d$ permutes the cycle. At fixed
step, $V_Q(2P)-2V_Q(P)$ equals $-N$ for $P=jQ$ with $0<2j<N$,
and zero otherwise. This is a carry relative to the chosen cut.

## 2. The extra terms in doubling

The [slope primitive](97_chord-telescoping.md) has a short update
$Z(2P)=2Z(P)+m(P,P)$. For the abscissa, the same tangent gives

$$
x(2P)=m(P,P)^2-2x(P)
=\frac{x(P)(x(P)^3-8b)}{4(x(P)^3+b)}.
$$

Put $A_d(P)=U_{dQ}(dP)$ and use $\partial_Q f(P)=f(P+Q)-f(P)$.
Then $\partial_Q A_d(P)=x(dP)$, so

$$
\boxed{\partial_Q(4A_2-A_1)(P)=
4x(2P)-x(P)=\frac{-9b\,x(P)}{x(P)^3+b}.}
$$

This determines the **increment** of the correction. The correction
itself is a sum along the walk. At $P=4Q$ it is $4\cdot67-11=20$
modulo 79.

There is a geometric interpretation over the splitting field. The three
nonzero two-torsion points are $T=(e,0)$ for $e^3=-b$. From the group law,

$$
x(P+T)=e+\frac{3e^2}{x(P)-e}.
$$

Summing over the three roots gives precisely $-9b x/(x^3+b)$, using
$\sum e=0$ and $\sum 1/(x-e)=3x^2/(x^3+b)$. At $P=O$ the sum
is zero. The individual points are absent from the rational cycle of
odd order. Their combined contribution is defined over the base field.

The toolkit also has $\tau=1-\phi$. For
$A_\tau(P)=U_{\tau Q}(\tau P)$ its coordinate formula gives

$$
\partial_Q\big((1-\beta)^2 A_\tau-A_1\big)(P)=4b/x(P)^2
$$

on affine inputs, with zero increment at $O$. The two nonidentity
kernel points $(0,\pm\sqrt b)$ contribute exactly this sum of translated
abscissae. Neither lies on the rational cycle because $N$ is prime to 3.
Both kernel identities were tested at every point.

## 3. Returning through CM

Let $r$ be the first positive exponent with
$2^r=\pm\lambda^k\pmod N$. Then $A_{2^r}=\beta^k A_1$.
On the marked curve

$$
2^8=62=-35\pmod{97},\quad [256]=-\phi
\quad\text{on the rational group}.
$$

This equality does not extend to the algebraic curve over an algebraic
closure. For $P=4Q$, successive transported values from level zero to
eight are

$$
11,67,4,16,8,13,45,76,52.
$$

Let $D_i=4A_{2^{i+1}}-A_{2^i}$. The individual scale corrections telescope.

$$
\boxed{\sum_{i=0}^{r-1}4^iD_i=(4^r\beta^k-1)U_Q.}
$$

At $4Q$ the left side is 38 and the factor is 25, giving $38/25=11$
in the field. The factor vanished on $(p,b,N)=(7,3,13)$, where the
identity becomes a dependence among corrections. The factor was invertible
on the other 20 control models. Even when invertible, computing the
increments of $D_i$ from coordinates does not give $D_i(P)$ itself.

Iterating the even/odd split offers a second view. For $d=2^r$,

$$
U_Q(dP)=\sum_{i=0}^{d-1} A_d(P+[i/d]Q).
$$

The offsets use the inverse of $d$ modulo $N$. The constant vanishes
because $U_{dQ}(dQ-S)=-U_{dQ}(S)$. Every complete set of $N$ offsets
also sums to zero by this reflection. The marked return reduces 256
terms to 62, or to the negative of the complementary 35. This is a
distribution relation involving unknown shifted values.

## 4. Resolving the fixed-step symmetry

Use $B(P)=2U_Q(P)+x(P)$, so $B(-P)=-B(P)$. Resolve its three CM
components over the field by

$$
B_k(P)=\frac13\sum_{j=0}^2\beta^{-kj} B(\phi^jP),\qquad k=0,1,2.
$$

They sum to $B$ and $B_k(\phi P)=\beta^k B_k(P)$. At $4Q$ their
values are $23,16,22$, summing to $61=2\cdot11+39$. Because
$[256]=-\phi$ on this cycle, each obeys

$$
B_k(256P)=-\beta^k B_k(P).
$$

Consequently the fixed-step doubling sequence has three separate
eight-level recurrences. Its first return up to sign is $2^{24}=-1$
modulo 97. Each component has rank eight before its return.

For the rank checks, form columns by evaluating each function on all
$N$ inputs and reduce over $\mathbb F_p$. With $s$ the first positive
exponent for which $2^s=\pm1\pmod N$, the results were

| Model $(p,b,N)$ | Transported rank / $r$ | Fixed-step centered rank / $s$ |
|---|---:|---:|
| $(79,3,97)$ | 8 / 8 | 24 / 24 |
| $(31,3,43)$ | 7 / 7 | 7 / 7 |
| $(67,32,79)$ | 13 / 13 | 39 / 39 |
| $(199,3,211)$ | 35 / 35 | 105 / 105 |

All 21 models from note 98, including the marked curve, attained both
bounds. Thus no earlier constant-coefficient linear recurrence holds
for those columns on those samples. The return length depends on the
multiplicative order of 2, with no polylogarithmic guarantee here.

## 5. Can a local rational correction complete a doubling formula?

Suppose $A_2(P)=cU_Q(P)+R(P)$ for a constant $c$ and a rational function
$R$ of the point coordinates fitting all affine inputs. Then on the
$N-2$ samples with $P,P+Q$ affine,

$$
R(P+Q)-R(P)=x(2P)-c x(P).
$$

This cannot be an identity of rational functions. Sum over the $N$
translates by $Q$. The left side telescopes. At a nonzero geometric
two-torsion point $T$, only the unshifted $x(2P)$ has a pole, because
$2jQ\ne O$ for $0<j<N$ and $T$ is outside the marked group. Its
double pole survives for every $c$.

The nonzero defect therefore has at least $N-2$ zeros. If $R$ has
total pole degree $D$, the defect has pole degree at most $2D+8$,
since $x(2P)$ has four double poles including $O$. Thus
$D\ge\lceil(N-10)/2\rceil$, at least 44 on the marked example.
With a separate valid formula at $O$ this affine bound still applies.

This rules out a fixed low-degree rational update of that form. It is
not a lower bound on circuit cost. The experiments and the proof leave
open a high-degree short circuit, a nonlinear recurrence or a larger
state with a genuinely local update.
