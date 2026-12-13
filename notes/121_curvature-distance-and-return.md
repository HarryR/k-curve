# Curvature, distance and the time to reach the origin

[Note 120](120_exact-phase.md) asks for a sixfold invariant reading
$H$ with $H(0)=0$ and $\Delta H=6$ modulo the number of sites.
Here $\Delta$ sums the six neighbours and subtracts six times the
central value. We take one lattice step in each unit direction.

Two geometric quantities pass. The **oriented sixth power** works
given a lifted address. The **negative mean time to hit the origin**
works on the marked addition graph itself. The latter requires a
global calculation. [Run the experiment](121_code/potential.py) with
`python3 -Werror -m notes.121_code.potential`.

## 1. What can a local surface measurement know?

The three-phase embedding of [note 115](115_nested-tori.md) is
homogeneous. Translating by $(s_0,t_0)$ rotates its three circular
planes by $s_0,t_0,s_0-t_0$ turns. This ambient isometry takes every
point, its tangent plane and its entire local surface patch to the
corresponding data at the translated point. Intrinsic curvature is
zero. Scalar extrinsic curvature invariants are constant. Nesting
several copies at fixed scales preserves the common translation
symmetry, including their radial separations.

So any measurement unchanged under those simultaneous rotations has
Laplacian zero. A marked direction, a second point, or the origin
breaks the symmetry. The components of a normal in a fixed ambient
basis can carry phase because that basis supplies an external reference.

## 2. Distance to a marked origin

On the unrolled lattice put $D(z)=|z|^2$. The six units sum to zero
and each has norm one, hence $\Delta D=6$ exactly. On the torus of
period $L$, choose the shortest representative $z$ and reduce every
neighbour to the same central hexagon. The cost of this operation is

$$
6-\Delta D(z)=\sum_{u\in\mu_6}
\big(|z+u|^2-|(z+u)\bmod L|^2\big).
$$

Each summand is nonnegative. Summing the defect over all $M=|L|^2$
sites gives $6M$ since the Laplacian sums to zero. The defect is
concentrated where an edge crosses a face.

| Grid | Sites with $\Delta D=6$ | Sites failing even modulo $M$ |
|---|---:|---:|
| Source, 97 | 61 | 36 |
| Companion, 79 | 49 | 30 |
| Common cover, 7,663 | 7,357 | 306 |

For the source point $(25,67)$ take $z=-5-5\omega$. Its six raw squared
neighbour distances are $21,21,36,31,31,16$. Centering gives
$21,21,19,19,28,16$. The total loss is 32, so the Laplacian becomes
$6-32=-26$. On the common cover the very same lift is well inside
the larger cell. The equation holds there but fails elsewhere.

**No function of shortest radius alone works on these grids.** Take
$z_1=1+3\omega$ and $z_2=2+3\omega$. Both have squared length 7 and
$z_2=-\bar z_1$. They differ by reflection. On the source they have
labels 9 and 10 and require $H=75$ and $27$. On the common cover
they require 1918 and 5459. Even a nonlinear rescaling of radius loses
that distinction.

## 3. Which part of the angle survives?

The plane also admits the complex polynomial $Z(z)=z^6$. The six
rotations cancel every intermediate term in its binomial expansion,
giving $\Delta Z=6$. Thus $z^6-|z|^2$ is discrete harmonic on the
unrolled plane. In polar coordinates $Z=r^6 e^{6i\theta}$.
Turning by a sixth of a turn preserves it. Reflection conjugates it.

On changing lifts $z\mapsto z+Lu$, the difference in sixth powers
is divisible by $L$. This gives an exact periodic quantity in
$\mathbb Z[\omega]/(L)$. For $L=47-54\omega$ we read $\omega$ as
4400 modulo 7663. In particular the two visits of note 120 give

| Address | Ordinary sixth power | Residue modulo 7,663 |
|---|---:|---:|
| $6+3\omega$ | $-19683$ | 3306 |
| $-5-5\omega$ | $15625$ | 299 |

This formula assumes the marked lattice address is available. Can we
substitute the affine coordinates? On each curve take the centered
field lifts of $x,y,d=-2y/x^2$, together with their conjugates. Raise
each to the sixth power and read it modulo the group period. All six
are constant on each six-point orbit. Together with a constant they
have rank 7 over the group-order field on both examples. Appending
the required $H$ raises the rank to 8 in both cases. No affine
combination of these six measurements works. The test allows a free
choice at the identity.

## 4. A periodic potential from the walk itself

Start at $P$ and at each step choose one of the six marked directions
uniformly. Let $T(P)$ be the expected number of steps until the first
hit of the origin, with $T(0)=0$. The graph is finite and connected,
so these expectations are finite. Conditioning on the first step gives

$$
T(P)=1+\frac16\sum_{u\in\mu_6}T(P+uR)\qquad(P\ne0).
$$

The sum of a Laplacian is zero. Consequently the full rational equation is

$$
\Delta(-T)=6-6M\,\mathbf 1_{\{0\}}.
$$

The whole correction for periodicity sits at the origin. It disappears
modulo $M$, provided the denominators are units. For prime order the
invariant system with the origin fixed is invertible modulo $M$ by the
uniqueness proof in note 120. The same integer matrix over the rationals
therefore gives denominators prime to $M$. Uniqueness now gives

$$
\boxed{H(P)=-T(P)\pmod M.}
$$

| Point | Exact expected steps | $-T$ reduced in its group field |
|---|---:|---:|
| $(25,67)$ | $590173309728/3725378641$ | 8 modulo 97 |
| $(82,92)$ | $4330935534/34743409$ | 62 modulo 79 |

The fractions come from solving the equations on the coordinate
orbits. Their residues combine to 299 modulo 7663. The next section
shows that the walk aimed at the **single paired origin** on the
third torus gives this same residue directly.

## 5. Check the third torus independently

For the common cover $M=97\cdot79$ use the simultaneous directions
$U=\{\pm1,\pm4400,\pm3262\}$ in the winding of [note 118](118_one-relative-phase.md).
The prime-order uniqueness argument needs a check because $M$ is
composite. Let $q$ be either prime factor and $l=M/q$. Put

$$
F(X)=\sum_{u\in U} X^{u\bmod M}-6.
$$

The experiment computes, in both characteristics,

$$
\gcd(F(X),X^l-1)=X-1\qquad\text{over }\mathbb F_q.
$$

Here is why this suffices. The cyclic shift $S$ acts on $M$-periodic
sequences and $\Delta=F(S)$. In characteristic $q$,
$X^M-1=(X^l-1)^q$. The root 1 of $F$ has multiplicity exactly six.
In the expansion at $1+Y$ the coefficients through degree five vanish
by the unit sums, and the sixth is $6/6!$ modulo $q$. Thus the gcd
with $X^M-1$ is $(X-1)^6$. Bézout's identity gives
$\ker F(S)=\ker(S-1)^6$.

These sequences are polynomials in the index modulo $q$ of degree at
most five. The six independent monomials lie in the kernel, and the
order-six recurrence allows at most six free initial values. Invariance
under the six rotations leaves only constants. Grounding at the origin
removes that constant. As in note 120 the omitted row follows by summing.
This proves invertibility of the grounded invariant system in both
characteristics, so the rational hitting times reduce modulo $M$.
The candidate $h^6$ satisfies the same equations in each characteristic.
Hence for this third torus

$$
\boxed{-T_D(h)\equiv h^6\pmod{7663}.}
$$

In particular $h=984$ gives 299. We verified the polynomial criterion
for the eight curve pairings of note 115 and independently solved all
91 rational hitting times on a smaller $13\times7$ cover. The 7,663-site
result uses the polynomial proof. The sufficient criterion can fail
on other products. With $q=37$, $l=31$
and rotation 5 modulo 31 the gcd already has degree seven.

## What remains computationally

The two exact descriptions put the cost in different places. Taking a
sixth power needs an address. The mean hitting time needs the global
addition graph but uses no per-point scalar labels as input. Simulated
averages approximate a real expectation and do not give its exact
modular residue. The direct graph calculation still scales with the
number of sites. The new identity gives a geometric interpretation
and an independent test for a proposed local formula.
