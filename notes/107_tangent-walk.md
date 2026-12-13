# Unrolling the point walk with a transported tangent vector

Run `python3 -Werror -m notes.107_code.tangent_walk` from the repository
root for the [coordinate and derivative checks](107_code/tangent_walk.py).
Use `--example` for the marked returns.

## Which state returns?

Use the [alternating walk](105_doubling-orbits.md) on $y^2=x^3+3$ over
$\mathbb F_{79}$. Start at $R=(50,5)$ and apply $H=3(1-\phi^2)$ with
$\phi(x,y)=(55x,y)$. Its action on the 97 rational points is $[14]$,
so the nonidentity points form a cycle of length 96. The lifted time
coordinate is an integer $n$. Advancing it by a fixed amount is a
translation on that line.

The [orbit sign](106_retained-geometry.md) gives the parity of $n$
relative to the starting orbit. Doubling skips every other vertex.
On this marked walk the tangent projection $c=1-9/y^2$ already determines
that parity, since all six lifts of a given $c$ differ by multiples of
16 steps. These different ambiguities should be kept separate.

| Observation | First return in $H$ steps | What is discarded |
|---|---:|---|
| $c$ | 16 | Six choices of signed point per projection |
| $x$ | 48 | The two choices $P,-P$ |
| $(x,y)$ or $(c,d)$ | 96 | Repeated visits to the same point |
| A specific point and transported vector below | 1248 | Repeated circuits of this larger state |

For instance $X_{48}=(50,74)=-R$. That is the other sheet over $x=50$.
At $X_{96}=R$ the tangent slope and the [local orientation](101_tangent-cover.md)
$d=-2y/x^2$ both return. A tangent line is determined by the point.

## Distinguishing maps that agree on rational points

A chosen tangent **vector** carries an extra scalar. Write the first-order
variation of an affine point $X=(x,y)$ as

$$
X+\varepsilon V,\qquad
\varepsilon^2=0,\qquad V=a(2y,3x^2).
$$

The linearized equation $2y\,\delta y=3x^2\,\delta x$ holds. The invariant
differential $\omega=dx/(2y)$ measures the vector as $\omega(V)=a$.
All affine rational points in this example have nonzero $y$. At the
identity one uses the regular extension of $\omega$.

Translation invariance of $\omega$ gives the differential of addition
in these coordinates. Varying the first input contributes its coefficient
and varying the second contributes its own. Thus the lifted group law is

$$
(X,a)+(Y,b)=(X+Y,a+b).
$$

For an endomorphism $F$, define $m_F$ by $F^*\omega=m_F\omega$.
Then $m_{F+G}=m_F+m_G$ and $m_{F\circ G}=m_F m_G$.
The lifted map sends $(X,a)$ to $(FX,m_F a)$. In particular $m_{[k]}=k$
in the field and $m_\phi=55$ by direct differentiation.

| Map | Scalar on the rational points, modulo 97 | Multiplier of $a$, modulo 79 |
|---|---:|---:|
| $\phi$ | 35 | 55 |
| $H=3(1-\phi^2)$ | 14 | 13 |
| $[14]$ | 14 | 14 |
| $H^2$ | 2 | 11 |
| $[2]$ | 2 | 2 |

Here $3(1-55^2)=13\bmod79$. Consequently $H$ is a square root of
doubling on this finite point set only. Replacing a pair of $H$ steps
by a doubling changes the vector transported through the pair.

Start with $a_0=1$, so $V_0=(10,74)$. Both $H^2$ and $[2]$ arrive at
$(78,9)$, but their vectors there are respectively $(40,33)$ and
$(36,6)$. They span the same tangent line. The difference is in the
transported scale. Neither the initial scale nor the choice of the
endomorphism realizing the point permutation comes from the endpoint.

## Thirteen visits over one signed point

For the chosen $H$ lift the state is

$$
X_n=[14^n]R,\qquad a_n=13^n\bmod79.
$$

The two periods are 96 and 39. One complete point circuit multiplies
the tangent scalar by $13^{96}=10\bmod79$, of order 13. Thus **on
this orbit** there are 13 different vectors over each point before the
pair repeats. The entire tangent space at any one point has 79 vectors.
Choosing $a_0=0$ instead gives period 96.

| $n$ | $X_n$ | $(c,d)$ | $a_n$ |
|---:|---|---|---:|
| 0 | $(50,5)$ | $(67,6)$ | 1 |
| 16 | $(64,74)$ | $(67,65)$ | 44 |
| 48 | $(50,74)$ | $(67,73)$ | 22 |
| 96 | $(50,5)$ | $(67,6)$ | 10 |
| 192 | $(50,5)$ | $(67,6)$ | 21 |
| 624 | $(50,74)$ | $(67,73)$ | 1 |
| 1248 | $(50,5)$ | $(67,6)$ | 1 |

The phases are coupled. The accessible pairs of indices modulo 96 and
39 agree modulo their gcd, three. Their joint period is
$\operatorname{lcm}(96,39)=1248$.

## A flat torus and its drawing

A phase diagram for the lifted orbit uses two angles measured in turns

$$
n\longmapsto \left(\frac{n}{96},\frac{n}{39}\right)\bmod1.
$$

This is a straight line on the universal cover $\mathbb R^2$. With
$t=n/1248$ its direction on the flat torus is $(13,32)$. A familiar
three-dimensional drawing sends angles $u,v$ in radians to
$((1+r\cos v)\cos u,(1+r\cos v)\sin u,r\sin v)$ for $0<r<1$.
The drawing bends the line. It need not preserve geodesics for the
metric of the embedded surface. The smooth interpolation is a choice
for display. The proven statements concern integer samples.

The other views use $(n/48,n/96)$ for the double cover of $x$ and
$(n/16,n/96)$ for the six sheets over $c$. Angles index visits, not
the numerical sizes of field elements. Each view uses an already
marked starting point and step. Obtaining a phase from an arbitrary
point is a separate inverse problem.

## Which motion is being unrolled?

The rule for a fixed translation $X\mapsto X+Q$ is $a\mapsto a$.
The extra 13-fold return belongs to $H$. Assigning the step its own
variation $b$ instead gives $a_n=a_0+nb$ for repeated addition of
$(Q,b)$. This measures sensitivity to changing the step and requires
extra data. It cannot be inferred from the ordinary points alone.

The checks differentiate the affine secant and tangent formulas directly
on every one of the $96\cdot79$ affine point/vector pairs for the four
maps $H,[14],H^2,[2]$. They also check 282 variations of addition where
the secant formula applies and all 1248 states of the marked lift.
