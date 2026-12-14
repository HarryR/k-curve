# Multiplication on the two arithmetic extensions together

[Toolkit](../draft/jet_algebra.py) · [Tests](169_code/product.py) ·
[Lowering](168_jet-lowering.md) · [Witt carry](166_witt-carry.md) ·
[Frobenius phases](163_harmonic-calibration.md)

The paired jets admit a commutative product distributing over their
actual point addition. Multiplication by a marked address is exactly
the paired CM action. The same product also works with a second,
Witt-corrected addition for retaining the next digit of a command.
Only the original addition always lowers to ordinary point addition.

## Why keep both extensions?

Write $M=pq$. One extension alone has cyclic additive group of order
$M$. A distributive product with a chosen identity $e$ must have
$([i]e)([j]e)=[ij]e$. Indeed bilinearity forces this formula and $e$
must generate the group, since the order of $e$ annihilates every
element. This describes the ring abstractly. Its evaluation on two
arbitrary points would require a way to implement the product of their
labels in the point representation.

Instead use the full $M^2$ states of the two extensions. Split an
arbitrary pair as in note 168:
$$
X=((P,a),(R,k)),\quad x=(k,a)\in A=\mathbb F_q\times\mathbb F_p,
\quad V=(P,R)\in N=E(\mathbb F_p)\times F(\mathbb F_q).
$$
The reversal matters. The inner tangent scales the outer point and
the outer tangent scales the inner point. Write $xV=([k]P,[a]R)$.
The two tangent digits are read by splitting. The points can be
arbitrary and we never need their scalar labels.

## A product without marks, and its marked form

The classical [Nagata idealization or trivial ring extension](https://www.mat.uniroma3.it/users/fontana/documents/da-fo-jaa-v2.pdf#page=4)
uses the module action above. Choose $G=(O,O)$ for the unmarked
product, or the existing pair of marks for the default product. In
coordinates $(x,U)$ with $U=V-xG$, set
$$
\boxed{(x,U)(y,V')=(xy,xV'+yU).}
$$
The identity in these coordinates is $(1,0)$. In lowered coordinates
the product of states with points $V,W$ lowers to
$xW+yV-xyG$. The change of coordinates is additive, so this distributes
over `JetCover.add`. Associativity follows by expanding the residual
of three factors to $xyZ+yzU+zxV'$. The zero-digit states have
square-zero product with one another. This is an imposed algebraic
structure using the splitting, not coordinatewise multiplication on a
Weierstrass curve.

In particular the unmarked identity is two formal jets of digit 1.
The marked identity is `J.from_address(Eis(1))`. Choosing marks
changes the identity and product by an additive change of coordinates.
Unit tangent digits use the invariant differential of note 168.
Multiplication alone does not privilege any pair of marks.

With $G$ marked, $e(z)=\texttt{J.from_address}(z)$ has residual zero.
It follows that
$$
e(z)e(w)=e(zw),\quad e(z)+e(w)=e(z+w),\quad e(z)X=z\cdot X
$$
where the last action is precisely `J.act(z,X)`, including on
independently selected affine points and formal jets. In particular
$e(\pi),e(1-\pi)$ are complementary idempotents and $e(2\pi-1)$
is an involution. By contrast `J.lift(points)` has zero tangent digits.
The product of two such canonical lifts is zero. A lift of an affine
pair supplies no hidden numerical multiplier.

## Powers and the additive displacement of a unit

For positive $n$, or any integer $n$ when $x$ is invertible,
$$
(x,U)^n=(x^n,nx^{n-1}U).
$$
A unit requires both scalar digits nonzero. Its normalized residual
$D(X)=x^{-1}U$ satisfies $D(XY)=D(X)+D(Y)$. Thus the units split as
$A^\times\times N$ with order $(q-1)(p-1)qp$. The marked address
units of note 150 have $D=0$. The residual counts motion in the
**point pair**. Reading its scalar coordinates remains a separate problem.

## The same product retains the depth-two Frobenius phase

On either component use $m=q,p$ and evaluate the exact common command
modulo $m^2$ at the lifted root from note 163. Write its evaluation as
$$
z=T(x)+(f-1)c(z),\qquad f-1=mu,\qquad
c(z)=u^{-1}(z-T(x))/m\bmod m.
$$
Here $x=z\bmod m$ and $c(z)$ exists even for a nonunit. Multiplying
two expansions kills the quadratic term modulo $m^2$, giving
$c(zw)=x c(w)+y c(z)$. Therefore `A.from_command(z)` can store the
two coefficients as the residual $c(z)G_{marks}$, using the cover
marks even when the unmarked product is selected. This encoding
preserves multiplication. For a unit $c(z)=xJ_2(z)$, so
`log_residual` returns the two Frobenius exponents applied to the marks.

There is an exact obstruction to preserving ordinary addition:
$$
c(z+w)=c(z)+c(w)+K_2(x,y).
$$
The final term is the calibrated Witt carry of note 166. Define
`A.witt_add(X,Y)` to add the ordinary jets and then add the zero-digit
lift of $K_2(x,y)G_{marks}$, component by component. This changes the
lowered point whenever the correction is nonzero. It is an explicit
alternative to `J.add`.

Why is this a ring on all states? Each coordinate $z\bmod m^2$
corresponds bijectively to $(x,c)$ and every residual point is uniquely
a multiple of its mark. The two prime-square evaluations are jointly
surjective even on integer commands by CRT. Thus transporting addition
and multiplication from $\mathbb Z/M^2$ proves the laws. Ordinary
jet addition has characteristic $M$, while corrected addition has
characteristic $M^2$. No unital identification can preserve both.

## A numerical check on 97/79

For $H=6+3\omega$ the labels are $(14,13)$ and $H^2$ has labels
$(2,11)$. The product of marked addresses lowers to
$((78,9),(38,13))$. For the phase-retaining command $H$ the normalized
residual is $([54]G_E,[45]G_F)=((4,64),(89,50))$.
With $L=\pi(\pi-1)$, $e(L)=0$ while the depth-two command $L$ is the
zero-digit lift of the marks. Its square vanishes. This is the
invisible step of note 160 expressed as a square-zero element.

```python
from draft import Eis, JetAlgebra, JetCover, SeededWalk

C = SeededWalk(3).cover
J = JetCover(C)
A = JetAlgebra(J)
H = Eis(6, 3)
X = J.from_address(H)
assert A.product(X, X) == J.from_address(H**2)
assert A.product(X, J.lift(C.marks)) == J.lift(C.points(H))
Y = A.from_command(H)
assert A.power(Y, 2) == A.from_command(H**2)
assert A.log_residual(Y) == ((4, 64), (89, 50))
assert J.add(A.one, A.one) == J.from_address(Eis(2))
assert A.witt_add(A.one, A.one) == A.from_command(Eis(2))
assert A.from_command(Eis(2)) != J.from_address(Eis(2))
```

Run `python3 -Werror -m notes.169_code.product`. Each marked element
of the 91- and 7663-element grids is checked against its square, $H$,
reflection and action on a state with nonzero residual. Additional
ring identities and command tests use both choices of identity on
both toy pairs and the four named k1 parameter pairs. Tests use supplied
commands and points. Products take a constant number of jet splits,
joins and base scalar multiplications, logarithmic in the primes in
group operations. They use no table or inversion of a point label.
