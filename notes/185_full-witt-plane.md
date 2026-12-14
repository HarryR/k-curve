# The full two-dimensional Witt plane

[Toolkit](../draft/full_witt_plane.py) · [Checks](185_code/full.py) ·
[One extended direction](184_plane-witt.md) · [Scalar plane](182_scalar-plane.md)

At order 97, the shear $(t,e)↦(t,e+t)$ takes $(1,0)$ back to itself
after 97 steps. At depth two it takes $(1,0)$ to $(1,97)$ in lifted
quotient coordinates. The visible coordinate stays fixed throughout.
Extending both axes restores this additive shear while preserving a
record of its circuit.

## Two coordinates and a projection

Take $R=W_h(\mathbb F_N)≃ℤ/N^hℤ$ in the prime-field realization of
[note 166](166_witt-carry.md). Let $T$ be the Teichmüller section.
A state $(S,E)∈R^2$ reduces to $(s,e)$ and the base projection is
$t=s-de$. Choose a slope $D≡d\pmod N$. The default is $D=T(d)$.
The adapted basis and inverse are

$$U=S-DE,\qquad (U,E)↦(U+DE,E).$$

This is an invertible change of coordinates over the full ring. Projection
is exactly additive and commutes with reduction. Each $U$ still has
$N^h$ preimages. Retaining just $t$ leaves $N^{2h-1}$ possible full
states. Forgetting the upper digits of $U$ while retaining all of $E$
gives precisely the additive state of note 184.

## Where the two carries go

Write $S=T(s)+Nk_s$ and $E=T(e)+Nk_e$. On addition of two states
the two tails receive the respective carries $C(s,s')$ and $C(e,e')$
from note 184. Write $D=T(d)+Nδ$. With $U=T(t)+Nk_t$ we get

$$k_t=k_s-T(d)k_e-C(t,de)-δE\pmod{N^{h-1}}.$$

This follows by substitution using $T(d)T(e)=T(de)$. For the default
slope the third term is precisely the earlier projection defect.
In the adapted basis the two independent carries are $C(t,t')$ and
$C(e,e')$. Setting both original tails to zero generally induces a
visible tail. Setting both adapted tails to zero gives $U=T(t)$ and
$S=T(t)+DT(e)$. Neither choice makes the finite-plane section additive.

## Restoring the shears

A descending base linear map has adapted matrix
$\left(\begin{smallmatrix}a&0\\g&b\end{smallmatrix}\right)$.
Choose any lifts $A,G,B$ of these three entries. The full action

$$U'=AU+c,\qquad E'=GU+BE+j$$

descends to the first coordinate exactly. It is invertible when
$a,b≠0$. Conversely, a linear map descends precisely when its upper
right adapted entry vanishes in $R$, since $E$ can vary freely.
All $N^3$ descending base linear parts admit lifts. The one-tail
construction allowed only $N^2$ because a map from an order-$N$
coordinate could only reach multiples of $N^{h-1}$ in the second
coordinate. Now both coordinates have the same exponent.

There are $N^{3(h-1)}$ descending linear lifts of each descending
base matrix at a fixed slope. The toolkit chooses Teichmüller entries
in the adapted basis and conjugates back. This choice respects
truncation for compatible slopes. Applying the section to a composite
can differ from composing the chosen lifts, since $T$ does not preserve
addition. Compose retained maps at full precision to preserve the path.

### Example over the order-97 plane

Use $d=3$, $h=2$, $D=2040$ and modulus 9409. In the original basis
the base shear is

$$M=\begin{pmatrix}4&-9\\1&-2\end{pmatrix}.$$

Lifting its raw entries individually sends the kernel vector $(D,1)$
to a vector with projection 3104, which is $32·97$. The error vanishes
upon lowering. Lifting in adapted coordinates instead gives

$$\widetilde M=\begin{pmatrix}1+D&-D^2\\1&1-D\end{pmatrix}
=\begin{pmatrix}2041&6587\\1&7370\end{pmatrix}\pmod{9409}.$$

The kernel vector is fixed. After $k$ steps the adapted state is
$(U,E+kU)$. For a unit $U$ the period is exactly $N^h$. At $U=1$
the 97th iterate has second Witt digits $(0,1)$ starting from zero.
Lifting the identity obtained after reducing those 97 steps would
erase this displacement.

## Two retained projections and the calibration limit

Suppose we observe the **same raw state** at slopes $D,D'$ with
readings $U,U'$. Then

$$U-U'=(D'-D)E.$$

Put $m=N^h$ and $g=\gcd(D'-D,m)$. The readings are compatible exactly
when $g$ divides their difference. Dividing by $g$ then determines
$E$ modulo $m/g$. Distinct base slopes give full precision. Slopes
agreeing through $j$ digits and differing at the next leave $j$ digits
of $E$ undetermined. Identical slopes give no new constraint.

For $U=7,E=98$ in the same order-97 example, changing the slope by
97 gives $U'=9319$. Both readings reduce to 7. Their difference
determines $E≡1\pmod{97}$, leaving all 97 possibilities for its next
digit. The first differing slope digit thus controls exactly how much
information these two readings can provide.

A passive recalibration adjusts $S$ by $(D'-D)E$ and leaves $U$
unchanged. It cannot supply that second observation. In particular,
an affine endpoint gives neither the higher readings nor a procedure
for obtaining them. This calculation concerns supplied numerical
projections of a retained state.

## Implementation and checks

Run `python3 -Werror -m notes.185_code.full`. At order 7 the tests
exhaust 2,401 base linear parts. Of the 343 descending ones, 49 admit
the one-tail lift, 175 happen to descend under raw entrywise
Teichmüller lifting at depth two, and all 343 descend using the
adapted construction. The checks sample states indexed by every base
pair at depth two on both small pairs. They test depths two through
four and slope differences of every valuation on both sides of all
four named k1 pairs.

The level-two jet test uses **two independent registers** of note 183,
one for each of $U,E$. Jet addition implements the shear by adding
the first register to the second. A single paired jet at depth two
has order-$N$ primary component of size $N^3$, too small to store the
$N^4$ states of the full plane injectively by an additive map.
Greater depths are scalar calculations. Arithmetic in the retained
basis uses a constant number of ring operations per map. The chosen
section uses modular powers on $O(h\log N)$-bit integers. The exhaustive
loops serve only as small-order checks.
