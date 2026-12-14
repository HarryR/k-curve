# Calibrating a CM command by Frobenius

[Toolkit](../draft/cm_lift.py) · [Checks](160_code/calibration.py) ·
[Invisible rotations](159_rotation-kernel.md) · [Paired action](110_companion-curves.md)

The choice of an **exact Eisenstein command** fixes the extra
displacement. A pair of reduced multipliers does not. The common
period itself supplies an intrinsic unit for the measurement.

## One invisible step is Frobenius on both fibres

Use the paired orientation of note 110. Write $\pi=\pi_E$,
$\rho=\pi-1$, $q=N(\rho)$, $p=N(\pi)$ and $L=\pi\rho$.
The command $\alpha$ acts as $\alpha$ on $E$ and $\bar\alpha$
on $F$, whose Frobenius is $\pi_F=1-\bar\pi$. Put
$\sigma=\pi_F-1=-\bar\pi$. Then
$$
L=\rho+\rho^2,\qquad \bar L=\sigma+\sigma^2.
$$
Consequently the paired command $1+L$ is identity on both base
groups and exactly Frobenius on $E[\rho^2]$ and $F[\sigma^2]$.

These are cyclic groups of orders $q^2$ and $p^2$ respectively.
For example, the separable endomorphism $\rho$ has degree $q$ and
kernel $E(\mathbb F_p)$. On $E[\rho^2]$, multiplication by $q$
is $\bar\rho\rho$ with $\bar\rho$ invertible there. Thus the kernel
of $[q]$ has size $q$ and the group is cyclic. This is one direction
of prime-square torsion, not the whole group $E[q^2]$.

Take a nonzero point $P$ and any $Q$ with $\rho Q=P$. Then
$$
\boxed{\operatorname{Fr}_E^j Q=Q+[j]P.}
$$
Indeed $\operatorname{Fr}_E Q=Q+P$ and $P$ is fixed. All $q$ lifts
are visited. The companion has the same law with $p$ visits.
So the first invisible layer in note 159 has a geometric realization:
one step is well defined, but the fibre has no preferred starting point.
The projection here is $\operatorname{Fr}-1$, not ordinary point doubling.

## Split the supplied command

In the outer coordinate lift $\lambda$ to the root of $X^2+X+1$
modulo $q^2$ that reduces to $\lambda$. One Newton step suffices.
Likewise lift $\beta$ modulo $p^2$ in the common orientation.
Write $\ell$ for either prime, $x$ for the corresponding evaluation of
$\alpha$, and $s$ for the evaluation of $L$. Each $s$ is divisible
by $\ell$ exactly once. If $x$ is a unit, write
$$
x=T(1+js)\pmod{\ell^2},\qquad
T=x^\ell,\qquad
j=\frac{x^{1-\ell}-1}{\ell}\left(\frac{s}{\ell}\right)^{-1}
\bmod\ell .
$$
Reduce the numerator modulo $\ell^2$ before exact division.
$T$ is the Teichmüller lift of the visible scalar. The two components
$j$ count Frobenius steps. On the actual fibre the result of the command
is $[T]\operatorname{Fr}^jQ$. Shifts add under composition and negate
under inversion.

This specifies the command modulo $L^2$. The rational rotation
$\alpha/\bar\alpha$ would generally give different multipliers.
`CMLift.rotation` instead constructs a representative agreeing with
the command at both prime squares. To convert $j$ to note 159's
slope coordinate $k$, solve $kM(1+2\omega)=jL$ at each prime square,
where $M=qp$. The two coordinates use different units.

## What is forced by the geometry?

CM units have zero shift. With $\tau=1-\omega$ and $H=6+3\omega$,
the exact equations $\tau^2=-3\omega$ and $H=\omega\tau^3$ give
$$
j(\tau)=j(3)/2,\qquad j(H)=3j(3)/2=j(\bar H)
$$
on both sides. The two conjugate commands differ by a unit.
For the original 97/79 pair the split is

| Command | Base multipliers | Frobenius steps |
|---|---|---|
| $[2]$ | (2, 2) | (16, 72) |
| $[3]$ | (3, 3) | (36, 30) |
| $\tau$ | (63, 25) | (18, 15) |
| $H$ | (14, 13) | (54, 45) |
| $\bar H$ | (92, 75) | (54, 45) |
| $H^2$ | (2, 11) | (11, 11) |
| $H^{98}$ | (2, 31) | (54, 65) |
| $H(1+L)$ | (14, 13) | (55, 46) |

The original coincidence $H^2G=[2]G$ now has a numerical offset.
For any $\rho Q=G$, the outer lifted images differ by
$[2(11-16)]G=[-10]G$. A full paired return $H^{1248}$ has shifts
$(74,70)$, even though both visible multipliers are one.

```python
from draft import Eis, SeededWalk
from draft.cm_lift import CMLift

frame = CMLift(SeededWalk(3).cover.pair.curve)
H = Eis(6, 3)
assert frame.split(H) == ((14, 13), (54, 45))
assert frame.residues(H) == (4961, 5148)
assert frame.rotation(H).layer(frame.curve) == 3524
```

## Calibration versus unknown endpoints

**Known repeated command.** If the retained command residue is
$\alpha^n$ and $j(\alpha)$ is a unit on both sides, divide the two
recorded shifts by the two step shifts and combine by CRT. This
gives $n\bmod qp$. The marks need no fitted counter. The tests
verify nonzero shifts for $2,\tau,H$ on the toy and all four
named pairs. The input must include the lift or its numerical
residue. An extension point difference $[j]P$ is not itself the
integer $j$.

**Base endpoints and tangents.** Replacing $\alpha$ by
$\alpha(1+tL)$ leaves its action on every base point and its
tangent multipliers unchanged on both curves. Indeed the change
vanishes modulo both $\rho$ and $\pi$. Yet it adds $(t\bmod q,t\bmod p)$
to the shifts. This realizes all $qp$ alternatives. A deterministic
rule based on the finite multipliers that is multiplicative on
each side independently can only add zero shift, since a homomorphism
$\mathbb F_\ell^\times\to(\mathbb F_\ell,+)$ has trivial image.
The corresponding section is precisely the Teichmüller section.

**Unknown scalar.** Given only $P=[k]G$, the base label is unique
modulo $q$. Even restricting to the integer commands $1,\dots,96$
on the toy, their outer shifts have just 61 distinct values.
Both 1 and 53 have shift zero. This rules out using that shift alone
as a unique scalar label, even if supplied. It does not give a lower
bound for all methods of reading the point.

**Addition.** There is no additive choice of one lift above every
point. A lift of $G$ has order $q^2$, so adding it $q$ times gives
a nonzero carry in the kernel. More generally if
$[a]G+[b]R=Y$, the residual
$\tilde Y-[a]\tilde G-[b]\tilde R$ of chosen lifts belongs to
$E[\rho]$. Changing just $\tilde Y$ sweeps that whole group without
changing the base relation. A construction retaining the lifts
can track this residual. An arbitrary section imposes its own carry.

## Checks and cost

Run `python3 -Werror -m notes.160_code.calibration`. The direct
point checks use $E_6/\mathbb F_{13}$ of order 7 and
$E_3/\mathbb F_7$ of order 13. The script builds primitive lifts
in degrees 7 and 13, checks every Frobenius visit, compares the CM
action with the split formula and verifies the full range of addition
residuals. The 97/79 checks enumerate all 7663 hidden shifts.
The named curves use only modular arithmetic on known commands.

A symbolic split costs $O(\log p+\log q)$ modular multiplications
and a constant number of inversions on prime-square residues after
reducing the command. In contrast the orbit formula proves a lift
over a nonzero outer point has exact field degree $q$, and similarly
$p$ on the companion. Explicit dense extension coordinates at those
degrees are impractical on the named curves. The economical object
to retain during a construction is the prime-square action or the
two numerical shifts.
