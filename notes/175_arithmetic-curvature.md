# Which bends survive projection and a change of frame?

[Toolkit](../draft/jet_differences.py) · [Checks](175_code/differences.py) ·
[Straight starts](174_straight-lines.md) · [Harmonics](163_harmonic-calibration.md)

For the 97/79 example, observe multiplication by $H=6+3\omega$ once
per 1248 commands, starting at the mark. The base point appears fixed.
The level-two addresses advance at a constant nonzero rate. At level
three the second difference becomes visible. The same exact motion has
three different descriptions under projection.

Here a bend means a nonzero **second forward difference** in the
additive group. It measures a change of step with a chosen sampling
interval. It is not the curvature of a real embedding. Even a walk
lying wholly on the synchronized graph of note 174 can have a bend.

## The entire difference hierarchy

Let $z_{n+1}=az_n+b$ on the common Eisenstein address space with exact
commands and start, and $v=(a-1)z_0+b$. For stride $s>0$ put
$\Delta_s z_n=z_{n+s}-z_n$ and $S_s=1+a+\cdots+a^{s-1}$.
The first step evolves by multiplication by $a$. Summing $s$ steps
and taking successive differences gives, for $r\ge1$,
$$
\boxed{\Delta_s^r z_n=a^n v S_s(a^s-1)^{r-1}.}
$$
For $s=1$ this is just $a^nv(a-1)^{r-1}$. For $a=1$ the first
difference is $sb$ and all higher ones vanish. For $a\ne1$ and
$a^s=1$ the entire sampled sequence is constant. Neither case requires
division by a nonunit in a residue ring.

### First visibility without constructing high lifts

Use the two prime elements $\rho=\pi-1$ and $\pi$ of norms $q,p$.
For either, let $\nu$ count divisibility by that prime, with
$\nu(0)=\infty$. A difference with valuation $j$ vanishes through
level $j$ and appears at level $j+1$. For $a\ne1$ the first level is
$$
h_r=1+n\nu(a)+\nu(v)+r\nu(a^s-1)-\nu(a-1),
$$
using zero for the index term when $n=0$. This follows from
$(a-1)S_s=a^s-1$ in the exact Eisenstein ring. Exact zeros never
appear. A pair is visible as soon as either component is visible.

The spacing between consecutive finite levels is $\nu(a^s-1)$.
If this is positive, each higher difference needs more precision.
If zero, all nonzero orders at this index appear together. For
nonunit commands the index term can cause motion to disappear at a
fixed precision as the walk proceeds.

For unit stride the code divides small exact inputs by the selected
primes and combines the valuations. It never raises $a-1$ to the
difference order. For general stride, modular powering at successively
doubled precision finds the first nonzero remainder of $a^s-1$.
A root-of-unity check handles exact returns. Cost depends on the
precision needed for **that one power**, with $O(\log s)$ modular
products per precision, and on the input bit sizes. There is no claim
of a uniform bound on the valuation for arbitrary commands. The check
for order one million on $(1+L)z+1$ uses no million-level point lift.

## Two ways to make a bend disappear

The entries below give first visible levels in outer, inner order,
starting at address 1 and index zero. $L=\pi(\pi-1)$.

| Update | Stride | First difference | Second | Third | Fourth |
|---|---:|---|---|---|---|
| $Hz$ | 1 | (1,1) | (1,1) | (1,1) | (1,1) |
| $Hz$ | 96 | (2,1) | (3,1) | (4,1) | (5,1) |
| $Hz$ | 1248 | (2,2) | (3,3) | (4,4) | (5,5) |
| $(1+L)z+1$ | 1 | (1,1) | (2,2) | (3,3) | (4,4) |
| $(1+L)z+1$ | 97 | (2,1) | (4,2) | (6,3) | (8,4) |

At stride 1248 the actual level-two step is
$(8536,2528)=(97\cdot88,79\cdot32)$ modulo $(97^2,79^2)$.
The phase readings of note 160 are $(74,70)$ in Frobenius units.
Multiplying by the local units $(51,14)$ gives exactly $(88,32)$
modulo the respective primes. The observation agrees across both
calibrations.

The last row has a simple explanation. If $\nu(a-1)>0$ at an odd
split prime of norm $m$, then $\nu(a^s-1)=\nu(a-1)+v_m(s)$.
In the binomial expansion, powering by a unit leaves the leading
valuation unchanged and powering by $m$ increases it by one. Hence
sampling every 97 steps delays the outer difference of order $r$
by $r$ levels, leaving the inner levels unchanged.

For the translated command $(1+L)z+1$ at unit stride one can also
sum the Newton expansion directly:
$$
z_n=z_0+v\left(n+\binom n2 L+\binom n3 L^2+\cdots\right).
$$
Modulo $L^h$ terms beyond $\binom nh L^{h-1}$ vanish. These are
coefficients of a finite-difference expansion, so no factorial
inversions are needed.

## Reversal, reflection and calibration

* Projection is additive. Taking any difference then reducing gives
  the same result as reducing each point first.
* A fixed frame change $y_n=uz_n+c$ multiplies all positive-order
  differences by $u$. If $u$ is a unit on both components, the first
  visible levels are unchanged. A time-dependent frame can introduce
  additional differences.
* The corrected paired reflection of note 170 multiplies each
  difference by $(1,-1)$ at the chosen precision. Reversing the
  **sample order** instead gives
  $\Delta_s^r(z_{N-n})=(-1)^r(\Delta_s^r z)_{N-n-rs}$ at matching
  windows. Odd orders change sign and even orders retain it. Reversal
  also changes the order of the windows.

## What can three observed addresses determine?

At a fixed level $h$, take three consecutive marked address observations
$x,y,z$ in a local ring modulo $m^h$. If a repeated affine update fits,
the sampled multiplier $A$ satisfies
$$
A(y-x)=z-y\pmod{m^h}.
$$
Put $g=\gcd(y-x,m^h)$. A solution exists exactly when $g$ divides
$z-y$. If it does, cancel $g$ and invert the reduced first difference.
The result is a single class modulo $m^h/g$. Every such $A$ works
with the corresponding translation $y-Ax$. If both steps vanish the
modulus is 1, meaning no restriction.

For a true fixed recurrence this ambiguity persists for any number
of **later** observations at the same precision. All later steps are
multiples of the first, so the same alternatives agree on them. A
longer trace can still disprove the fixed-update hypothesis. Unit
rescaling cancels from the congruence, making the constraint independent
of the fixed affine frame. At stride $s$ this identifies a class of
$a^s$, without choosing an $s$th root.

For the 1248-step return the second-level digits identify the sampled
multiplier only as 1 modulo 97 and 1 modulo 79. The nonzero retained
step measures displacement while the missing next digit conceals its
change. Plain affine inputs permit taking point differences, but the
numeric congruence above uses the retained marked digits.

## Checks

```python
from draft import Eis, JetCover, SeededWalk, difference_levels, observed_multiplier

C = SeededWalk(3).cover
H = Eis(6, 3)
assert difference_levels(C, H, Eis(0), Eis(1), 2, stride=1248) == (3, 3)
J = JetCover(C, level=2)
samples = [J.from_address(pow(H, 1248*i, C.period**2)) for i in range(3)]
assert observed_multiplier(J, *samples) == ((1, 97), (1, 79))
```

Run `python3 -Werror -m notes.175_code.differences`. Tests on 13/7
and 97/79 use actual group operations through jet level two, comparing
reversal, projection, reflection, frame changes and the closed formula.
Independent local scalar recurrences check visibility through level
eight. The four named k1 pairs use symbolic controls through level five.
Higher levels here refer to the address rings, not additional implemented
curve charts.
