# Where the Fermat quotient sits in the harmonic calibration

[Toolkit](../draft/frobenius_phase.py) · [Checks](163_code/calibration.py) ·
[32 harmonics](154_coupled-harmonics.md) · [Two characters](157_prime-harmonics.md) ·
[Frobenius](160_frobenius-calibration.md) · [Triangles](162_zero-carry-arithmetic.md)

## Three measurements

* The harmonic row $S$ of a supplied multiplier is a character of its
  outer reduction modulo $q$. On the grids of notes 153–154 it measures
  travel across signed doubling orbits. Reading that row from an affine
  point via the calibrated Fourier mode required a column correction.
* The local phase of note 157 reads the odd norm modulo 128. Its
  discrepancy with $S$ gives the 32 harmonics of that note.
* The Fermat quotient measures motion above a **fixed reduction**.
  Its first digit is exactly the displacement of note 160, up to units.

The first and third coordinates can be combined for a supplied command.
Neither determines the other. The third also gives a way to measure
addition failures in the same units as multiplicative motion.

## Calibrate by actual Frobenius at every depth

Use one side at a time, $m=q$ or $p$, and evaluate the common Eisenstein
command using the Teichmüller lift of $\lambda$ or $\beta$ modulo $m^d$.
Write $f$ for the evaluation of $\pi$ on the outer side and $1-\pi$
on the inner side (the common convention already conjugates the command).
Put $u=(f-1)/m\bmod m$, a unit. For an evaluated unit $x$ define
$$
x=T_d(x) f^{J_d(x)}\pmod{m^d},\qquad
J_d(x)\in\mathbb Z/m^{d-1}.
$$
Here $T_d(x)=x^{m^{d-1}}\bmod m^d$. Binomial expansion gives
$f^{m^k}=1+m^{k+1}u\bmod m^{k+2}$. Thus $f$ generates the principal
units and $J_d$ is unique. Remove $T_d$, read the lowest remaining
digit in units of $u$, divide out that power of $f$ and repeat.
The digits of a product add **with carries** modulo $m^{d-1}$.

Raising the split to $m-1$ kills $T_d$. At the first layer this gives
$$
\boxed{Q_m(x)=-u J_2(x)\pmod m.}
$$
Here $x$ must retain its residue modulo $m^2$. Replacing it by its
least positive residue modulo $m$ can change the answer. In note 159's
rotation units, $-Q_m(x)=(M/m)(1+2\omega)\kappa$ locally for a
rotation with that same depth-two evaluation, $M=qp$.

For $H=6+3\omega=\omega(1-\omega)^3$, every depth satisfies
$J_d(H)=3J_d(1-\omega)$ because $J_d(\omega)=0$. Thus the exact command
constrains all digits. A truncated command leaves the next digit free.

### A correction beyond the first layer

Write $L=\pi(\pi-1)$. On either side its evaluation equals
$(f-1)+(f-1)^2$. Consequently
$$
1+L=f+(f-1)^2,\qquad J_3(1+L)=1+mu\pmod{m^2}.
$$
Note 160's single common step agrees with Frobenius through depth two.
At depth three its exponents are 4948 and 1107 on 97 and 79 respectively.
The toolkit uses $f$ itself to keep the unit of measurement fixed.

For $d\ge2$, multiplying a unit command by $1+tL^d$ preserves its
evaluation through depth $d$ and changes $J_{d+1}$ by
$m^{d-1}t u^{d-1}$ modulo $m^d$. Every next digit is attainable, on
both sides simultaneously by CRT. Taking $t$ a multiple of 128 still
allows every digit and preserves the local norm phase for odd norms.

| Exact command | Base pair | $J_2$ pair | $J_3$ pair |
|---|---|---|---|
| $H$ | (14, 13) | (54, 45) | (2091, 4311) |
| $H(1+L^2)$ | (14, 13) | (54, 45) | (7038, 5417) |

These are different commands. For a fixed normalized triangle the
higher digits are determined by its ratio alone.

## Turn the triangle gap into a phase

For $r\ne-1\bmod m$ define the relative unit
$$
U_d(r)=\frac{1+T_d(r)}{T_d(1+r)},\qquad A_d(r)=J_d(U_d(r)).
$$
The numerator adds lifted edges. The denominator lifts their sum.
The ratio reduces to one, so every multiplicative character factoring
through the base scalar field reads the identity on it. The exact link
to note 162 is
$$
\boxed{B_d(r)=T_d(1+r)(f^{A_d(r)}-1)\pmod{m^d}.}
$$
In particular the carry of note 161 is
$C(P,[r]P)=[(1+r)A_2(r)]P$. For $r=-1$ the carry vanishes by reversal
and the relative unit is undefined.

| $m$ | Paired $H^2$ ratio | $u$ | $A_2$ | $A_3$ | Carry coefficient |
|---:|---:|---:|---:|---:|---:|
| 97 | 2 | 51 | 90 | $90+3\cdot97$ | 76 |
| 79 | 11 | 14 | 0 | $0+65\cdot79$ | 0 |

The opening of the 79 triangle is **65 Frobenius units in the next
digit**. Converting back gives $12\cdot14\cdot65=18\bmod79$,
exactly the gap coefficient in note 162.

For an actual command $x$ reducing to $r$, $J_d(1+x)$ can differ
from $A_d(r)$ because $x$ already carries its own displacement.
Expanding $1+x$ to first order gives
$$
(1+r)J_2(1+x)=(1+r)A_2(r)+rJ_2(x)\pmod m.
$$
For $x=H^2$ at 79, $J_3(1+x)=2492$ while $A_3(11)=5135$.

## What survives a return on the harmonic grid?

On both grids of note 154 we checked the entire 32-point input to
the Fourier transform before and after a signed return. For the
integer command $[2]$ the period is $3R$. For the least positive
integer representative of $W$ it is 64. Every point returns, hence
every Fourier coefficient and column correction returns. The retained
exponent advances by $nJ_3(x)$, nonzero even modulo $q$ in all four
tests. The Teichmüller representative of the same multiplier would
instead accumulate zero displacement.

Conversely, on the secp256k1 parameters we constructed 32 integer
commands by CRT. For row $i$ choose $T_3(\tau^i)$ on the outer side,
one on the inner side and one modulo 128. Both principal exponents
and the local phase vanish while the outer row runs through all 32
values. We also tested $z$ and $z(1+128L^2)$ for three odd-norm
commands. Their outer, local and discrepancy harmonics agree and
their next principal digits differ.

Thus the Fermat quotient supplies a calibrated counter for retained
commands and a relative phase for a known triangle. It cannot supply
the missing column correction from an arbitrary endpoint by itself.
For a known base multiplier the harmonic row already follows from a
power and comparison with 32 roots. Evaluating $A_d$ still requires
the relative ratio or equivalent lifted data.

Run `python3 -Werror -m notes.163_code.calibration`. The checks include
every non-opposite ratio on 97/79 and depth-four symbolic identities
on all four named k1 pairs. For fixed depth the algorithm uses
$O(d\log m)$ modular multiplications and $O(d)$ inversions on
$O(d\log m)$-bit residues. It builds no extension-field points.
