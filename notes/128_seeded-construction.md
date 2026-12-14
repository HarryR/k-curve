# One seed for both marked curves and their walk

[Toolkit](../draft/cover.py) · [Experiment](128_code/seed.py) ·
[Transfer without an index](127_transfer-without-an-index.md)

The eight integers in the earlier example specify four objects. We can
derive all four from $u=3$ once we fix a family and a convention for the
marks. This is one construction that reproduces the example. The geometry
leaves room for other choices.

| Object | Role | Result for $u=3$ |
|---|---|---|
| $L$ | Common period | $47-54\\omega$ |
| $R$ | Outer image of address 1 | $(50,5)$ |
| $S$ | Inner image of address 1 | $(1,43)$ |
| $H$ | Multiplier for one step | $6+3\\omega$ |

## Start with the motion

Take $\\omega^2+\\omega+1=0$ and $X=1-\\omega^2=2+\\omega$. Choose
$H=uX$. To make two steps double **every outer point**, we require
$H^2-2$ to be divisible by the outer period $\\rho$. In the original
example the quotient is $1-X^2=-2-3\\omega$, of norm 7. Keeping that
quotient fixed defines the family.

$$
\\rho=\\frac{H^2-2}{1-X^2},\\qquad
\\pi=\\rho+1,\\qquad L=\\rho\\pi.
$$

Writing $f=(3u^2-6)/7$ gives

$$
\\rho=(-2f-2)+f\\omega,\\qquad
N=\\mathrm{Norm}(\\rho)=7f^2+10f+4,\\qquad
p=\\mathrm{Norm}(\\pi)=7f^2+5f+1.
$$

Integrality requires $u\\equiv 3,4\\pmod 7$. An even $u$ makes both
coefficients of $\\rho$ even. We take odd $u\\ge3$ and check that $p,N$
are distinct split primes above 3. The outer curve $E$ over $\\mathbb F_p$
must have order $N$, and the inner curve $F$ over $\\mathbb F_N$ order $p$.

For $u=3$, $f=3$, $\\rho=-8+3\\omega$, $\\pi=-7+3\\omega$ and
$(p,N)=(79,97)$. The two labels of $H^2$ are $(2,11)$. Only the outer
doubling was imposed.

## Fix the two marks and the curve equations together

The motion supplies $\\lambda=\\omega\\bmod\\rho$. Since
$H^2=-3u^2\\omega^2\\equiv2\\pmod\\rho$, multiplying by $\\omega$ gives
$2\\lambda\\equiv-3u^2\\pmod N$. We can take $\\lambda=(N-3u^2)/2$.

Choose $x=1$ on each model and prescribe the ordinates. This is the
calibration convention. Substituting into the two curve equations fixes
their constants.

$$
\\begin{aligned}
A&=(1,u-1), & b&=(u-1)^2-1\\pmod p, & E&: y^2=x^3+b,\\\\
S&=(1,v), & c&=v^2-1\\pmod N, & F&: y^2=x^3+c,
\\end{aligned}
\\qquad v=(u+1)\\lambda\\bmod N.
$$

Check both orders with the sextic character using the primes already
given by the geometry. A wrong twist rejects the seed. On accepted
models, both affine points generate their prime-order groups. Set
$R=[u^{-1}\\bmod N]A$ so the first outer step sends $R$ to
$(1-\\phi^2)A$, where $\\phi$ is the action of $\\omega$.

For $u=3$, $\\lambda=35$, $v=43$ and $(b,c)=(3,5)$. We get
$R=[65]A=(50,5)$ and $S=(1,43)$. No point coordinates were tried
and discarded.

## Project a visit or select the nearest partner

Start at address 1. After $j$ supplied steps the address is
$z=H^j\\bmod L$. The common address selects a point on **each** curve.
For the nearest inner partner of the outer point, first center the
address modulo $\\rho$. This fixes the choice of sheet.

```python
from draft import SeededWalk

walk = SeededWalk(3)
cover = walk.cover
z = walk.address(1)
assert cover.points(z) == ((25, 67), (27, 26))
hit = cover.to_inner(z)
assert hit.point == (82, 92)
assert cover.to_outer(hit.address, shift=hit.return_shift).point == (25, 67)
```

| Step | Common address | Outer | Inner at this visit | Nearest inner |
|---|---|---|---|---|
| 1 | $6+3\\omega$ | $(25,67)$ | $(27,26)$ | $(82,92)$ |
| 97 | $-33-43\\omega$ | $(25,67)$ | $(26,11)$ | $(82,92)$ |

Both addresses center to $-5-5\\omega$ modulo $\\rho$. The saved return
shift $1+\\omega$ restores that centered lift on the way back. Keep the
original $z$ to preserve which visit occurred. Addition on the common
cover respects both group laws as in [note 125](125_addition-through-the-cover.md).
A bijection between the full point sets would require equal sizes.

Given a seed and step count, binary powering uses $O(\\log(j+1))$
modular multiplications. Given the address, nearest transfer uses
lattice rounding and one target scalar multiplication, costing
$O(\\log p)$ group operations toward the inner curve. Storage is a constant
number of bounded coordinates. Neither operation requires a point index
or a walk through earlier visits. Starting with only an external $(x,y)$
still leaves the location problem of [note 127](127_transfer-without-an-index.md).

## Reproduce the checks

```sh
python3 -m notes.128_code.seed --check
python3 -m notes.128_code.seed --seed 263 --steps 1000000000000
```

The test disables grid construction, scanning, point enumeration and
fallback choices of primes, twists and ordinates. It checks both directions
on the full 1,248-step period for seed 3 and seven visits for seed 263,
where $(p,N)=(6151100359,6151248577)$. It then cross-checks the orders
and counts the two small curves independently.

The constructor checks a supplied parameter once. Seed 11 fails the
prime test, 45 fails the outer model check and 87 fails the inner one.
Finding admissible seeds of a desired size is a separate problem.
