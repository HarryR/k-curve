# The third torus measures the difference

[Exact experiment](117_code/difference.py) · [Toolkit](../draft/companion.py) ·
[Three phases](115_nested-tori.md)

Take the two marked **address** tori from note 115. Put their angles
in the same orientation and subtract them, circle by circle. On the two
sample grids this difference alone recovers **both** sites.

## Three tori and two projections

Write $\mathcal O=\mathbb Z[\omega]$, $\rho=\Pi-1$, $N=|\rho|^2$
and $p=|\Pi|^2$. The third torus is the common cover

$$
T_E=\mathbb C/\rho\mathcal O
\quad\longleftarrow\quad
T_D=\mathbb C/(\rho\Pi)\mathcal O
\quad\longrightarrow\quad
T_F=\mathbb C/\Pi\mathcal O.
$$

Both arrows take the same address $w$ modulo the corresponding period.
The product period is minimal for a common cover by these
identity maps since $\Pi-\rho=1$ makes the two ideals coprime.
The left projection has $p$ sheets and the right has $N$.

Normalize each torus to $T=\mathbb C/\mathcal O$ by dividing by its
period. A site of the cover now has phase $d=w/(\rho\Pi)$. Its images
have phases

$$
x=\Pi d,\qquad y=\rho d,\qquad \boxed{d=x-y}.
$$

The two projections rotate and scale by slightly different amounts.
Subtracting their outputs gives exactly one copy of the input.
This works on the continuous cover. Its image in $T\times T$ consists
precisely of pairs satisfying $\rho x=\Pi y$. Indeed that equality
gives $\Pi(x-y)=x$ and $\rho(x-y)=y$. Arbitrary continuous phases
need not satisfy the equation. Every pair of **sampled** sites does,
because both sides vanish.

For the three unit complex phases $C(s+t\omega)=(e^{2\pi i s},
e^{2\pi i t},e^{2\pi i(s-t)})$, the construction is componentwise

$$
C(d)=C(x)\,\overline{C(y)}.
$$

The inverse uses integer powers of circles. For $\alpha=a+b\omega$
the two independent turns transform by the matrix
$\left(\begin{smallmatrix}a&-b\\b&a-b\end{smallmatrix}\right)$.
The third turn is always the first minus the second.
The common cover still has two real dimensions.

## A direct translation given the marked source phase

Fix $x$ on the source grid. Choose its shortest representative
$\tilde x$ in the unit lattice's central hexagon. Then

$$
\boxed{d_* = \tilde x/\Pi,\qquad y_* = x-d_*
= (\rho/\Pi)\tilde x \pmod{\mathcal O}.}
$$

All lifts of $x$ through the left projection have the form
$(\tilde x+u)/\Pi$ with $u\in\mathcal O$ modulo $\Pi$. Dividing by the
same complex number preserves their length ordering. Hence $d_*$
is the shortest displacement on the flat torus. This also minimizes
the three-phase chord distance under the bounds of note 115.
Center the two turns **together** using the hexagonal metric. Wrapping
each angle independently into half a turn can pick the wrong lift.

For a supplied source address $z$, put $r=z\bmod\rho$. Then
$\tilde x=r/\rho$, $d_*=r/(\rho\Pi)$ and $y_*=r/\Pi$.
For our example the rational factor is
$\rho/\Pi=(89+3\omega)/79$. This acts on a centered **normalized
phase**. The factor $\Pi/\rho$ in note 115 acts on the **physical
address** before rounding. Both give the same sampled target.

## Where the branches live

For source label $k$ and target label $a$ the difference address is

$$
w=\Pi k-\rho a\pmod{\rho\Pi}.
$$

It reduces to $k$ modulo $\rho$ and to $a$ modulo $\Pi$. This is the
Chinese remainder theorem in the chosen orientation. The whole grid
adds componentwise, so a sequence of translations can be added on the
cover before projecting. Centering after each step imposes an additional
choice of sheet.

With $\Pi=-7+3\omega$, $\rho=-8+3\omega$, the common period is
$47-54\omega$ of norm $97\cdot79=7663$. Use the shortest representative
of $w$ modulo this period. The squared distance in normalized turns
is $|w|^2/7663$.

| Source $k$ | Target $a$ | $w$ | $7663\,\|d\|^2$ |
|---:|---:|---|---:|
| 14 | 13 | $6+3\omega$ | 27 |
| 14 | 36 | $-5-5\omega$ | 25 |
| 14 | 51 | $-33-43\omega$ | 1519 |
| 28 | 72 | $-10-10\omega$ | 100 |
| 28 | 49 | $1-2\omega$ | 7 |

The first two positions differ by $\rho\omega^2$, exactly one step
between sheets above the same source. The second lies closer to the
origin. Its three signed difference turns are $(-235,-505,270)/7663$.

Doubling that position gives the fourth row. The fifth row is the
closest one above the doubled source. Going from the fourth to the
fifth adds $\rho\omega^2$, which leaves the source fixed and translates
the companion by $-\omega^2\equiv56\pmod{79}$. Thus $72+56\equiv49$.

In general, for two centered addresses $r_1,r_2$, set
$q=\operatorname{round}_{\mathcal O}((r_1+r_2)/\rho)$. To return to
the closest sheet, add $-q/\Pi$ to the sum of their difference phases.
This is the [addition carry](112_paired-domains.md) as an actual
translation in the kernel of the left projection.

## What this answers

The third torus encodes all pairings and gives a direct geometric
selection from a supplied marked phase. There is no nonzero additive
map between the two finite grids of coprime sizes. The closest choice
necessarily has jumps. A supplied affine point still needs a way to
obtain its marked phase. The cover does not provide that step.

With labels in hand, projection and centering require a constant number
of lattice operations on integers of $O(\log(Np))$ bits. Enumeration
is only a check. The experiment checks all 7,663 pairs on the main
example and every closest lift on eight marked pairs of curves.

```sh
python3 -Werror -m notes.117_code.difference --example
python3 -Werror -m notes.117_code.difference
```
