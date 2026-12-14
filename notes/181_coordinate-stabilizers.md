# Which coordinate symmetries survive lifting?

[Toolkit](../draft/coordinate_response.py) · [Checks](181_code/stabilizers.py) ·
[Chord response](178_chord-response.md) · [Signature direction](180_signature-direction.md)

On $y^2=x^3+b$ take a split field prime $p>3$ and prime group order
$N>3$. Write $ω(x,y)=(βx,y)$ with $β$ a primitive cube root. Give
infinity a separate symbol. Finite rational points have nonzero $y$
and $x$, since a zero would give respectively a point of order two
or a horizontal flex of order three.

## Fixing a reading versus acting on the quotient

| Reading | Units preserving it | Fibre size at a finite point | Derivative along $(2y,3x^2)$ |
|---|---|---:|---|
| $x$ | $±1$ | 2 | $2y$ |
| $y$ | $1,ω,ω^2$ | 3 | $3x^2$ |
| $x^3$ | all six | 6 | $6x^2y$ |

Fixing $x$ leaves a sign, fixing $y$ leaves a cube root, and fixing
$x^3$ leaves both choices independently. The same sixfold quotient
is obtained from $y^2$.

Consider the entire family of permutations $F(P)=[a]P+B$, with
$a≠0$ modulo $N$. To preserve a reading everywhere, $F$ must fix
infinity, so $B=O$. One nonzero point generates the group, hence its
possible images in its own fibre force $[a]$ to equal one of the listed
units on the group. These units indeed preserve the reading everywhere.

A weaker requirement is to send any two points with the same reading
to two points with the same new reading. Every nonzero scalar about
the origin does this because it commutes with every unit. Again the
offset must vanish since a permutation descending to the finite quotient
permutes its fibres and infinity is the sole singleton. For a centred
projection $f(P-C)$ the same statements hold after conjugating by
translation. The distinguished singleton then lies at $C$.

## Reading orientation in a fixed frame

For $v=x^3$ let $D=6x^2y$. Squaring and substituting gives
$D^2=36xv(v+b)$. Thus

$$x=\frac{D^2}{36v(v+b)},\qquad y=\frac{D}{6x^2}.$$

The other inverses are $y=D/2$ for the $x$ reading and
$x=3(y^2-b)/D$ for the $y$ reading. All take constant field work.
The derivative must be independently supplied or computed from an
already oriented point. A projected value alone leaves its entire fibre.

For the mark $(50,5)$ over the field of order 79, $β=55$ and $v=22$.

| Unit | Point | Fixed-frame derivative | Derivative with transported input |
|---|---|---:|---:|
| $1$ | $(50,5)$ | 29 | 29 |
| $ω$ | $(64,5)$ | 35 | 29 |
| $ω^2$ | $(44,5)$ | 15 | 29 |
| $-1$ | $(50,74)$ | 50 | 29 |
| $-ω$ | $(64,74)$ | 44 | 29 |
| $-ω^2$ | $(44,74)$ | 64 | 29 |

For a preserving unit $u$ with tangent multiplier $λ_u$, differentiation
of $f(uP)=f(P)$ gives $D_f(uP)λ_u=D_f(P)$. With the same unit tangent
at every point we measure $D_f(uP)$. Carrying the tangent along instead
multiplies it by $λ_u$ and cancels the orientation exactly.

This cancellation is algebraic. Acting on the entire lifted point
multiplies its abscissa by a lifted cube root and possibly negates its
ordinate. Cubing the abscissa erases both choices at any precision.
By contrast, adding the same formal digit 1 to each torsion lift gives
distinct readings already modulo $p^2$. Their torsion baselines coincide
under the projection and their first derivatives differ.

## Reducing the abscissa again

Take the ordinary representative $0≤x<p$ and reduce it modulo $N$.
If $p≤N$ nothing changes. If $N<p<2N$, two different abscissas can
share a residue, giving a four-point fibre. This coincidence need
not extend to a global symmetry.

A single two-point fibre forces any globally preserving scalar to be
$±1$. There are $(N-1)/2$ finite abscissas and at most $p-N$ colliding
pairs. Thus $4(p-N)<N-1$ suffices when $p>N$. This bound holds for
the four named k1 outer curves. On the companion over the field of
order 97 with group order 79 the observed histogram is 29 two-point
fibres and five four-point fibres. The global stabilizer is still $±1$.
This is a global classification. It does not rule out coincidences at
particular points or specify a transport between signature equations.

Run `python3 -Werror -m notes.181_code.stabilizers`. Small-curve checks
cover every finite point and every nonzero scalar after the singleton
test on both sides of 13/7 and 97/79. Lift checks use the marked orbits
at levels one and two on those pairs and both sides of four k1 pairs.
