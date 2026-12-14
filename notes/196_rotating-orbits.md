# What fixes the phase between two rotating orbits?

[Checks](196_code/orbits.py) · [Tangent calibration](195_tangent-calibration.md)

Use $V(P)=(T_0(P),H(P))^t$ and the synthetic first-level reading
$r(P)=c+s(T_0(P)+dH(P))$ from note 195. Fix the signed gain $s=-2$,
model offset $d=1$ and origin $c=1$. The readings are supplied to the fit.
The zero tangent at infinity gives $r(\mathcal O)=c$ by convention.

## Two hexagons over seven

On $y^2=x^3+3$ over $\mathbb F_7$, take $G=(1,2)$ and
$R=-\phi^2$. Write $\rho=-\beta^2=3$. Then $R^2=\phi$, $R^3=-1$,
$V(RP)=\rho V(P)$ and $r(RP)-c=\rho(r(P)-c)$. The hexagons describe
an action of order six. There is no Euclidean radius in this field.

| Rotation index | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $r(R^iG)$ | 5 | 6 | 2 | 4 | 3 | 0 |
| $r(R^i[2]G)$ | 2 | 4 | 3 | 0 | 5 | 6 |

Each row contains every residue except the center. Opposite readings
average to 1, as do the three even readings. The ratio of consecutive
centered readings gives 3 in the forward direction and 5 in reverse.
An unordered set loses that distinction. If a row is constant at the
center it gives no rotational sense.

The first marked reading leaves 42 of 294 frames $(s,d,c)$. Its opposite
leaves six. The other four readings in that orbit leave the same six.
A marked reading at $[2]G$ leaves just $(5,1,1)$. The remaining five
readings verify the fit. This works because $V(G)=(4,1)^t$ and
$V([2]G)=(6,4)^t$ have determinant 3 modulo 7.

## Hide the spoke linking the rows

Keep the first row anchored and both forward orders known. Allow the
second reading row to begin at any cyclic shift $k$. Assign reading
$i+k$ to point $R^i[2]G$. Exhausting the frames gives

| Shift | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| Compatible $(s,d,c)$ | (5,1,1) | (2,5,1) | none | (1,0,1) | (4,4,1) | (6,6,1) |

Shift 2 forces zero gain since the centered ratio becomes
$2·3^2=4=H([2]G)/H(G)$ modulo 7. Each other shift respects rotation.
Even commutation with rotation alone cannot select the shift, since
$R^k[2]$ commutes with $R$ for every $k$. A single marked correspondence
to the actual double selects shift zero. If both affine rows are labeled,
point doubling supplies this check directly. If only readings are given,
the missing correspondence needs its own source.

## Doubling as a linear map

Here $[4]G=RG$, hence $[4]=R$ on the cyclic group. Write $a=V(G)$,
$b=V([2]G)$. The two independent columns define

$$A=[b\ \rho a][a\ b]^{-1}
=\begin{pmatrix}4&4\\2&3\end{pmatrix},\qquad A^2=3I\pmod7.$$

It follows by rotation that $V([2]P)=AV(P)$ for every finite point.
No scalar squares to 3 modulo 7. On the scalar readings the centered
doubling ratio alternates between 2 and 5, whose product is 3.
Thus a single constant radial gain misses the two-step motion.

For any start let $a=V(P), b=V([2]P), f=V([4]P)$. Where $[a\ b]$
is invertible, $[b\ f][a\ b]^{-1}$ fits both orbits automatically
by rotation. The determinant of the rotated columns scales by
$\rho^{2i}$, so the six tests have identical rank. This gives a
direct check for a single linear map across all starts.

| Field | Independent starts | Distinct fitted matrices |
|---|---:|---:|
| 7 | 12 / 12 | 1 |
| 13 | 0 / 6 | undefined |
| 79 | 96 / 96 | 16 |
| 97 | 78 / 78 | 13 |

The last two counts rule out a single global doubling matrix in these
coordinates on those models. The experiment calibrates each curve
separately. It assumes no shared measurement field between curves and
does not recover an unobserved companion visit.

Run `python3 -Werror -m notes.196_code.orbits`.
