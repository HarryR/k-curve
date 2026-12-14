# Rotating and shearing the full Witt plane

[Explore two coupled registers](186_code/coupling.html) · [Toolkit](../draft/witt_action.py) · [Checks](186_code/action.py) ·
[Full plane](185_full-witt-plane.md) · [Research review](187_research-review.md)

Take the adapted column $X=(U,E)^t$ of note 185 over
$R=ℤ/N^hℤ$, with $N$ prime and $m=N^h$. Our fixed observation is the
first row $ℓ=(1,0)$. We assume numerical readings in $R$. In particular
an affine point representing $U$ modulo $N$ does not supply this reading.

## How to read the two tori

Open the [interactive view](186_code/coupling.html) locally. Each torus
represents a single pair of registers, before and after the chosen move.
The mint circle starts at constant $U$. With **Rotated shear** it wraps
around the hole after one step. Turn on **Move the observer** and the
two readings coincide again even though the states remain distinct.
Compare **Mix by 97** with **Conjugate** at depths two and three. The
rulers show the possible numerical readings, including those at hidden
positions on the rear of the torus. The depth control changes the ring
and the angles are normalized by its size.

## Two meanings of rotation

The matrices
$$
L_t=\begin{pmatrix}1&0\\t&1\end{pmatrix},\quad
J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
R_3=\begin{pmatrix}0&-1\\1&-1\end{pmatrix}
$$
have determinant one. The first preserves $U$. The second exchanges the
axes with a sign and satisfies $J^2=-I$. The third sends $(U,E)$ to
$(-E,U-E)$, the coefficient action of multiplying $U+Eω$ by $ω$.
It satisfies $R_3^3=I$. This last interpretation uses the two entries
as coefficients in a rank-two algebra.

Applying the same CM rotation to both independent registers instead
acts by $λI$ with $λ$ the local lifted cube root. It commutes with
every matrix. In particular it leaves the shear unchanged by conjugation.
The two-axis actions give
$$
J L_t J^{-1}=\begin{pmatrix}1&-t\\0&1\end{pmatrix},\qquad
R_3 L_t R_3^{-1}=\begin{pmatrix}1+t&-t\\t&1-t\end{pmatrix}.
$$
Only the first kind of rotation, mixing registers, changes the fixed
direction here. The independent registers have the same prime-power
modulus. They are not the two unequal-order point groups of note 111.

## Classification under a fixed observation

Write $M=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$.
It is invertible iff $Δ=ad-bc$ is a unit. Oriented area scales by $Δ$.
The determinant-one subgroup preserves this area. Even within it,
$L_t$ and $J$ have very different effects on the first coordinate.

| Condition | Effect |
|---|---|
| $b=0$ | A well-defined update on the first coordinate alone |
| $b=0, a=1$ | Exact preservation of that coordinate |
| $b≡0\pmod N$ | Update descends at base precision |
| $b$ a unit | First reading and next reading determine the full state |

With $g=\gcd(b,m)$ the two readings satisfy $U_1-aU=bE$.
Compatible readings specify $E$ modulo $m/g$, leaving exactly $g$
possible values. Equivalently the determinant of the observation rows
$ℓ,ℓM$ is $b$. A passive change of coordinates moves the row too,
so $(ℓM^{-1})(MX)=ℓX$. It gives no second observation.

The group size is $(N^2-1)(N^2-N)N^{4(h-1)}$ by counting lifts of
invertible base matrices. The descending subgroup has $mφ(m)^2$
members. Its index $N^{h-1}(N+1)$ counts primitive observation
directions up to unit scaling. A primitive row can always be completed
to an invertible matrix since at least one entry is a unit.

## Why a longer fixed trace adds no digits

Cayley–Hamilton holds over this commutative ring. For $U_i=ℓM^iX$,
$$U_{i+2}=(a+d)U_{i+1}-ΔU_i.$$
All later readings are functions of the first two and the known
matrix. Thus the ambiguity count $g$ is exact for the entire trace,
including when the hidden coordinate changes along the walk. A known
fixed translation can be removed by subtracting the walk from zero.
This result assumes a fixed known update and full numerical readings.
It does not address nonlinear measurements or learning an unknown update.

For several known moves use the first rows $(a_i,b_i)$ of the
**cumulative** matrices. With $U$ already known the remaining ambiguity
is $\gcd(m,b_1,\ldots,b_r)$. Prime-power divisors are nested, so the
single least divisible $b_i$ achieves the same precision as all of
them together. This generalizes the two-slope calculation of note 185.

## A second-order loss under conjugation

The conjugate $C=M L_t M^{-1}$ fixes the column $(b,d)^t$. Its exact form is
$$
C=I+\frac{t}{Δ}\begin{pmatrix}bd&-b^2\\d^2&-bd\end{pmatrix}.
$$
The upper-right entry now involves $b^2$. For unit $t$, mixing by
a coefficient divisible by exactly $N^j$ costs $j$ digits directly
and $2j$ through the conjugated shear, capped at the available depth.

Take $M=\left(\begin{smallmatrix}1&97\\0&1\end{smallmatrix}\right)$
and $t=1$. Each column below gives the modulus to which the original
$E$ is determined by $U$ and the indicated next reading.

| Depth | Apply $M$ | Apply $M L_1 M^{-1}$ |
|---|---:|---:|
| 2 | 97 | 1 |
| 3 | 9409 | 97 |
| 4 | 912673 | 9409 |

At depth two the conjugate still changes the visible coordinate by
the scale $1+97$. It reveals no hidden digit. In contrast $J$ yields
$-E$ as its first output at every depth, assuming both registers are
available to perform the operation.

## Reproduction

Use `WittAction(F, matrix)` with the full plane $F$ in note 185.
Calling it acts on adapted coordinates. Use `apply_raw` on $(S,E)$.
Products apply the right factor first and signed powers use binary
exponentiation. Matrix composition costs constant ring work and a
known repeated step costs $O(\log(1+|k|))$ matrix multiplications
plus inversion for negative steps. Reading an arbitrary list of
distinct moves still costs at least its length.

Run `python3 -Werror -m notes.186_code.action`. At order 7 all 2,401
base matrices are checked using their integer representatives at depth
two. Of 2,016 invertible reductions, 336 have determinant one modulo
7 and 252 preserve the base fibre direction. At modulus 49 the script
counts actual seven-reading traces over all hidden starts for 49
matrices with different upper-right entries. Further tests use both
sides of the small pairs and four named k1 pairs through scalar depth
four. Two independent level-two jet registers verify the order-three
mixing operation directly by addition and negation.

With Node.js available, run `python3 -Werror -m notes.186_code.check_visual`
to compare the interactive arithmetic with `WittAction` across seven moves,
four depths, seven step counts and both observer choices. The page itself
runs offline in a browser.
