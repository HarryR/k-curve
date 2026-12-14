# Does a constant doubling matrix survive a full lap?

[Open the nested tori](197_code/nested.html) · [Checks and data](197_code/frames.py) ·
[Two rotating orbits](196_rotating-orbits.md) · [Paired winding](111_doubling-and-translation.md)

## Watch the three phases

The nested torus slider counts doublings of the two original marks. The marked
multipliers are powers of two, so this walk skips zero and visits only
a subset of the nonzero scalars.

Start at the marks from note 111. Click **+3**. The amber matrix is back
at identity, but the amber point has moved. Reset and click **+48**.
The teal cross-section returns, while its dot moves around the tube by
$9/39=3/13$ of a turn. The amber point has advanced by exactly that
fraction around the hole. The violet common marker advances by $1/13$
of a turn. Thirteen such jumps restore all three dots.

For step $n$, write $C=n/624$, $E=n/48$ and $F=n/39$ in turns modulo
one. Then $E=13C$, $F=16C$ and $C=5E-4F$ because $5·13-4·16=1$.
From outside in, the torus coordinates (longitude, tube angle) are
$(C,F-E)$, $(F,E)$ and $(E,F)$. The relative angle $F-E=3C$ winds three times.
This is the marked doubling walk. The common scalar $2^n$ modulo
$97·79=7663$ reduces to the two multipliers of the marks. The 624-step
period measures this orbit within the common ring.

The common cover surrounds F over field 97 (amber), which surrounds
E over field 79 (teal). **Original spacing** keeps the three display
radii at $624:48:39$ from outside in. The corresponding doubling
periods are $624,39,48$. Thus the centerline travel $2πR/L$ per step
varies with the ring. The inset magnifies both inner rings together.
**Compressed radii** spreads the nested rings apart, or gives
them equal display sizes side by side. The tube radius $r=0.07R$ is a
drawing choice that keeps the two closest tubes disjoint.

For longitude $u$ and tube angle $v$ in radians, the squared speed of
the drawn path is $(R+r\cos v)^2\dot u^2+r^2\dot v^2$. Equal centerline
travel does not force equal speed along the surface. Changing the major
radius while keeping $r/R$ fixed scales the tangent length and moves its
base point. Its unit direction and the unit normal at fixed angles stay
unchanged.

Switch to side by side and enable **Trace paths** to see the windings.
**Tangent & normal** draws the forward path tangent in each torus color
and the outward surface normal in white. These arrows describe the chosen
smooth drawing between samples. The cards separately show the arithmetic
jet vectors. The dotted connector marks simultaneous observations.

## The three alignment spokes

Click **+208 · Rotate** from step zero. The center-circle longitudes
agree exactly at steps 0, 208 and 416 modulo 624, since $F-E=3C$ and
both 13 and 16 are 1 modulo 3. The clock advance is $+120°$ on every
ring. In the chosen endomorphism convention both points transform by
$φ^2$, a $-120°$ turn. The check also verifies $V(P')=β^2V(P)$ for
every marked step on each curve. The tube coordinates on E and F
advance too, so the surface markers need not lie on the center spokes.

Choose **Quotient · 208** and try the same jump from any step.
The quotient uses $(3C,F-E)$, $(3F,E-F)$ and $(3E,F-E)$, respectively.
Each map on the corresponding torus has determinant 3. Its kernel is
the three shared rotations in that torus's coordinates. The displayed
longitude periods become 208, 13 and 16 steps. The quotient position
is unchanged by the jump. The slider and arithmetic cards keep the
actual representative. The three angle buttons choose a sheet while
preserving the within-sheet step. The tangent and normal arrows now
describe the new drawing, with the relative phase as its tube coordinate.

## When are the three surface markers collinear?

In the full nested drawing, one straight line contains all three markers
every **312 steps**. Only every **624 steps** are they on the same ray.
At 312 the longitudes of C, F, E are respectively half a turn, zero and
half a turn. All three tube angles are integer multiples of half a turn,
so every height is zero. The line crosses the origin. On the actual
curves the common multiplier is −1 modulo 97 and +1 modulo 79, so E has
reversed and F has returned.

| Condition in the full walk | Integer steps modulo 624 |
|---|---|
| Collinear in the overhead projection | 0, 104, 208, 312, 416, 520 |
| Same longitude | 0, 208, 416 |
| Collinear in three dimensions | 0, 312 |
| Same ray in three dimensions | 0 |

At 208 and 416 the common marker has zero height. The two inner
markers have the same nonzero tube angle, so their heights are
proportional to their major radii. Their line passes through the origin
at a tilt and misses the common marker. Rotate the camera out of the
overhead view to see the separation.

The [exact check](197_code/alignments.py) also excludes other lines
between steps. For $z=\exp(2πin/624)$, write each marker in the
invertible coordinates $(X+iY,X-iY,iZ)$. These are Laurent polynomials
in $z$. Collinearity requires all three two-row minors of the columns
$F-C,E-C$ to vanish simultaneously. After clearing powers of $z$, their
polynomial gcd is $z^2-1$ up to a constant for both nested radius
settings. Intersecting the horizontal minor alone with $z^{624}-1$
gives $z^6-1$.

The quotient drawing changes the tube coordinates. Its integer-step
alignments are 0 and 104 modulo 208. Its continuous interpolation also
aligns at one sixth and five sixths of a quotient turn. These are
properties of the drawing, not additional full-walk alignments.
Run `python3 -Werror -m notes.197_code.alignments` from the project root.

## A loop test

Use the note 195 tangent column $V$ and write $D(P)=2P$,
$R=-φ^2$, $ρ=-β^2$. Form the two-column frame and its local transition

$$F(P)=[V(P)\ V(DP)],\qquad L(P)=F(DP)F(P)^{-1}.$$

This requires independent columns. Since $F(RP)=ρF(P)$, all six
rotations share the same $L$. Let $n$ be the first positive step with
$D^nP=R^jP$. The product in travel order telescopes to

$$L(D^{n-1}P)\cdots L(P)=F(D^nP)F(P)^{-1}=ρ^j I=hI.$$

Seek a frame change $B$ constant on each sixfold orbit such that
$B(DP)L(P)B(P)^{-1}=A$. Closing the loop forces $A^n=hI$.
This is also sufficient. Pick a start $P_0$ on each quotient cycle.
For $0≤i<n$ set

$$B(R^kD^iP_0)=A^i F(D^iP_0)^{-1}.$$

The root equation checks the last transition. The formula deliberately
uses the same representative for all six values of $k$. Simply using
$F(P)^{-1}$ at each point would erase the rotation as well.

## Results on the marked pair

| Curve | Field | Point order | Quotient cycles | Lap | Turn per lap | Product | Constant matrix order |
|---|---:|---:|---:|---:|---:|---:|---:|
| E | 79 | 97 | 2 | 8 | −1/6 | $24I$ | 48 |
| F | 97 | 79 | 1 | 13 | −2/6 | $35I$ | 3 |

On E there is no scalar eighth root of 24. Four nonscalar similarity
classes work. One choice is

$$A_E=\begin{pmatrix}0&24\\1&17\end{pmatrix},\qquad A_E^8=24I\pmod{79}.$$

On F the only solution is $A_F=35I$ modulo 97. Since 13 is coprime
to the order of $\mathrm{GL}_2(\mathbb F_{97})$, raising to the 13th
power is invertible there. The root has order three. Thus thirteen
different positions along the 39-step point cycle have the same matrix
phase. Retaining the lap position modulo 13 along with phase modulo 3
recovers the step on this marked cycle by CRT. On E one must still
specify which of the two cycles is in use.

The checks also recover the 12-step motion over 7. Over 13 the tangent
columns are dependent, so the root equation alone cannot certify a frame.

## Cost and remaining information

Each local frame uses just the affine point, its double and the fixed
curve model. This construction of the periodic changes of frame uses
a chosen start and the position within each lap. It does not provide
a local rule to select that position from an arbitrary endpoint.
Full two-dimensional matrix changes were allowed, a larger class than
adjusting the gain and offset of a single tangent reading. The two
curves have separate coefficient fields and share the marked step.

Run `python3 -Werror -m notes.197_code.frames`. The script enumerates
scalar roots and companion matrices indexed by trace and determinant
on the toy fields. Every nonscalar two-dimensional matrix has a cyclic
vector, so these test all nonscalar similarity classes. It checks the
transition at every finite point with an invertible frame, including
all seams, and compares the embedded viewer data against the curves.
Use `--write` to refresh the embedded data.

## One index, one point

Open the separate [generator walk](197_code/generator.html). The coordinate field of E has 79
elements. Its additive group supplies scalar indices for the 79 points
of F over the field of 97 elements. In reverse, the coordinate field of
F supplies 97 indices for E. The two point groups themselves have
different orders.

Fix a nonidentity generator $G$ of the target group of prime order $m$.
The synchronized update $(i,P)\mapsto(i+1,P+G)$ preserves $P-[i]G$.
Thus the $m^2$ pairs split into $m$ disjoint cycles of length $m$, one
per starting point $P_0$ at index zero. They are translates of the same
walk. Every one passes the step test, including the wrap. The extra
condition $0\leftrightarrow\mathcal O$ selects exactly the cycle
$P_i=[i]G$. This is an additive isomorphism. A translated cycle preserves
differences but does not preserve the identity.

Try changing the starting point, then choose **Set 0 ↔ 𝒪**. The diagram
and table use the selected generator. For these small examples the
viewer stores the multiples of a reference mark and reorders them for
each generator and offset. Clicking a point reads its precomputed index.
The checks verify every generator step against curve addition.
