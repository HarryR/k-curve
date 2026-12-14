# Which clock hulls retain orientation?

[Experiment](193_code/hulls.py) · [Common line](192_phase-line.md)

Fix outer tick 1. Enumerate all common ticks $t=1+kq$ for $0≤k<p$.
Record $z_i=(2^i t\bmod q,2^i t\bmod p)$, starting at $i=0$.
These are supplied scalar clock coordinates. Every outer trace is identical
and every normal in note 192 vanishes. This tests what survives compression
of **paired** data. The inner coordinate at sample zero already distinguishes
all visits if available.

## The lattice and the cut

Use equal tick lengths and choose a 120 degree angle between the clock axes,
so $N(a,b)=a^2-ab+b^2$. This is a metric choice. Independent clock periods
need not respect the sixfold rotation. Embed $(a,b)$ as $(a,-b,b-a)$ with
squared length $2N$. Apply SymPy LLL to a unimodular shear of the periods
$(q,0),(0,p)$ and verify the basis change and determinant in tick coordinates.
For 97/79 the two reduced norms are 7987 and 6241. All visits share this
lattice. The reduction supplies no visit label.

Choose inner representatives in $[c,c+p)$ for every integer cut $0≤c<p$.
At tick 1 the first eight samples have eight different raw doubled hull
areas ranging from 1134 to 4898. Every one of the 79 visits can minimize
the raw starting norm for some cut, allowing ties. Minimizing over all
period shifts instead gives two closest visits, 1 and 5530, represented
by $(1,1)$ and $(1,0)$. No assumption says the actual visit is closest.

## Measuring relative motion

For each displacement $z_i-z_0$ keep every shortest representative $d_i$
modulo the periods. The search is exact since $4N≥3a^2,3b^2$.
Changing the cut leaves the candidate sets unchanged. This is a separate
enumeration from LLL. For translation by one, all visits give identical
displacements because the start cancels. For doubling the displacement
is $(2^i-1)z_0$ modulo periods.

Compare sequences of twice the convex hull area for every prefix of at
least three samples, magnitudes of $D_i=\det(d_1,d_i)$ for $i≥2$, and
the signed $D_i$. A visit counts as unique only if **none** of its tied
choices shares a sequence with another visit.

| Outer / inner | Samples including start | Hull | Absolute triangles | Signed triangles |
|---|---:|---:|---:|---:|
| 97 / 79 | 3 | 0 | 0 | 0 |
| 97 / 79 | 5 | 0 | 0 | 4 |
| 97 / 79 | 8 | 55 | 55 | 79 |
| 97 / 79 | 12 | 77 | 77 | 79 |
| 79 / 97 | 8 | 93 | 93 | 97 |
| 7 / 13 | 8 | 13 | 13 | 13 |
| 13 / 7 | 8 | 5 | 5 | 7 |

For 97/79 the visits 1359 and 2038 start at $(1,16)$ and $(1,63)$.
Their signed sequences through sample eight are

    -79  -79  -237  -474   525  -502
     79   79   237   474  -525   502

The underlying unwrapped ray has zero area. Write
$d_i=(2^i-1)d_1-\ell_i$ with $\ell_i$ a period vector. Then

$$D_i=-\det(d_1,\ell_i).$$

The signed areas measure which side of the ray the period correction
falls on. They depend on the chosen shortest representative rule.
These are hulls of trajectory samples, distinct from a convex body known
to bound an unknown lattice point. No bound of that kind was assumed.

Run `python3 -Werror -m notes.193_code.hulls` with SymPy. The experiment
enumerates all visits and tied choices. It establishes no general sample
bound or polylogarithmic method. An outer endpoint alone supplies neither
the paired displacements nor their signed areas.
