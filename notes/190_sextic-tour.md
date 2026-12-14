# One fundamental walk and a sixfold handoff

[Toolkit](../draft/sextic_tour.py) · [Checks](190_code/tours.py) ·
[Conic motion](189_conic-motion.md) · [Alternating orbits](105_doubling-orbits.md)

Fix a split prime-order curve of order $N>3$, exclude the identity,
and write $u=-φ$ for the order-six action combining the CM rotation
and negation. The fundamental object is the set of values

$$r(P)=y^2/x^3=1+b/x^3.$$

Each value represents six distinct points $u^i P$. Thus the quotient
has $(N-1)/6$ sites. The order-six action is free here. No site glues
points together on the original curve. A **seam** is the place where
we choose to update the orientation count in a description of a walk.

## Where to put the seam

Take a known invertible multiplier $a$ on the order-$N$ group. If its
order modulo $N$ is $L$, put

$$s=\gcd(L,6),\qquad d=L/s.$$

The scalar group is cyclic, so the intersection of the step subgroup
and the six units has order $s$. The first return of the quotient is
at $d$ steps. There is a unique $j$ modulo six with $[a^d]=u^j$.
The number of laps before the point returns is $s=6/\gcd(j,6)$.
There are $(N-1)/(6d)$ disjoint cycles in the quotient and $6/s$
point cycles above each of them.

Choose any nonzero starting point $P_0$. For one lap take the
representatives $P_i=[a^i]P_0$ for $0≤i<d$. Each step sends one
representative to the next, except the last which lands at $u^jP_0$.
Consequently for any signed step count $k=qd+i$, $0≤i<d$,

$$P_k=u^{qj}P_i.$$

The handoff can be moved by choosing a different start. Replacing the
representatives by $u^{b_i}P_i$ adds $b_i-b_{i+1}$ to the local
orientation increment. The sum around the lap is unchanged modulo six.
It is possible to remove every handoff exactly when $j=0$.

## The 97-point example

Doubling has order 48. The eight projected values starting at $(50,5)$
are

$$55 → 77 → 64 → 4 → 37 → 43 → 17 → 25 → 55.$$

The seam increments the orientation by one. Here is the same site
$r=55$ on consecutive visits.

| Steps | Point | Orientation |
|---:|---|---:|
| 0 | (50,5) | 0 |
| 8 | (64,74) | 1 |
| 16 | (44,5) | 2 |
| 24 | (50,74) | 3 |
| 32 | (64,5) | 4 |
| 40 | (44,74) | 5 |
| 48 | (50,5) | 0 |

Doubling has a second eight-site cycle. For a single tour of the entire
quotient instead take $H=6+3ω$. The projected row starting at the
same mark is

```
55  38  77  31  64  56   4   3  37  36  43  14  17  67  25  44
```

Reading alternate entries gives the two doubling cycles because on this
particular group $H^2=[2]$. One 16-site row and six orientations cover
all 96 finite points.

## One projected engine for two commands

Write $τ=1-ω$. Over the Eisenstein integers $H=ωτ^3$. On the quotient
$H$ therefore acts by **three successive $τ$ steps**. This holds on
every curve here, independently of the toy doubling identity. Its
projected period is $d_τ/\gcd(3,d_τ)$. When $3$ is invertible modulo
$d_τ$, both commands travel around exactly the same cycles in different
orders. To lift back, $H^k=ω^k τ^{3k}$ supplies the extra orientation.

Each entry in the table is **quotient cycles / laps per point return**.
The curves use the toolkit's outer CM orientation.

| Curve | Doubling | Norm three | H |
|---|---:|---:|---:|
| Order 97 | 2 / 6 | 1 / 2 | 1 / 6 |
| secp160k1 | 5 / 6 | 1 / 3 | 1 / 3 |
| secp192k1 | 1 / 6 | 1 / 6 | 1 / 6 |
| secp224k1 | 1 / 3 | 1 / 3 | 1 / 3 |
| secp256k1 | 32 / 3 | 1 / 6 | 1 / 6 |

In particular, for secp256k1 doubling the projected period is
$(N-1)/192$ and the handoff is $u^4$. Each lap visits one orientation
of a site and three laps return to the original point. The other
three orientations form a second point cycle above the same quotient
cycle. For $H$ and $τ$ the projected period is $(N-1)/6$ and the
handoff is $u$.

## Using the toolkit

```python
from draft import SeededWalk, SexticQuotient, SexticTour

C = SeededWalk(3).cover
E, G = C.pair.curve, C.marks[0]
Q = SexticQuotient(E)
state = Q.start(G)
for _ in range(8):
    state = Q.double(state)
assert Q.read(state) == 55
tour = SexticTour.for_step(E, 2)
assert tour.split(17) == (1, 2)
assert tour.at(G, 17) == E.mul(2**17, G)
```

The quotient keeps only homogeneous $(R,Z)$ for $r=R/Z$ and discards
the orientation register of note 189. Reading a value requires one
inversion. No orbit table is necessary. The period calculation uses
the complete supplied factorization of $N-1$ for the named groups.
Without factors the order routine may need to factor integers. A
known step count can be split by integer division and evaluated by
modular powering and scalar multiplication. This does not locate an
unknown starting point in the ordered row. The row may still be large.

Fixed translation by a nonzero anchor generally requires the relative
orientation from note 189. The quotient is appropriate for commands
that preserve the sixfold equivalence.

Run `python3 -Werror -m notes.190_code.tours`. The checks enumerate
the small quotient cycles and verify the point periods of every
nonzero scalar on the small pairs. They check selected forward jumps
and exact order arithmetic on both sides of the four named k1 pairs.
Companion rows printed by the script use each curve's native CM root,
not the conjugated command used in a common paired walk.
