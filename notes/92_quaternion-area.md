# What the signed quaternion area remembers

Run [the five experiments](92_code/area.py) with NumPy and SymPy from the repository root.

```sh
python3 -m notes.92_code.area
```

Start with the [winding experiment](91_winding.md) on $y^2=x^3+3$
over $\mathbb F_{79}$, with $Q=(25,67)$ of order 97. Read the centered
point $U$ as $q(U)=u(U)+v(U)i$, using the toolkit's Eisenstein lifts of
$x,y$ respectively and $q(O)=0$. Define

$$
B(x,y)=\bar x y-\bar y x,\qquad
A(T)=\sum_{U\in E} B(q(U),q(U+T)).
$$

This sums one circuit when $T$ generates the group. Otherwise we sum
one circuit on **each** coset of $\langle T\rangle$. A direction is an
integer vector divided by its positive component gcd. Opposite directions
are distinct and zero has no direction. Tables use actual Hamilton
components, while the code also uses doubled coordinates for exact arithmetic.

## 1. Does every translation have a distinct area?

No. On $y^2=x^3+90$ over $\mathbb F_{97}$, of prime order 79, direct
Hurwitz multiplication gives

$$
A((96,34))=A((70,1))=(-8,-132,132).
$$

There is a useful control here. Run through the 16 distinct coefficients
$b=5t^6$ for nonzero $t$ in that field. The coordinate change
$(x,y)\mapsto(t^2x,t^3y)$ transports the group law between these models.
Taking nearest Eisenstein representatives after that change can alter
the area collisions.

| Model | Distinct nonzero vectors | Distinct directions |
|---|---:|---:|
| $b=5$ | 78 | 66 |
| $b=90$ | 72 | 72 |
| Each of the other 14 | 78 | 78 |

For each prime $7\le p<200$ with $p=1\pmod 3$, we also sampled the
six coefficients $g^0,\ldots,g^5$ for the least positive primitive root
$g$. The entries count models on which **every** nonidentity translation
had a distinct nonzero reading.

| Group order | Models | Vector passes | Direction passes |
|---|---:|---:|---:|
| Prime above 3 | 26 | 26 | 23 |
| Composite | 99 | 16 | 14 |
| At most 3 | 1 | 0 | 0 |

Four larger $(p,b,\#E)$ examples $(541,2,571)$, $(1009,11,967)$,
$(2029,10,1951)$ and $(4003,2,4111)$ passed both tests. The $b=90$
counterexample explains why one representative per twist can miss failures.

## 2. What does reflection reveal?

First reduce the full sum. Write $\omega=(-1+i+j+k)/2$ and

$$
C(T)=\sum_U \overline{u(U)}v(U+T)=a+b\omega.
$$

Since $u$ is even and $v$ odd under point negation, replacing $U$ by
$-U-T$ pairs each same-coordinate product with its conjugate and gives
$\sum_U\overline{v(U)}u(U+T)=-\overline{C(T)}$. The mixed part of
$\sum\bar q(U)q(U+T)$ is $Ci+i\bar C$. Hence

$$
A(T)=2((2a-b)i+bj-bk).
$$

All full areas lie in one plane. For $Q$, $C=-19-5\omega$ gives
$A=(-66,-10,10)$. The script checks all 97 shifts by direct multiplication.
The exact coordinate action is

$$
C(-T)=-C(T),\qquad C(\phi T)=\omega^2 C(T),
$$

since $\phi$ multiplies $u$ by $\omega$ and fixes $v$. These generate
the six unit multiples. The three CM-related areas sum to zero. Two-torsion
and CM-fixed points force zero by these laws. They account for all 252
nonidentity zeros in the small sweep.

Now reflect **the quaternion frame** via $q\mapsto\bar q$ and call the
result $D(T)=\sum_U(q(U)\bar q(U+T)-q(U+T)\bar q(U))$.
For unit $l,r$, the action $q\mapsto lqr$ sends $A$ to $\bar r A r$.
More generally set $h(x)=\overline{g(1)}g(x)$ for a 24-cell symmetry $g$.
It fixes 1, so its imaginary action preserves the cross product for a
proper rotation and reverses its sign for a reflection. Thus $h$ preserves
multiplication in the first case and reverses product order in the second.
The transformed area is $h(A)$ for proper actions and $-h(D)$ for improper
ones. All 576 actions of each type passed on the marked cycle, giving
24 images per type. Here $D(Q)=(-230,218,78)$.

| Translation on the $b=90$ model | $A$ | $D$ |
|---|---|---|
| $(96,34)$ | $(-8,-132,132)$ | $(80,20,-92)$ |
| $(70,1)$ | $(-8,-132,132)$ | $(52,224,-268)$ |

Even one common normalization of the six components $(A,D)$ distinguishes
all 78 shifts on both exceptional models. The two triples together encode
the six oriented coordinate-plane areas in four dimensions. For example
$A_i=2(K_{01}-K_{23})$ and $D_i=-2(K_{01}+K_{23})$ for
$K_{ab}=\sum(x_a y_b-x_b y_a)$ over successive quaternion pairs.
Cycling the imaginary indices gives the other four components.
The collision has thrown away more than an overall sign.

## 3. Can successive steps be condensed?

Put $x=q(U), y=q(U+T), z=q(U+T+S)$. Bilinearity gives
$B(y-x,z-y)=B(x,y)+B(y,z)-B(x,z)$. Summing and shifting the middle edge gives

$$
A(T+S)=A(T)+A(S)-\sum_U B(y-x,z-y).
$$

For $T=S=Q$ the triangle correction is $(-174,-186,186)$, giving
$A(2Q)=(42,166,-166)$. The script verifies all $97^2$ ordered pairs.
Traversing the original circuit twice gives $2A(Q)$ instead. Condensing
edges changes the triangles swept out. The same identity applies to $D$
after conjugating the inputs. A globally additive vector would vanish
because the domain is finite and the target torsion-free.

## 4. How local is the observation?

For each length $L$, sum over $L$ successive edges from every start and
every nonzero constant step. Count a window if its direction occurs for
only one step among all 9,312 windows of that length. The start can vary.
This is an exact comparison against an exhaustive labeled collection.
The cosine separately measures alignment with that step's full-cycle vector.

| Edges | Unique by $A$ | Unique by $(A,D)$ | Median joint cosine, excluding zeros |
|---:|---:|---:|---:|
| 1 | 5,910 | 8,472 | 0.113 |
| 2 | 7,286 | 8,940 | 0.153 |
| 3 | 8,644 | 9,312 | 0.182 |
| 16 | 9,252 | 9,312 | 0.440 |
| 48 | 9,296 | 9,312 | 0.792 |
| 96 | 9,252 | 9,312 | 0.996 |
| 97 | 9,312 | 9,312 | 1.000 |

The single direction passes every window only at lengths 41, 67, 75 and
97. The joint direction passes at every length from 3 through 97.
Two edges through $O$ contribute zero, so two cannot suffice for every
start. At three edges the exact directions already separate steps here
even though most are poorly aligned with their eventual totals.

The three-edge joint test passed 25 of the 26 small prime-order models
above order 3. On $(p,b)=(37,32)$ only 1,308 of 1,332 windows identified
one step. These counts assume exact observations and a known length.

## 5. Where is orientation in the spectrum?

Index by $U=tQ$. Write $u=a+b\omega$, $v=c+d\omega$ as sequences
and $R(f,g)_j=\sum_t f_t g_{t+j}$. The two coefficients of $C(jQ)$ are

$$
R(a-b,c)+R(b,d),\qquad R(a,d)-R(b,c).
$$

With the negative-exponent DFT, $\widehat R=\overline{\hat f}\hat g$.
Each left sequence is even and each right sequence odd about $O$.
Thus both spectra are imaginary, with zero DC. Reversing the step
negates every sine term. Inverse FFT reconstructs both integer sequences
within $10^{-8}$. Every nonzero frequency must occur here. A rational
polynomial of degree at most 96 vanishing at a primitive 97th root is
a multiple of $1+X+\cdots+X^{96}$, whereas each coefficient sequence
is nonconstant.

Measure mode power by $r^2-rs+s^2$ for the imaginary Fourier coefficients
$(r,s)$. This is the Eisenstein norm, preserved by CM. Since $\phi Q=35Q$,
frequencies group into equal-power triples under multiplication by 35
modulo 97, identifying opposite frequencies. Among 48 sine modes the
triple $\{9,24,33\}$ carries 31.63% of power. Adding $\{15,40,42\}$
brings it to 57.48%. The largest 6, 21 and 37 modes reach 50%, 90%
and 99% respectively. Mode labels depend on the chosen generator.

The smooth rotation picture works frequency by frequency. A shift acts
on each Fourier mode by a phase, and successive phases multiply. The
area combines many sine readings. The reflected channel recovers discarded
plane areas, while any complete turns omitted between observed points
remain invisible to endpoint measurements.
