# Doubling and translation on a pair of curves

[Open the interactive paired tori](111_code/paired-winding.html) in a browser.

Take the [two curves of note 110](110_companion-curves.md) and the same
mark $Z=(R,S)=((50,5),(1,43))$. Write $D$ for doubling both points,
$T(X)=X+Z$ and $B=\mathcal H^{98}$. Composition acts right to left.
[PairMotion](../draft/companion.py) represents each of these operations.

## Why the returns look scrambled

Start with **Full points** and hold $E$ fixed. Click **Next return** a
few times. The orange circle around the tube on $E$ corresponds to the
orange ring around $F$. The solid markers connect the same step of the
marked walk. Each torus uses its own point phase around the hole and
the other curve's phase around the tube.

One return takes 96 steps. The companion advances $96\bmod39=18$
steps on its 39-step circle, or $6/13$ of a turn. The lower diagram
connects each visit $j$ to its angular slot $6j\bmod13$. Read across
the top row to see the order of travel.

| Visit | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Slot | 0 | 6 | 12 | 5 | 11 | 4 | 10 | 3 | 9 | 2 | 8 | 1 | 7 |

**Next slot** follows the lower row instead. One slot takes 11 returns
modulo 13, since $6\cdot11\equiv1\pmod{13}$. Holding $F$ fixed gives
the reverse view, with a stride of 13 among 32 slots. The correspondence
depends on the shared step and starting pair. A point on $E$ alone has
multiple possible partners on $F$.

Switch to **Double both** with $E$ fixed. The return time drops to 48
and the stride to 3 among 13 slots. The $x$ and $c$ views use the periods
of the projected readings. The bottom line always uses the underlying
points at the selected step, showing $C(X)$ and $C(X+Z)$ for comparison.

## A loop that moves only the companion

On the two groups of orders 97 and 79, the multipliers of $D$ are
$(2,2)$ and those of $B$ are $(2,31)$. Since $31=2\lambda_F^2\pmod{79}$,
they differ by a cubic rotation of the companion. After three steps
$D^3=B^3=[8]$. Insert the **same fixed translation** after every step
and start at any $X$.

$$
\begin{aligned}
(TD)^3 X &= [8]X + ([7]R,[7]S),\\
(TB)^3 X &= [8]X + ([7]R,[45]S).
\end{aligned}
$$

Each addition travels through the remaining steps. Its weight is a power
of the linear multiplier, giving $1+2+4=7$ on the ordinary route and
$1+31+31^2=45\pmod{79}$ on the companion's rotated route. The difference
is independent of $X$. Undo the ordinary route and take the rotated one.

$$
\boxed{(TB)^3(TD)^{-3} X = X + (O,[38]S).}
$$

For example, $Z$ goes to $((50,5),(37,86))$. Repeating this loop visits
all 79 companion points above the same first point, including $O$, because
38 is nonzero modulo 79. The 13 visits in note 110 were for a single
untranslated $\mathcal H$ orbit. This loop changes the allowed motion.

The general composition rule is
$(A,V)(C,W)=(AC,AW+V)$ for the action $X\mapsto AX+V$.
In particular $DT=T^2D$. The toolkit reduces the linear coefficient
modulo $\pi_E(\pi_E-1)$, preserving both actions. Binary powering takes
$O(\log |n|)$ compositions for a nonzero supplied repeat count $n$,
including negative counts for invertible actions. This computes the
endpoint. Intermediate readings still require the corresponding states.

## How timing changes a reading

Write $c(P)=1-3b/y^2$ on $y^2=x^3+b$, with $c(O)=1$. Each affine
reading identifies six orientations. The paired projection is
$C(P,Y)=(c_E(P),c_F(Y))$. The states $BZ$ and $DZ$ from note 110
agree under $C$ after any number of doublings. Comparing
$C(TD^j BZ)$ and $C(TD^j DZ)$ gives the following sample.

| Delay $j$ | From $BZ$ | From $DZ$ |
|---:|---|---|
| 0 | (58,88) | (58,46) |
| 1 | (75,21) | (75,78) |
| 11 | (57,21) | (57,21) |
| 12 | (57,47) | (57,47) |
| 13 | (58,88) | (58,88) |
| 14 | (31,27) | (31,21) |

The only collisions are $j=11,12,13\pmod{39}$, checked over the full
companion doubling period. Each row starts again from the original pair
of states and applies one translation at the end.

Now keep the mark fixed throughout two rounds. Let
$U=(\phi_E,\phi_F^2)$ be the paired action of $\omega$. It satisfies
$C(UX)=C(X)$. Start at $(R,Y)$ for either of the two choices below.
Write $Y_1=2Y+S$ and read only the companion column. The last two
columns are alternative finishes from the same $2Y_1$.

| $Y$ | $c(Y)$ | $c(Y_1)$ | $c(2Y_1)$ | $c(2Y_1+S)$ | $c(\phi_F^2(2Y_1)+S)$ |
|---|---:|---:|---:|---:|---:|
| (38,13) | 21 | 47 | 56 | 88 | 46 |
| (69,84) | 21 | 47 | 56 | 88 | 88 |

The rotation is invisible until the next addition. If we rotate the
reference along with the state, $C(UX+UZ)=C(X+Z)$, so the distinction
comes from **relative orientation**.

## Which schedules separate every state?

A 0 round doubles. A 1 round doubles then adds $Z$. Read $C$ before
starting and after each round, keeping the readings in order. These
counts include both identities, giving $97\cdot79=7,663$ starting pairs.

| Schedule in time order | Distinct traces |
|---|---:|
| 00 | 238 |
| 10 | 6,003 |
| 11 | 7,315 |
| 1 then $TB$ | 7,505 |
| 1 then $TUD$ | 7,663 |
| 101 | 7,663 |
| 111 | 7,663 |

The paired count factors into the two component counts since the starting
points range independently. Replacing the second doubling by $B$ resolves
the remaining ambiguity on $F$ alone. With $UD$ both curves benefit.
The ordinary 101 schedule needs one more doubling and uses no rotation.
The middle doubling in 101 can go unread.

### Proof for two additions

Work on a single component of prime order $q>19$ with nonzero mark $S$.
Let $a,b$ be nonzero scalar multipliers. Consider

$$
X_1=[a]X+S,\qquad X_2=[b]X_1+S.
$$

For any invertible scalar $m$, multiplying both candidate points by $m$
preserves and reflects equality of $c$ readings. This follows from
commutation with the six units. Set $V=[b]X_1$. Scaling the original
three points separately by $ab,b,1$ gives

$$
V-[b]S,\quad V,\quad V+S.
$$

Thus two starting points collide in the trace precisely when their
corresponding $V$ values collide at offsets $0,1,-b$. Only the multiplier
**between the additions** controls injectivity. The first multiplier
permutes the starting points.

For distinct offsets the exceptional ratios from [note 110](110_companion-curves.md)
are the reductions of

$$
\mathcal R=\{-3,-2,-1,-1/2,-1/3,1/4,1/3,1/2,2/3,3/4,4/3,3/2,2,3,4\}.
$$

The criterion is exact. For each exceptional ratio obtained from units
$u,v,w$ in that proof, take $V=[(v-1)/(u-v)]S$ and $V'=uV$.
These give distinct points with equal readings at all three offsets.
If $b=-1$, two offsets coincide and the first two readings alone admit
collisions by the same construction with just $u,v$.

* In 11, $-b=-2$ is exceptional. Inserting a doubling before the first
  addition or after the last one cannot fix this.
* In 101, $-b=-4$. For every reduced $r/s\in\mathcal R$ with $s>0$,
  $0<4s+r\le19$. Hence 101 separates all starts for $q>19$. Among
  ordinary binary schedules, three rounds are minimal. With at most
  one addition there are at most two effective offsets.
* In the rotated schedule, $b=2u$ for a nontrivial cubic root $u$.
  A collision requires $q$ to divide the Eisenstein norm
  $N(r+2s\omega)=r^2-2rs+4s^2$. The only prime factors above 19 among
  the 15 norms are 31 and 43. The exceptional roots are respectively
  $u=5$ and $u=36$. Either rotation works for orders 97 and 79.

There is a useful control pair $E_3/\mathbb F_{31}$ and
$E_7/\mathbb F_{43}$ of orders 43 and 31. The paired rotations
$(6,5)$ and $(36,25)$ give 1,247 and 1,302 traces respectively.
Choosing $(6,25)$ gives all 1,333. The single Eisenstein command
$\pi_E\omega+(1-\pi_E)\bar\omega$ selects those two roots through
the complementary projections of note 110.

## Scope and reproduction

The experiment assumes access to both points and fixed, oriented marks.
The translated observations require those marks in the same frame.
Injectivity distinguishes starting points given an observed trace. It
does not supply a missing companion, a winding history or a scalar index.

Run [the script](111_code/ladder.py) from the repository root.

```sh
python3 -Werror -m notes.111_code.ladder --example
python3 -Werror -m notes.111_code.ladder
```

The checks enumerate all starting pairs on both examples, compare the
projection with note 101, test every nonzero second multiplier on six
toy groups, and check composition, inversion and the loop's order of 79.
