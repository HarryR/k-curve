# A tower of marked cubic frames

[AUTOS](../AUTOS.md#row-rotation-and-pairing-targets) supplies the
oriented CM turn. The [marked sector experiment](../scratchpad/marked-sectors.md)
also asks which members of an oriented orbit belong to a translated
seed family. Above the first layer a single residue rule answers this
on the coefficient lift. Compact seed disks give nested supports and
allow a common choice of parent after finite projection.

## The seed layer and the regular tower

In $\mathcal O=\mathbb Z[\omega]$ put $t=1-\omega$ and $U=\{1,\omega,\omega^2\}$.
For a signed mark $G$, a coefficient $x$ projects to $[x]G$ with $\omega$
acting as $\phi$. The same construction in the three representations is

| Input | Child with turn $a\in\{0,1,2\}$ |
|---|---|
| Lifted coefficient $x$ | $F_a(x)=\omega^a(1+tx)$ |
| Point $P$ | $\phi^a(G+(1-\phi)P)$ |
| Scalar $s$ with CM eigenvalue $\lambda$ | $\lambda^a(1+(1-\lambda)s)$ modulo the line order |

Set $S_0=S$ and $S_{j+1}=\bigcup_a F_a(S_j)$. For $U$-stable seeds,
$S_1=1+t(S+\{0,-1,\omega^2\})$ by expanding $(\omega^a-1)/t$.
This layer can merge several seed histories. Every member of $S_1$ and
every subsequent layer is $1\bmod t$.

For $x\equiv1\bmod t$,

$$F_a(x)\equiv(1-at)(1+t)\equiv1+(1-a)t\pmod{t^2}.$$

Thus above the first layer the three images are disjoint. Each $F_a$ is
injective, giving $|S_h|=3^{h-1}|S_1|$ on the lift for $h\ge1$. If
$z=1+bt\bmod t^2$, the unique outer turn is $a=1-b\bmod3$ and its
parent is $(\omega^{-a}z-1)/t$. This is the two-digit action of
[note 77](77_two-digit-shared-frame-routing.md) with the first residue
fixed by construction.

For $k\ge0$ the sets

$$X_k=(1+t\mathcal O)\bmod t^{k+1}$$

have size $3^k$. Reduction $X_{k+1}\to X_k$ forgets the innermost
turn. Reading and removing the outer turn instead returns a parent
in $X_k$ and a trit. Each removal consumes one power of precision.
Induction gives a bijection between $X_k$ and the $k$ outer turns in
order. A longer path needs more precision even though the local rule
always reads just two trits.

## Block composition

Represent a word by $(B,L)$ acting as $x\mapsto B+Lx$ with the
outermost turn written first. A letter is $(\omega^a,t\omega^a)$.
Two consecutive blocks compose by

$$(B,L)\circ(C,M)=(B+LC,LM).$$

For example the word $(a,b)$ gives
$\omega^a+t\omega^{a+b}+t^2\omega^{a+b}x$.
The linear part knows the total rotation and depth. The offset retains
the order of the turns. A known block acts on a whole supplied family.

## Carrying the AUTOS orientation

For a paired row put $\Phi=(\phi_A,\phi_B^2)$ and $T=I-\Phi$.
Use $L(C)=(C,-\Phi C)$ and $W(C,D)=(-D,C-D)$ from
[note 228](228_twin-rotation.md). The identity $WL(C)=L(\Phi C)$
and additivity give the whole tower step in the oriented registers,

$$L(F_a(C))=W^a\big(L(G)+(I-W)L(C)\big).$$

In particular, given the pre-turn base $Y=G+TC$ and the ordered child
$Q$, compare $L(Q)$ to $W^a L(Y)$. For a nonzero base the three
possibilities are distinct on these lines. At the identity they agree.
This comparison uses no representative table.

The block calculation also gives a relative reading. Carry two starts
through the same $h$ turns, keeping their ordering. Their initial
displacement $\Delta$ becomes

$$\Delta'=T^h\Phi^{\sum_i a_i}\Delta.$$

For a known nonzero displacement this identifies one turn at depth one
and the sum of turns modulo three at greater depth. With fixed depth
each relative reading has $3^{h-1}$ words. The offset retains more
information. For example $F_1F_0(C)-F_0F_1(C)=(\Phi-I)G$ although
the two words act identically on displacements. These two starts are
an additional synchronized observation. The second register of $L(C)$
is already determined by $C$.

## Why compact seed disks nest

Take $S=\{s\in\mathcal O:0<|s|\le R\}$ with $R\ge1$. We claim

$$S_1\subseteq S_2\subseteq S_3\subseteq\cdots.$$

For $z=\omega^b(1+ts)\in S_1$ use the residue rule to choose $a$ with
$x=(\omega^{-a}z-1)/t\equiv1\bmod t$. Then
$x=\omega^{b-a}s+(\omega^{b-a}-1)/t$, so $1\le |x|\le R+1$.
Choose the nearest $v\in U$ to $x$. The angle is at most $60^\circ$, so

$$|x-v|^2\le |x|^2-|x|+1\le R^2+R+1\le3R^2.$$

If $x=v$, use another unit in $U$ at squared distance three.
In both cases $s'=(v^{-1}x-1)/t$ is integral, since $x,v\equiv1\bmod t$,
and $0<|s'|\le R$. Hence $x=v(1+ts')\in S_1$ and $z=F_a(x)\in S_2$.
Applying the same union of maps preserves inclusion. Any other seed
family satisfying the first inclusion inherits the rest by induction.

## Which oriented bases have a parent in the finite family?

Write $\bar S_j$ for the projected sets and $Y_j=G+(1-\phi)\bar S_j$.
Given $Q$ alone the oriented orbit lists the three possible bases
$\phi^{-a}Q$. The allowed turns are exactly
$\{a:\phi^{-a}Q\in Y_j\}$. The table below records a base in the
support, while AUTOS gives the action taking that base to $Q$.
A selector shared by layers $j\ge1$ needs one point in

$$\bigcap_{j:\,C\cap Y_j\ne\varnothing}(C\cap Y_j)$$

for each occupied cubic orbit $C$. This condition is necessary and
sufficient. For nested supports choose any member at the orbit's
earliest appearance. Every later occupied layer accepts it. An orbit
missing at a layer has no acceptable member there. Keep the initial
seed layer separate, since $S_0\subseteq S_1$ may fail.

The selector can choose one valid history even when several lifted
turns reduce to the same point. On the prime lines here $t$ acts
invertibly. Adding multiples of the point annihilator to a coefficient
can change its residue modulo $t^{k+1}$ arbitrarily, by coprimality.
Therefore the lifted residue rule requires a retained lift or equivalent
precision. The explicit finite selector still uses a table.

## Checks

The [verifier](232_code/frame_tower.py) checks the AUTOS update on every
component of the 79/97 pair and the synchronized displacement on all
words through four turns. It also checks every lifted word through eight
turns and every split of each word, then the nesting argument on
nonzero disks through squared radius 100. The finite tests reuse the
compact and spread samples of [note 231](231_recursive-support.md).
The largest compact sample contains only part of its outermost shell.
Its first inclusion is checked directly.

| Group order | Compact conflicts / repeated orbits | Spread conflicts / repeated orbits | Compact shared entries / separate entries |
|---:|---:|---:|---:|
| 127 | 0/21 | 4/29 | 42/63 |
| 1,093 | 0/144 | 80/243 | 364/556 |
| 9,967 | 0/1,107 | 1,284/2,432 | 3,115/4,714 |

The denominators in the conflict columns count orbits occupied at two
or more upper layers. The entry counts include orbits occupied just
once and count full representative tables. On the largest compact
fixture 618 of 9,345 covered points at the last layer admit more than
one second trit. The shared rule still works there. Including the seed
layer adds eight conflicting orbits on that fixture.

Sharing saves about one third of the upper table entries on these
compact examples. At constant coverage a full table still needs
$\Theta(n)$ entries since each orbit covers at most three points.

Run `python3 -Werror notes/232_code/frame_tower.py` from the repository root.
