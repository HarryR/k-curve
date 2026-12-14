# Can a second start replace a deeper lift?

[Toolkit](../draft/motion_probe.py) · [Checks](177_code/probes.py) · [Normal forms](176_motion-normal-forms.md)

For the 97/79 pair take $a=(6+3ω)^{1248}$ and $F(X)=aX$.
Here is the multiplier precision obtained from each experiment.

| Measurement | Outer | Inner |
|---|---|---|
| One walk from 1, level two | $1\bmod97$ | $1\bmod79$ |
| One walk from 1, level three (scalar calculation) | $8537\bmod97^2$ | $2529\bmod79^2$ |
| Two controlled starts, level two (actual jets) | $8537\bmod97^2$ | $2529\bmod79^2$ |

Both affine actions are the identity. The last row requires access to the
action on lifted inputs. The two inputs can even reduce to the same point.

## The exact tradeoff

Use a common frame for all observations. On either side, work modulo
$n=m^h$. Given input and output labels $x_i,y_i$ for a shared update
$y_i=ax_i+b$, subtract observation zero from every other observation.

$$ y_i-y_0=a(x_i-x_0). $$

Let $d=\gcd(n,x_1-x_0,\ldots,x_r-x_0)$. For consistent samples the
possible multipliers are precisely one class modulo $n/d$. Indeed a
change $δ$ of multiplier preserves the observations after adjusting
$b$ by $-δx_0$ exactly when $δd=0\pmod n$, by Bézout. A unit gap
therefore determines the full multiplier even when the original walk
is stationary. This works independently on each factor.

For a single walk the input gaps generate the ideal of the first step.
If that step has valuation $s<h$, a unit gap saves $s$ levels for the
same precision. No number of probes at level $h$ can detect a change
of multiplier by $m^h$. The common frame matters because independently
recentering each trajectory discards the gaps.

## What ordinary points reveal

Write $F(P)=[a]P+B$ on the pair, with $G$ the two marks. Then

$$F(P+G)-F(P)=[a]G=F(P)-F(P-G).$$

The opposite shift checks consistency. Rotation instead cancels the
linear contribution in the following combination.

$$F(ωP)-ωF(P)=(1-ω)B.$$

Since $(1-ω)(2+ω)=3$, recover $B$ by applying $(2+ω)/3$ using the
inverse of 3 modulo $pq$. This is the calculation in
`affine_probe(cover, observe, points)`. It returns two pairs of points.
It needs no scalar label for $P$. Converting $[a]G$ into a numerical
$a$ still requires solving the corresponding scalar identification.

For a label $x$, the rotation gap $(ω-1)x$ has the same valuation as
$x$. Rotation suffices for a unit start and leaves zero fixed. With an
unknown affine start, the shifted gap $G$ is known by construction.

Under a shared recalibration $y=ux+c$ the gap and its response both
scale by $u$, so their scalar ratio survives. The recovered offset is
relative to the chosen origin. Rotation about a transported origin $c$
must act as $y↦c+ω(y-c)$.

## Two evaluations on the lifted pair

Assume the caller can evaluate the same `JetCover.move` on arbitrary
paired jets and retain the outputs. Its translation is marked, so the
opposite kernels encode the translation labels. Write $D$ for the
crossed digits (inner kernel first, outer kernel second). Then

$$D(F(X))=aD(X)+b$$

componentwise in the local rings. Use $X$ equal to the torsion lift
of any point pair. Choose $K$ with both reductions at infinity and
both formal parameters equal to one. Then $D(X)=0$ and $D(K)=(1,1)$.

$$b=D(F(X)),\qquad a=D(F(X+K))-D(F(X)).$$

The variant with $K$ equal to the marked lift of $G$ has the same
digits. Both experiments use two evaluations. The pure kernel version
holds the affine input fixed. Neither requires that $X$ encode a
synchronized marked address. The toolkit combines the residues by CRT
and checks the proposed command against both full responses. Agreement
at two inputs alone does not prove that an arbitrary function is affine.

The new information comes from the supplied lifted action. For example
$x↦x$ and $x↦(1+L)x$ with $L=π(π-1)$ agree on every affine point and
on the torsion section. A unit kernel displacement distinguishes them
at level two. Lowering an input, applying the affine identity and lifting
again erases the displacement. The tests detect this for a nonzero base.

At fixed depth the readout uses two evaluations plus polynomial work
in the prime bit lengths, including two local splits per response,
CRT and verification. The cost of obtaining the lifted action is
separate. Choosing a lift of a known command measures that choice.
An arbitrary endpoint alone supplies no such action.

Run `python3 -Werror -m notes.177_code.probes`. The checks use actual
level-one and level-two jets on 13/7, 97/79 and the four named k1
curves, including singular multipliers, rotations, both signs of the
shift and the control that discards the kernel.
