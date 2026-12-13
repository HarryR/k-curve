# Two ternary digits from a registered shared frame

Let $t=1-\omega$, $r=-\omega$, and use the alphabet $0,G,-G$ on the
common model of [Note 76](76_shared-frame-sign-window.md). Here the
known lifts are $[\alpha]G$ with $\alpha\in\mathbb Z[\omega]$.
The two digit labels are the balanced coefficients of $\alpha\bmod t^2$
in the basis $1,t$, relative to $G$. This uses a **known sample's CM
coefficient**. The query supplies only a signed finite source point.

## What must pass from the first digit to the second

Write $\alpha=a+bt\bmod t^2$. Since $t^2=-3\omega$, the coefficients
live in $\mathbb F_3$. For a reference rotated by phase $j$,

$$
 r^j\alpha=(-1)^j(1-t)^j(a+bt)
     =(-1)^j\big(a+(b-ja)t\big)\pmod{t^2}.
$$

A known offset adds its own two coefficients. Thus the first digit uses
parity. For $a\ne0$, the three phases of any one parity give all three
possibilities for the second digit. For $a=0$, parity already suffices.
Keeping the supported phases at the parent and projecting again at the
child uses the same observation twice without discarding the cubic label.

On the order-97 Note 76 quartet with oriented $A$, edge $AC$ alone
gives $C$ the word set $\{(-1,-1),(-1,1)\}$. Five joint edges leave
only $(-1,-1)$. At vertex $B$ those five edges leave words
$\{(-1,-1),(1,-1)\}$. Intersecting the joint assignments with the supplied
nonterminal prefix cone at $D$ selects $(-1,-1)$. The verifier checks
the digit law on every two-digit class and every sextic phase. This
quartet is an additional-observation control. The public-query trial
below never supplies a quartet or a marked CF prefix for the target.
[Quartet check](77_code/quartet_digits.py)

## A public parent rule and its coverage

Choose a finite seed set $\mathcal S$ of CM coefficients closed under
the six units, and let $m=|\mathcal S|$. At word $(d,e)$ the set of
public targets is
$$
 C_{d,e}=\{[d+te+t^2\alpha]G:\alpha\in\mathcal S\},\qquad
 d,e\in\{0,1,-1\}.
$$
Register one oriented reference per seed orbit, its two digits, and
the common squared-radius bound $M=\max_{\mathcal S}N(\alpha)$.
Before testing either digit, look up the orbit of $Q-[h]G$ for the
fixed sequence $h=0,\omega,-\omega$. A match gives a phase $j$
relative to the stored reference $\beta$. The proposed word is
$h+r^j\beta\bmod t^2$. It still requires a signed membership test.
If all three lookups miss, preserve all nine words.

**Sufficient condition for safe projection.** On these prime-order
fixtures the coefficient annihilator is $(\pi-1)$ of norm $n=\#E$.
If a putative branch and a matched reference give the same public
point, their coefficient difference is in that ideal. Its absolute
value is at most
$$
 |d+te|+3\sqrt M+|h|+\sqrt M\ \le\ \sqrt7+4\sqrt M+1 .
$$
If this is less than $\sqrt n$, the difference is zero. Every valid
branch of a matching query must therefore have the proposed word.
This bound compares two specified families, and applies to their
matches even when other targets admit several valid words.

The stronger comparator stores each reference's full coefficient.
For a match at $\gamma=h+r^j\beta$, enumerate $\gamma+(\pi-1)k$ for
every $k$ permitted by the same difference bound. Read each candidate
word from the two digits and retain it if the resulting tail has norm
at most $M$. This is a complete necessary test for the seed disk. The
final signed lookup distinguishes actual seeds in that disk.

**Reach bound.** For any fixed shift set $H$, every decision requiring
a registered match is confined to
$$
 \bigcup_{h\in H}\big([h]G+[\mathcal S]G\big).
$$
It covers at most $|H|m/n$ of uniform public queries, independently of
the quality of the digit labels. A table of those translated points
can implement the same match and word selection with the same shift
priority. For fixed shifts and $m\asymp\sqrt n$, this opportunity for
a split is $O(n^{-1/2})$. The bound concerns this lookup rule. An
independent relation supplied with the query changes its inputs.

## Exhaustive comparison at square-root branch size

The trial used one compact and one reproducibly sampled spread family
per curve. Compact seeds were the smallest distinct sextic orbits in
coefficient norm. Spread seeds were sampled as finite orbits, using a
short coefficient for each known scalar. The three shifts, two levels,
and digit rules were fixed for all fixtures. Every public query was
scored before constructing its forward-image labels. Every final
answer, including misses and all multiple labels, agreed with the
independent oracle. The out-of-register column excludes the entire
union of seed orbits, including rotations, from the covered targets.

| $n$ | $m/\sqrt n$ | Compact, two digits fixed / covered | Compact, two digits fixed / covered outside seed orbits | Spread, any first digit excluded / covered using the full compatible-lift test |
|---:|---:|---:|---:|---:|
| 127 | 1.06 | 16/94 | 10/88 | 0/66 |
| 1,093 | 1.09 | 42/324 | 14/296 | 0/278 |
| 9,967 | 1.02 | 120/918 | 26/824 | 0/882 |

On the largest compact fixture, parity alone fixed both digits for
46 of the 120 covered matches. The full phase resolved the other 74.
All 26 out-of-register successes lay on a fixed translate of a
registered orbit. The materialized translated table reproduced every
prediction. On the largest spread fixture, choosing one unverified
lift would have dropped a true word on 38 of its 40 covered matches.
Checking all compatible lifts kept every true word.

For the two leaves $(0,0),(1,0)$ on the largest curve, the compact
overlap was zero and the spread overlap was two. Under the uniform
$m$-subset control, disjointness had probability 35.2%. Keeping the
actual seed shapes and varying the nonzero multiplier gave 96.1% and
57.1%, respectively. The coverage table counts only actual routing decisions.

## Setup and query costs

All comparisons start with the same known signed tails. Two applications
of $[t]$ per tail supply the scaled-tail table. The costs below count
additional lookup structures and include misses in the online means.
An orbit probe itself carries five CM rotations in this implementation.

| Public-query method | Preparation once | Probes per uniform query on the largest compact fixture |
|---|---|---:|
| Test nine candidate words | $m$ scaled-tail entries, nine fixed centers | 9 |
| Registered-frame rule with signed fallback | As above, plus $m/6$ oriented orbit entries and three shifts | 2.978 orbit + 8.896 signed |
| Share the last-digit table across all first digits | Form $3m$ suffix memberships using two nonzero translations per tail; 306 keys here | 3 |
| Direct signed lookup | Form $9m$ word memberships; 918 keys here | 1 |

For $Q$ targets, the online column is multiplied by $Q$ and setup is
paid once. The frame rule increased both setup and mean probes relative
to the nine-word check on this fixture. The shared suffix and full
tables pay more setup for reuse. These are structural operation counts;
timings and byte-level memory comparisons were not measured.

The two-digit transport and reach bound are exact. One parent match
can resolve two levels. A second independent exclusion on a previously
unmatched orbit, and an end-to-end asymptotic gain, remain open.
[Exhaustive trial](77_code/two_level_trial.py)
