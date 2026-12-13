# A known translation turns cubic depth into an abscissa congruence

Consider a scalar block whose signed endpoints on a common number-field
model have the form
$$
T_{i,h}(S)=[1-\omega]^i S+A_h,\qquad A_h=[h]G.
$$
Here $S$ ranges over an allowed seed family on $E_B/K$, where
$K=\mathbb Q(\omega)$ and $B$ is integral. Computing an offset on the
same lifted model is part of the input. Write $t=1-\omega$ and take
seeds with $v_t(x(S))=0$ and $t\mid B$. For $i>0$, Note 73 gives
$v_t(x([t]^i S))=-2i$. The offset can erase the pole in the output
abscissa. Its depth then appears in the difference from the offset.

## Translation lemma

At a prime $\mathfrak q$, let $P=(x,y)$ have $v(x)=-2m<0$ and
$A=(u,w)$ have integral coordinates with $2w$ a local unit. Then
$$
v\big(x(P+A)-u\big)=m.
$$

Indeed, $v(y)=-3m$. The addition formula and both curve equations give
$$
x(P+A)-u
 =\frac{3xu^2-u^3+2B-2yw}{(x-u)^2}.
$$
In the numerator, $-2yw$ has valuation $-3m$, strictly less than the
valuation of any other term. The denominator has valuation $-4m$.
This also shows that $P+A$ has finite abscissa. The hypotheses can be
checked for each offset independently of the seeds.

Consequently the *whole* translated seed family lies in the shell
$v_t(x(T_{i,h})-x(A_h))=i$ for every eligible $h$. If
$v_t(x(A_h)-x(A_k))<i$, the corresponding residue disks modulo
$t^i$ are disjoint. The split depth is computable from the two
offsets before generating a descendant. Equal abscissae, including
opposite offsets, need an additional observation to distinguish them.

## The signed boundary one layer earlier

Suppose two eligible centers $u,u'$ first differ at order $s>0$, so
$v_t(u'-u)=s$. At depth $i=s$ both offset disks coincide. The *shell*
test can already distinguish one sign in each pair $A+P,A-P$ with
$P=[t]^sS$. To see this, divide $x(A\pm P)-u$ by $t^s$ and reduce
at $t$. The unique leading numerator term in the proof changes sign
with $y(P)$ and the denominator stays fixed. The two resulting
residues are opposite nonzero elements of $\mathbb F_3$. Exactly one
equals $(u'-u)/t^s\bmod t$. For that sign the distance from $u'$
has valuation **greater** than $s$, which excludes the competing
exact shell. For the other sign it has valuation exactly $s$.
At $i<s$ every true endpoint satisfies both shells. At $i>s$ even
the disks are disjoint. The half at the boundary is an exact count
over sign pairs.

## Two offsets on a shared lift

On $E_3$ take $G=(1,2)$ and offsets $G,[2]G$. Their abscissae are
$1$ and $-23/16$. The difference $39/16$ has $t$-valuation two.
The **disk test** therefore keeps both offsets at depths one and two
and exactly one from depth three onwards, for *every* admissible
seed. The exact-shell test may impose an additional restriction when
the disk labels coincide. At depth two it resolves exactly one sign per
pair. The harness checks both tests on the
signed CM orbits of both $G$ and $[2]G$ as starting seeds. It also
checks each translated abscissa against finite group addition.

## The observation needed for a public query

The label in this split is the residue of the **rational endpoint** at
$t$. The public curve supplies its reduction at a different prime
$\pi$. The link can be certified if a branch also supplies bounds
$N(a)\le U$, $N(c)\le V$ for primitive $x(T)=a/c$.
For the offset $u=e/f$ with $f$ a $t$-unit, enumerate or otherwise
solve the two simultaneous constraints
$$
a\equiv \bar x c\pmod\pi,\qquad af\equiv ec\pmod{t^i},\qquad t\nmid c .
$$
For two solutions in a branch, $\pi t^i$ divides their determinant.
As in [Note 74](74_reconstruction-with-a-denominator-factor.md),
$4UV<p\,3^i$ gives at most one abscissa **per branch**. A complete
empty-window test excludes the branch. A candidate still needs the
model, sign and seed-family check. Distinct branches can have
different lifted candidates for the same public point.

In particular a reduction at $\pi$ followed by an unconstrained
canonical lift can give the wrong disk at $t$. The unresolved cost is
obtaining sufficiently tight windows for the whole translated family
and testing them against a public target at useful coverage.
[Denominator lemma](73_cubic-fold-denominator-orders.md) ·
[Verification code](75_code/translated_fold.py)
