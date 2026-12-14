# Does a signature triangle retain winding?

[Public trace](133_ecdsa-trace.md) · [Chord product](179_chord-product.md) ·
[Toolkit](../draft/principal_log.py) · [Checks](180_code/direction.py)

## Which way is forward?

In note 179 the same doubling command drives a point and its retained
tangent forward. Signatures under one key instead give a family of
relations with a shared point. Their ordering is ours to choose.

Take the verification point $R_i$ from note 133, public key $Q$,
generator $G$ and order $N$. Put $b_i=s_i/r_i$ and $c_i=z_i/r_i$
modulo $N$. Then

$$[b_i]R_i=U_i=Q+[c_i]G.$$

The verification equation chooses a signed $R_i$ for the given $s_i$.
The reflection $(s_i,R_i)↦(-s_i,-R_i)$ preserves $U_i$.
Moving from $U_i$ to $U_j$ is translation by $[c_j-c_i]G$. Its
invariant derivative is 1. Reversing the traversal negates the
translation. The chord scale ratio inverts.

The corresponding map on verification points passes through the
normalized frame. Multiply by $b_i$, translate, then undo $b_j$.

$$R_j=[b_i/b_j]R_i+[(c_j-c_i)/b_j]G.$$

This formula defines our chosen comparison map. The signature protocol
does not say the signer applied it. In particular the direct map from
$i$ to $k$ equals the composite via $j$ by cancellation.

## A test for artificial winding

Choose one unit lift $B_i$ of each scale, compatible with $b_i$ modulo
$N$, and reuse it at every occurrence of signature $i$. On the formal
side use the same ratios modulo $p^h$. The lifted derivative product is

$$ (B_1/B_2)(B_2/B_3)(B_3/B_1)=1. $$

At first order the chord factors $S(R_j)/S(R_i)$ cancel as well. The
scale cancellation holds at every depth. Even the full affine maps
cancel if each change of frame and its inverse agree upstairs.

The three public fixtures of note 133 close using either the least
integer representative at each vertex or the ratio of the displayed
integers $s_i/r_i$ evaluated locally. By contrast, reducing each **edge**
$b_i/b_j$ independently to its least positive representative modulo $N$
produces a product equal to 1 modulo $N$ but different from 1 modulo
$p$. For these fixtures even its $(p-1)$st power differs from 1 modulo
$p^2$. This is a real difference between chosen lifted operations.
The same signatures support both choices, so this residual cannot
identify the signing path.

## What a retained counter would measure

For an odd prime $p$ and a supplied principal unit $u=1+x$ with $p∣x$,
compute $L(u)=\log(1+x)$ modulo $p^h$ by the alternating series. Terms
of index $j≥2h$ vanish since $j-v_p(j)≥j/2$. Strip powers of $p$ from
the denominator before modular inversion. The formal logarithm product
identity converges here, and the first term has strictly lower valuation
than all others for $x≠0$. Thus $v_p(L(u))=v_p(x)$ up to truncation.

For a retained ratio $R=u^k$, set $s=\min(h,v_p(u-1))$. When $s<h$,

$$k≡(L(R)/p^s)(L(u)/p^s)^{-1}\pmod{p^{h-s}}.$$

If $L(R)$ is not divisible by $p^s$, the observation is incompatible.
If $s=h$ the block acts trivially and an identity reading gives no
constraint. For the 624-step example both valuations are one, so a
retained pair gives $k$ modulo $7663^{h-1}$. The toolkit uses $O(h)$
series terms with modular arithmetic polynomial in $h$ and $\log p$.
This assumes a principal-unit measurement. A general tangent unit also
has a residue-field part which must be accounted for separately.

Run `python3 -Werror -m notes.180_code.direction`. The tests exercise
principal units through depth eight, including negative counts and
delayed visibility. Above depth two these are scalar ring calculations.
The signature tests use the public fixtures and synthetic lifts of
their coefficients. No transported signing tangent is observed.
