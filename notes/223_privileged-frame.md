# Can a marked point select a ninth-root frame?

[Note 222](222_field-degree.md) leaves a choice of three images for the
binary generator $T$. Here a **frame** means a multiplicative isomorphism
$f:\langle T\rangle\to\mu_9(\overline{\mathbb F}_r)$ satisfying
$f(T^3)=\beta$, for a specified primitive cube root in the target base
field. We keep the binary source fixed when changing target coordinates.

## A rational point cannot select a conjugate intrinsically

**Claim.** If $r\equiv4$ or $7\pmod9$, no rule commuting with target
Frobenius can select such a frame using only base-field data. This holds
even with a marked rational generator, any list of rational points and
a specified CM cube root.

**Proof.** Choose one root $\zeta$ of $X^3-\beta$. It has order nine.
The possible images of $T$ are $\zeta^a$ for $a\in\{1,4,7\}$.
Target Frobenius multiplies these exponents by $r$ modulo nine, cycling
all three. If the input $D$ is fixed by Frobenius $F$, an equivariant
selector $s$ would satisfy

$$s(D)=s(FD)=F(s(D)).$$

No candidate is fixed. Equivalently, a choice defined over an extension
of degree $d$ requires $r^d\equiv1\pmod9$, exactly $3\mid d$.
A cubic extension suffices to contain the roots. Choosing one still
requires a convention or a mark.

This applies to both secp256k1 fields. In the scalar field one must
specify which data are being represented there. The original curve
point lives over the coordinate field. For secp224k1's coordinate field
$r\equiv1\pmod9$, so this obstruction disappears. The cube equation
still has three solutions.

A public polynomial presentation can always name a root, for example
the class of $X$ modulo the irreducible cubic. This is a reproducible
coordinate convention. The proof concerns choices invariant under
changing the target presentation by Frobenius.

## One matched primitive element fixes the entire frame

Suppose a target element $y$ is independently identified as the image
of $T^j$. If $3\nmid j$, then

$$ f(T)=y^{j^{-1}\bmod9}. $$

Check $y^3=\beta^j$ for compatibility. If $3\mid j$, all three frames
agree on $T^j$, so a compatible match gives no information.

For the [observed binary ratio](218_cm-norm-issue.md) $j=4$, a matched
target would give $f(T)=y^7$. Knowing the binary ratio alone supplies
no such $y$. In fact $\{4,5\}$ from the binary trace intersects
$\{1,4,7\}$ from the cubic label in $4$ regardless of which target
frame we use. This reconstructs a source exponent while leaving all
three target identifications possible.

## Storage and a test for a proposed construction

For a **known source tape** $(j_i)$, changing the shared frame acts as
$j_i\mapsto a j_i\bmod9$ on every entry in target exponent coordinates.
There are exactly three translated tapes if any entry is primitive,
one otherwise. Selecting among three takes one trit **per shared frame**.
This differs from storing arbitrary unknown conjugates independently
at every position. Two independently oriented targets can require two
frame choices.

To test a proposed bridge, specify how it produces target elements
without first using the frame it claims to determine. One matched
primitive entry calibrates it. Every further pair must then satisfy

$$ y_i=y_0^{j_i j_0^{-1}\bmod9}. $$

A single failure disproves that fixed multiplicative identification.
A single success used for calibration has no predictive force.
A construction using only Frobenius-fixed inputs must either give
an orbit, introduce an explicit convention, or explain which input
breaks the symmetry. Nothing here identifies a point scalar with a
ninth-root exponent.

[Verify the frame actions and all 81 two-entry tapes](223_code/frame.py)
with `python3 -Werror -m notes.223_code.frame`.
