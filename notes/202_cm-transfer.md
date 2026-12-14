# Reversible point transfer with six bits

[Toolkit](../draft/cm_transfer.py) · [Checks](202_code/transfer.py) ·
[Nearest transfer](127_transfer-without-an-index.md) · [Sixfold quotient](190_sextic-tour.md)

Given either signed point on an existing prime-order companion pair,
we can produce **a point on the other curve and a tag smaller than 48**.
The inverse takes those two outputs and recovers the original point.
Both directions use polynomial time and space in the bit length of the
primes. No marked scalar, table or retained walk is needed.

See [note 203](203_transfer-fibres.md) for a smaller tag and a worked collision.

The tag is unchanged under all six units. Negation transfers to negation
and $\phi$ transfers to $\phi^2$, following the conjugate convention of
the common cover. Thus all six orientations are carried by the point.

```python
from draft import SeededWalk
from draft.cm_transfer import CMTransfer

pair = SeededWalk(3).cover.pair
codec = CMTransfer(pair)
Q, tag = codec.encode((25, 67))
assert (Q, tag) == ((86, 56), 4)
assert codec.decode(Q, tag) == (25, 67)
```

Use `CMTransfer(pair, reverse=True)` to start on the companion.
Each encoder has its own decoder. Applying the opposite encoder is
a different operation.

## What the tag buys

Write $p$ for the source field size and $r$ for the target field size.
The point orders are $r,p$ respectively. Since both orders are prime
and greater than three, no affine point has zero x or y (those would
have order three or two). Every finite CM orbit therefore has six
members. Infinity has its own encoding $(\mathcal O,0)$.

Take the least integer $m$ among $x,\beta x,\beta^2x$ modulo $p$.
Record the unique $i$ with $x=\beta^i m$ and whether y is the smaller
root. We encode $m$ on the target, rotate the result by $-i$ powers
of its CM action and choose the same smaller/larger root convention.
This proves the unit action and leaves the following three choices
for the tag.

1. **Block.** On the target $y^2=x^3+b$ put $c=1+b$. It is nonzero
   since otherwise $(1,0)$ has order two. Use parameters
   $1\le t\le(r-1)/2$, skipping the single possible solution of
   $t^2=-c$ in that interval. Call the remaining length $M$.
   Divide $m-1$ by $M$. Keep the quotient and use the remainder
   as a zero-based position in this list. Skipping one value needs
   only a comparison. There is no list allocation.
2. **Candidate.** The construction below has at most four inverse
   branches for a given target abscissa.
3. **Rotation.** Keep the rank of the unrotated target abscissa in
   its sorted three-element orbit. The decoder can then determine
   $i$ from the received abscissa.

The block is at most three. Indeed the three source abscissae sum
to zero modulo $p$, hence their integer sum is at most $2p$ and
$m\le 2p/3$. By Hasse on the target, $p\le r+1+2\sqrt r$.
For $r\ge13$ this gives $m\le 2(r-3)\le4M$. For $r=7$ we have
$p\le13$, hence $m\le8\le4M$. Thus the tag has at most
$4\cdot4\cdot3=48$ values. This is an upper bound, with no claim
of optimality.

## A bounded inverse for the three candidates

Use the Fouque–Tibouchi form of the three-candidate map for $j=0$.
Here $s=t^2$, $j=1+2\beta$ on the target, $j^2=-3$ and $g(X)=X^3+b$.
Try the following abscissae in order.

$$A=\beta-\frac{js}{c+s},\qquad B=-1-A,\qquad
C=1-\frac{(c+s)^2}{3s}.$$

Direct expansion gives

$$g(A)g(B)=\left(\frac{jc t^3\,3}{(c+s)^3}\right)^2 g(C).$$

All three values are nonzero. Their product is square, so at least
one is square. Use the first success. For either of the first two
branches recover $A$, put $u=\beta-A$ and compute $s=cu/(j-u)$.
For the last branch solve

$$s^2+(2c+3(C-1))s+c^2=0.$$

The two roots are $s,c^2/s$. One branch bit distinguishes the smaller
from the larger residue, with a tie assigned to the first. In every
case $t$ is the smaller square root of $s$. Undo the skip and block,
restore the source rotation and sign, and check by re-encoding.

The known constant $b$ on each model is a quadratic nonresidue,
since a square would give an affine point at x zero. This supplies
Tonelli–Shanks with a nonsquare directly. All loops are bounded by
the bit length or a constant, given the valid curve contexts. This
research implementation uses variable-time arithmetic.

## Limits and checks

On the marked 97/79 example the 97 inputs use 55 distinct companion
points and the reverse encoder uses 67 distinct points for 79 inputs.
Discarding the tag causes collisions in both directions. The larger
group cannot inject into the smaller one without extra information.
A tag-free injection from the smaller side remains a different goal.

This construction respects the six units only. It gives no rule for
transferring addition, doubling, the nearest Eisenstein address or a
historical visit. In particular the example above differs from the
nearest image $(82,92)$ in note 127. The obstruction there depends on
which correspondence is prescribed.

Run `python3 -Werror -m notes.202_code.transfer`. The checks cover all
5,632 inputs in both directions across 17 small prime pairs below 400,
the marked toy examples and seven samples per direction on each named
pair. They verify round trips, negation and conjugate rotation.
