# The branch bit and reversal of the chord walk

In the signed pair convention of [Note 84](84_oriented-chord-frame.md),
$F=\sigma_1\tau$ and $A=J\tau$ have matrices

$$
F=\begin{pmatrix}-1&1\\0&1\end{pmatrix},\qquad
A=\begin{pmatrix}1&-1\\0&1\end{pmatrix}.
$$

On $(P,-Q)$ this means $F_Q(P)=-P-Q=R$ and $A_Q(P)=P+Q$.
The identities $F^2=I$ and $FAF=A^{-1}$ hold as matrices. The first
exchanges the two residual intersections on the same line. The second
reverses the traversal. The fixed points solve $2P=-Q$ and need only
one branch. The vertical pair consists of $-Q$ and infinity.

When $2H=Q$, translating to $U=P+H$ changes the exchange into $U\mapsto-U$.
Thus for such an anchor the unordered pair is exactly the usual pair
of opposite curve points in translated coordinates. The code's bit
orders horizontal displacements numerically. Its labels depend on that
choice and need not agree with any particular sign convention for $y_U$.

## A two-slope recurrence

Take $Q=(a,b)$, current slope $m$ and distinct residual roots $d_P,d_R$
measured from $a$. Their sum and product are $s=m^2-3a$ and $t=3a^2-2bm$.
For $t\ne0$ the preceding line passes through $-P$ and the next through
$-R$, each with $Q$. Hence

$$
m_{-}=-m-2b/d_P,\qquad m_{+}=-m-2b/d_R,\qquad
m_{+}=-m_{-}-2m-2bs/t.
$$

So the preceding slope replaces the branch bit when $b\ne0$.
At $t=0$ one residual point is $Q$ and the corresponding neighbor
is vertical. At a vertical line the two possible neighbors are the
vertical line and the tangent at $Q$. These are distinct when $b\ne0$.
For $b=0$ the anchor has order two, so forward and backward steps are
identical and the previous slope cannot distinguish the branches.

## Testing candidate labels

Run `python3 -m notes.85_code.branch`. The [experiment](85_code/branch.py)
pairs each frame with its exact exchange at fixed anchor and line. The
question is whether the two readings differ. Separation allows a choice
given both candidates and the reading. It does not infer the reading
from the current slope alone.

| Reading | Separated finite pairs at Q=(25,67) | All affine anchors on the same curve |
|---|---:|---:|
| CF word length parity | 14/47 | 1,602/4,512 |
| Signed area sign, counting zero separately | 18/47 | 2,068/4,512 |
| CF word | 39/47 | 3,594/4,512 |
| Signed area | 41/47 | 3,914/4,512 |
| Both metrics | 42/47 | 4,122/4,512 |
| Four readings | 42/47 | 4,122/4,512 |
| Exact CF scale | 45/47 | 4,076/4,512 |
| Previous slope | 47/47 | 4,512/4,512 |

For the signed root difference $z=d_P-d_R$, one has $z^2=s^2-4t$.
Its quadratic character flips under exchange exactly when $p=3\bmod4$.
It separates 47/47 finite pairs in the example and 0/12 across all
anchors on the test curve $(p,B)=(13,7)$. Computing the character of
the discriminant itself cannot select a branch.
