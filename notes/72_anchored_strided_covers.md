# Short strided covers from anchored pairing ratios

A lift box gives an exact finite region on the source curve.
A known-scalar seed inside it gives an anchor for testing whether
that region lies in a short strided run. The test finds the run's
endpoints without trying candidate starts or enumerating its points.
[Note 71, local lift enumeration](71_lift_region_transport.md#materializing-a-seeds-lift-region-locally)

## Inputs and the exact test

Let $G$ generate a line of prime order $n$. We have a finite set
$C\subseteq\langle G\rangle$ of public points in the region and one
anchor $A=[s]G\in C$ with known scalar $s$. Choose a fixed dual
$H$ for which $z=e(G,H)$ has order $n$. The cover takes a proposed
invertible stride $d\bmod n$ and a length cap $L$ with $2L-1\le n$.
We want the shortest run of length at most $L$ that contains $C$.
[Note 32, fixed-dual pairing](32_common-kernel-antilinear-boundary.md#cross-line-verification-and-the-search-tree)

For each $P\in C$, its pairing ratio against the anchor is

$$
v_P=\frac{e(P,H)}{e(A,H)}=e(P-A,H).
$$

If a proposed run covers the box, the indices of $P$ and $A$
within it differ by a signed offset $h_P$ in $[1-L,L-1]$. Therefore
$v_P=(z^d)^{h_P}$. Because $z^d$ has order $n$, there is at most one
such signed offset. Look it up for each point and include $h_A=0$.
A missing offset excludes the stride. If every offset exists, set
$h_-=\min_{P\in C}h_P$ and $h_+=\max_{P\in C}h_P$. A run of length
at most $L$ exists exactly when $h_+-h_-<L$. The shortest one has
start scalar $s+d h_-$ and length $h_+-h_-+1$, with its exponents
read modulo $n$.

The anchor can lie anywhere in the run. Constraining it to the
center can discard a valid cover. The same bounded-offset equation
can be tested in the source group as $P-A=[h_P]([d]G)$ when the
source points are available. The experiment below uses the pairing
values to verify transport of the relation into $G_T$.

## Work relative to the group order

Shift the signed range to $[0,2L-2]$ and use baby-step–giant-step.
For each stride, store about $\sqrt{2L-1}$ small powers of $z^d$ and
one inverse jump. Once the stride generators are available, $D$
strides use $O(D\sqrt L)$ reusable precomputation and storage. A
cell of $k$ points costs $O(kD\sqrt L)$ online group operations
and table probes, in addition to materializing the cell and
computing the pairing values. Computing $z^d$ itself takes
$O(\log n)$ target group operations per stride by binary powering.

For $L$ on the scale of $n^\alpha$, the bounded lookup has exponent
$\alpha/2$ in $n$ when $k$ and $D$ are bounded or polylogarithmic.
In particular, $L$ on square-root scale gives fourth-root lookup
work for the supplied anchored box. For the prime-order fixture
curves, $n=\#E$. The cost of locating an appropriate box and the
likelihood that it has a short cover remain separate questions.

## Toy pairing checks

The allowed strides were fixed before the queries. They are the
first four radix-three powers multiplied by the three cubic CM rotations on
the scalar line, with sign-equivalent strides identified. Each box
has at least one known-scalar seed and at least one point whose
scalar is withheld. The harness enumerates its points locally with
Note 71's lift-box code and pairs them against the fixed dual.

With $L=2\lfloor\sqrt n\rfloor$, the anchored test certified a run
for 6 of 6, 5 of 8, and 1 of 8 sampled boxes on lines of order 97,
349, and 2089, respectively. On the order-2089 line, the one cover
places its anchor off-center. The exact test excludes every allowed
stride for the other sampled boxes at that length budget.

The pairing navigator's scalar table is disabled during the test.
After the decisions, the harness constructs an independent toy
scalar table and checks every tested stride and both endpoints.
The ratios can reveal individual bounded offsets when they exist.
Those offsets are local to the supplied anchor and stride cap.

## Reproduction

Run `python3 notes/72_code/anchored_stride_cover.py` from the repository
root. [Experiment script](72_code/anchored_stride_cover.py)
