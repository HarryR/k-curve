# Certified lift regions under radix block moves

Take labelled seeds $S$ on a prime-order line and generate
$T_d(S)$ with $T_d(P)=[3^3]P+[d]G$ for $0\le d<3^3$. We want a
certified region for each $T_d(S)$ that can reject a public query.
[Note 70](70_exact-block-exclusions.md) tests the block by enumerating
one side or using an algebraic product. Here we test how much is lost
when the branch is represented by a geometric region.

## Exact tests and enclosing regions

Let $f$ label a point by its first CF digit, first two CF digits, or
the box of its canonical Eisenstein coordinate lifts. A lift box
partitions the four integer coefficients of the two lifts into
intervals of common side length. Define
$C=f^{-1}(f(S))$, the union of the cells occupied by the seeds.

For a public query $Q$, compare these tests:

1. **Inverse region test.** Keep $d$ if $T_d^{-1}(Q)\in C$.
2. **Whole-block region.** Keep $d$ if $f(Q)\in f(T_d(C))$.
3. **Per-digit regions.** Apply each radix-three digit, then replace
   the image with every point in its occupied cells before applying
   the next digit. Keep $d$ if the last region contains $Q$.
4. **Lift envelopes.** Transport each occupied source box's curve
   points through the whole block. Enclose each resulting image in
   one axis-aligned box in the four lift coefficients. Keep the
   branch if any envelope contains the query.

The first test is exact for membership in the image of $C$. Each
cell enlargement in the other tests contains the image it replaces.
Consequently all four retain the true branch of every descendant of
$S$. Their extra retained branches measure the cost of using broader
regions. The whole-block and per-digit tables in the benchmark use
exhaustive toy-curve data.

## Materializing a seed's lift region locally

The occupied seed boxes themselves give a way to enumerate $C$
without walking the curve. Enumerate the two integer coefficients
of the abscissa lift in each occupied abscissa box. Reduce to the
field and check that the lift is canonical. Solve the curve equation
for its ordinates, then check the ordinate box. A box of side $h$
has $h^2$ candidate abscissa lifts. Different ordinate boxes attached
to the same abscissa box share this enumeration. The identity is
handled separately. This materializes the small parent region. The
tested whole-block construction still transports its points for each
offset.

## Results

Seven sampled seeds generate disjoint three-digit blocks on each of
two toy lines. The parent lift boxes cover 0.93% and 0.32% of their
respective lines. Each percentage in the table is relative to the
27 possible branches, averaged over the generated descendants.

| Label and transport | Order 2143, branches retained | Order 11827, branches retained |
| --- | ---: | ---: |
| First CF digit, whole block | 98.0% | 99.4% |
| First two CF digits, whole block | 16.2% | 28.8% |
| Lift boxes, inverse test | 3.9% | 3.7% |
| Lift boxes, whole block | 5.2% | 4.9% |
| Lift boxes, per digit | 17.6% | 40.3% |
| One lift envelope per transported source box | 50.9% | 64.4% |

One branch out of 27 is 3.7%. Whole-block lift boxes retain at most
three branches per generated descendant in both fixtures. They
reject every branch for 57.0% and 65.3% of outside points. The
envelopes leave all 27 branches open for some generated descendants
and reject every branch for only 4.1% and 2.2% of outside points.
Local enumeration reproduced the parent regions exactly, using 384
and 1,792 candidate abscissa lifts for 20 and 38 curve points.

The selective covers here retain unions of small cells through the
whole block. Replacing those unions with coordinate bounds, or
forgetting the precise intermediate point after each digit, loses
much of the selectivity. The inverse test still probes each offset,
and the image cover still has one construction per offset. The
experiment therefore supplies a certified region construction and
measures its selectivity on these fixtures. It gives no asymptotic
bound for locating the initial subtree.

## Reproduction

Run `python3 notes/71_code/region_transport.py` from the repository
root. [Experiment script](71_code/region_transport.py)
