# Review of the Lean Curve directory and the branch locus of the chord walk

Scope: [Curve](../stuff/math/lean/OAI/NumberTheory/ABC/Curve), including
the 17 modules in its Hurwitz subdirectory. This is a source review.
Lean, Lake and the project's .lake directory were absent. I found no
explicit sorry, admit or axiom in these files. This check does not
certify elaboration or the imported dependencies. I left the sources unchanged.

## Findings for use in this project

1. **The field hypotheses matter.** [Filtration.lean, lines 66–74](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/Filtration.lean#L66)
   assumes an algebraically closed field of characteristic zero. It gives
   generic fiber sizes and, assuming ReducedTop, a lower bound on the
   sum of geometric fiber deficits. Counting empty rational fibers over
   a finite field would give a spurious defect. The algebraic closure
   of a finite field still lacks the characteristic-zero hypothesis.
2. **The affine chart matters.** The slope coordinate places a full
   fiber over infinity. Centering and switching to the ordinary x
   coordinate puts a ramified value at infinity. Applying the affine
   lower bound with a good fiber at infinity to the latter chart would
   lose a branch. See the explicit test below.
3. **The local result contains more information than the final API.**
   [LocalBound.lean](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/LocalBound.lean#L18)
   proves a pointwise equality in the local fact named hd. The public
   [FiberDefectBound](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/TraceBounds.lean#L23)
   retains an inequality on a finite sum. For reuse in a branch census,
   expose that equality as a lemma relating fiber deficit to root
   multiplicity of the characteristic polynomial of T. The present
   statement suffices for its [downstream use](../stuff/math/lean/OAI/NumberTheory/Vojta/Unbounded/Four/FunctionField/Hurwitz.lean#L209).

I found no apparent contradiction in the proof structure. The name
Hurwitz here refers to ramification of a curve projection. The relevant
connection to our quaternionic walk is the quotient by branch exchange.

## Proof structure

[HomogeneousEvaluation](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/HomogeneousEvaluation.lean)
is separate. Its scaling lemmas apply to homogeneous coordinates.
The [entry theorem](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/AffineBound.lean#L13)
combines two arguments about the cokernel of the trace form.

* **Local.** Reduction and TracePairing identify the trace radical on
  a fiber with the nilpotents. FiberDimension passes to functions
  vanishing at geometric points. FiniteCokernel establishes finiteness
  via Smith coefficients. [Eigenspaces.single_mode](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/Eigenspaces.lean#L87)
  identifies the missing points with the dimension of an eigenspace for
  multiplication by the base parameter. Divisibility and Semisimplicity
  rule out larger generalized eigenspaces using cyclic cotangent spaces.
  LocalBound sums multiplicities.
* **Global.** PolynomialModule, Growth and Rank recover a finite free
  module of rank N from the filtration. AdaptedBasis tests growth by one
  coefficient. PowerSums uses Newton identities and Cayley–Hamilton to
  detect a drop in filtration degree. [DiscriminantDegree](../stuff/math/lean/OAI/NumberTheory/ABC/Curve/Hurwitz/DiscriminantDegree.lean#L36)
  obtains the lower bound by rank-nullity. Characteristic zero enters
  both the trace detection and the Newton argument. Dropping the typeclass
  assumption would require new proofs.

## The degree-two specialization

For $Q=(a,b)$ on $y^2=x^3+B$ and $z=d_P-d_R$, the signed chord cover is
$$
z^2=D(m)=(m^2-3a)^2-4(3a^2-2bm)=m^4-6am^2+8bm-3a^2.
$$
The star reflection fixes $m$ and sends $z$ to $-z$. The indicator
that the two geometric sheets meet is $D=0$. The discriminant of this
quartic in $m$ is $-110592(a^3-b^2)^2=-110592 B^2$. Thus for $B\ne0$
and characteristic other than 2 or 3 the four roots are simple.
In the chart $w=1/m$, the coordinate $z w^2$ tends to either of two
distinct values $\pm1$ above $w=0$. These are the two vertical states.

On $A=k[m,z]/(z^2-D)$, use the free basis $1,z$. Multiplication by
$z$ has matrix $\left(\begin{smallmatrix}0&D\\1&0\end{smallmatrix}\right)$.
The trace pairing has matrix $\operatorname{diag}(2,2D)$, giving
$$
\operatorname{coker}(\mathrm{Tr})\simeq k[m]/(D),\qquad
\dim_k\operatorname{coker}(\mathrm{Tr})=4.
$$
Multiplication by $m$ on this quotient has characteristic polynomial
$D$. Over a splitting field each simple root contributes one missing
point. This calculation works directly in the toy characteristic.

For a characteristic-zero specialization the natural filtration is
$V_d=\{f(m)+zg(m):\deg f\le d,\ \deg g\le d-2\}$, with negative degree
bounds allowing only zero. Its dimension is $2d$ for $d\ge1$, giving
$N=2,g=1$. Generation follows by shifting monomials by $m$. The top
relation $z^2=m^4$ factors into two distinct components; a leading
term vanishing on both is zero in that graded ring. This gives the
reduced-top condition. The affine curve is smooth by squarefreeness.
The Lean bound specializes mathematically to $2N+2g-2=4$, attained
here. This specialization has not been formalized in Lean.

## Experiment

Run [python3 -m notes.88_code.fibers](88_code/fibers.py). At $p=79$,
$Q=(25,67)$ the quartic factors as
$$
(m+27)(m^3-27m^2+26m-8).
$$
The cubic is irreducible. Slope 52 is the sole rational branch value,
matching the centered point at infinity. The three others correspond
to the nonidentity geometric two-torsion points in centered coordinates.
They become rational over the cubic extension. Among the 79 finite
slopes there are 47 split pairs, one double point counted once, and
31 empty rational fibers. Adding the two vertical states gives 97.
The 31 empty fibers have two distinct geometric points each.
