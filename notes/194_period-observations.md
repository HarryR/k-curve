# Which frame can observe the signed period correction?

[Checks](194_code/observations.py) · [Clock hulls](193_clock-hulls.md) ·
[Signed volume](93_signed-volume.md) · [Paired jets](../draft/jet_cover.py)

Fix outer label 1 and vary the companion label $b$ over all residues modulo
$p$. Take eight samples including the starting point under doubling. As in
note 193, retain every tied shortest clock displacement. Distinguish three
questions. Does a quantity reproduce the areas exactly? Does it distinguish
the visits in this finite sample? Which inputs are needed to measure it?

## An exact determinant before reducing the address

Set $U=\mathrm{join}(1,0)$ and $V=\mathrm{join}(0,1)$ in the marked
Eisenstein cover, swapping the arguments when reversing the clocks.
Write $[z,w]$ for the coefficient of $ω$ in $\bar z w$. This is the
integer determinant in the basis $1,ω$. For each chosen clock displacement
$d_i=(x_i,y_i)$ form $W_i=x_iU+y_iV$. Bilinearity gives

$$[W_1,W_i]=[U,V]D_i,\qquad D_i=\det(d_1,d_i).$$

For 97/79 the columns are $-7+3ω$ and $8-3ω$, so the scale is $-3$.
This identity uses the selected clock representatives. The centered cover
addresses $C_i=\mathrm{join}(x_i,y_i)$ differ by periods $L_i=W_i-C_i$.
The precise correction is

$$[U,V]D_i=[C_1,C_i]+[L_1,C_i]+[C_1,L_i]+[L_1,L_i].$$

All 110 tied or untied 97/79 paths had at least one mismatch if only the
first term was used. The centered determinants still separated all 79
visits. Both constructions here use supplied labels.

## What can be read on the points?

Counts below are visits that share their entire reading with no other visit.
The outer column combines all four point measurements. The next four
columns use the companion point independently. Infinity has a separate
missing value for slope and normal, zero tangent, and the zero quaternion.

| Outer / inner | Outer combined | Companion chord slope | Volume | Jet normal | Jet tangent | Centered determinants | Clock areas |
|---|---:|---:|---:|---:|---:|---:|---:|
| 97 / 79 | 0 | 79 | 1 | 1 | 79 | 79 | 79 |
| 79 / 97 | 0 | 97 | 1 | 1 | 97 | 97 | 97 |
| 7 / 13 | 0 | 13 | 1 | 1 | 13 | 13 | 13 |
| 13 / 7 | 0 | 1 | 0 | 1 | 7 | 7 | 7 |

For the 97/79 pair, labels 16 and 63 give opposite clock areas in note
193. On the companion over the field of size 97 their first chord slopes
are 37 and 60, and their first jet tangents are 36 and 61. Both normals
are 4 and both first four-point volumes are 464.

* Negating every point reverses the slope of the chord from $P$ to $2P$.
  The jet tangent changes sign through its $2y$ denominator while its
  lifted x numerator stays fixed. The jet normal depends only on x.
* In the note 93 embedding negating y reverses two real coordinates.
  The four-dimensional determinant keeps its sign. The script checks
  all four parity laws for every nonzero pair in these examples.
* Only 11 of 39 nonzero companion pairs on 97/79 have exactly opposite
  clock area histories, comparing sets over ties. On 79/97 it is 2 of 48.
  Reflecting just one axis changes $x^2-xy+y^2$ to $x^2+xy+y^2$.
  Shortest representatives need not reflect together. Thus a universally
  odd reading cannot reproduce the clock areas by a fixed linear scale.

## Which lift stores the missing observation?

The canonical outer section has split coordinates $(P,0)$ for every
companion choice. The marked encoding from a supplied address has
$(P,b)$. Doubling that lift transports the digit to $2^i b$ modulo $p$.
The script reads the digit after each actual jet doubling and reconstructs
the displacement choices using the known outer label 1. This works because
the digit was stored at construction. Rebuilding a canonical lift from
the reduced point erases this distinction.

An outer-only observation is constant on the entire set of visits above
the same point, including after any fixed sequence of outer operations.
The companion tangent is independently measurable given a companion point.
Its observed injectivity here is a finite classification result. No direct
formula from those tangents to the area sequence or efficient inversion
bound follows from the counts.

Run `python3 -Werror -m notes.194_code.observations` from the project root.
