# Feature extractors for Notes 71–80

Use the same event to observe a seed, its scalar, its child, their relation and a branch template. Each role supplies the objects actually available. Each view declares its source notes and input names in `VIEWS`. There is no target column. Callers can choose two views, a whole representation family or every applicable view.

## Coverage

| Notes | Input objects | Extracted features |
|---|---|---|
| 71 | Finite point, optional box side. For transport, supply the seed support, radix, word and generator. | Full CF word, slope and content, coordinate lifts, x-topograph, cell indices, exact image size and enlargement under whole-block and per-digit box closure. |
| 72 | G1 or G2 extension point, target elements with a common dual, optional stride plan. | Extension coefficients and Frobenius image, target coefficients, anchored ratios, cover endpoints and probes. The compressed target adapters accept a native trace or the full oriented modes separately. |
| 73 | Registered weighted lift on a stated number-field model and optional fold or doubling. | Exact weighted coordinates and direction frame, reduced abscissa numerator and denominator, local orders at the primes over three and two, cancellation under the move. |
| 74 | Finite point and promised factor with numerator and denominator budgets. | Scaled abscissa lift, reduced denominator budget and signed margin in the uniqueness inequality. A positive margin certifies uniqueness within the promised window. |
| 75 | Registered endpoint and anchor on the same number-field model. | Order and leading residue of the abscissa difference, including exact equality. |
| 76 | A registered lift, or marked finite references with independently supplied edge observations. | Signed local parameter, relative shell depth, edge phase masks, complete joint states with the first vertex fixed, CF prefix cone. |
| 77 | Registered coefficient with allowed phases and offset, or a marked register with specified shifts. | Transported ternary digit pairs, parity alternatives, register hit and probe count, joint digit support after applying supplied prefix constraints. |
| 78 | Finite point and center, explicit branch support or supplied partition and permutations. | Centered signed and sextic representatives, orbit phase, template stabilizer, refinement sizes, exact compatible-fiber inflation. |
| 79 | Low-first balanced digits, initial carry and unit, or a block depth and coefficient tails. | Normalized digits, terminal signed carry, terminal distribution, exit fraction and seeded boundary count. |
| 80 | Finite point and its publicly derived CM images. | Squared radius of each shell, relative sixth phase of each shell pair, subset multiplicity at the identity, and reflection symmetry with and without multiplicities. |

Additional views expose elliptic-net values at caller-selected indices, scalar CF/GLV/character and anharmonic features, the same scalar-field features on both projected coordinate lifts, Gaussian frames, and cyclotomic coefficients. The Eisenstein frame-pair adapter reads the prefix intersection, relative move matrix, determinant valuation and sixth phase. A G1 point, a G2 point and the mixed line use the same extension-point adapter in distinct roles. The Gaussian adapter also accepts the frame produced by a supported quadratic extension/twist. The torus view reads a supplied cyclotomic element in its Gaussian and quartic bases. Native relation adapters give the extension-point difference, Weil pairing against a supplied dual, target-group ratio, trace equality and field difference, and the product of aligned modes. A pair of Gaussian frames gives a relative fourth harmonic. Each angular adapter uses the unit group of its lattice.

## Using the catalogue

From the repository root, list every view with its required arguments or run the end-to-end fixture.

```sh
python3 -m notes.feature_extractors.demo --list
python3 -m notes.feature_extractors.demo
```

A transition in the known-seed corpus can be represented as follows.

```python
from draft import Curve
from notes.feature_extractors import extract_event, columns, matrix

curve = Curve.toy(79, 3)
G = (1, 2)
k = 5
P = curve.mul(k, G)
child = curve.add(curve.tau(P), G)
child_k = ((1 - curve.glv_lambda()) * k + 1) % curve.order

event = extract_event({
    "parent": {"curve": curve, "point": P, "scalar": k},
    "child": {"curve": curve, "point": child, "scalar": child_k},
    "edge": {"curve": curve, "point": child, "center": P},
})
schema = columns([event])  # fit on the training events in a multi-curve corpus
X = matrix([event], schema)
```

Use `extract(evidence, views=["point_frame", "cm_shells"])` for one object. For a corpus, keep the same role names across events. Fit the column list on training rows once and reuse it unchanged on held-out rows. For a point-only comparison supply only its allowed evidence, or select the corresponding columns before fitting. The numerical matrix can be passed directly to either legacy experiment's XGBoost training code.

`FeatureRow.values` retains integer and rational values exactly. Fractions become floating-point numbers only on export. Values absent from a row become NaN under a fitted schema. `missing_inputs` identifies the missing dependency for each skipped view. Supplying a point as `None` explicitly denotes the identity. Identity flags, equal-abscissa flags and zero/pole flags distinguish exceptional observations. Variable-length words, field coefficient vectors and tuples retain their position in column names. For magnitudes beyond float32 range choose columns explicitly or pass `log_columns` for a signed log scale. Use the exact values for identities and comparisons that depend on lattice integer precision.

Interpret features with their input context. Record the curve, basis, signed generator, dual, anchor and scale used for a corpus. The numerator/denominator window is a branch promise. A finite coordinate lift and a registered number-field point have different semantics. Joint phase states fix the common rotation at the first marked vertex. A bounded cover requires the supplied plan and target elements to share the same field and pairing convention.

Extraction cost varies by view. Frame and shell reads act on an individual input. Region transport enumerates the supplied cell covers. Refinement reads the complete supplied finite partition. Joint phase solutions can grow exponentially with the number of references. These views run when their named objects are supplied and can be selected individually. The fixture exercises every registered view and checks the Note 76 alias where one public finite point has two registered lifts with opposite residues.

## Relations between constructions on the two sides

Start with marked pairs `P=[a]G` and `Q=[b]G` on the cyclic CM line. The [shared operation registry](../../draft/point_relations.py) supplies both evaluations of each group operation. Seven unary operations act on either input and four take an ordered pair. A construction records its operation and named parents. Later steps can reuse any earlier result. Two paths to the same endpoint retain distinct names and lineage. Each scalar/point match is checked by forward multiplication, including identity outputs.

```python
from draft import Curve
from notes.feature_extractors.relations import (
    Construction, expand, family, family_row, observe_edges, phase_agreement,
)

curve = Curve.toy(79, 3)
G = (1, 2)
seeds = {name: (curve.mul(k, G), k) for name, k in (("P", 5), ("Q", 9))}
steps = [*expand("P", "Q"), *expand("Q"),
         Construction("rejoined", "add", ("tau(P)", "phi(P)"))]
f = family(curve, G, seeds, steps)

edges = [("tau(P)", "rho(P)"), ("rho(P)", "sig(P)"), ("Q", "add(P,Q)")]
point_edges = observe_edges(f, "point", edges=edges, views=["relative_frames", "cm_shells"])
scalar_edges = observe_edges(f, "scalar", edges=edges, views=["relative_frames", "scalar_frame"])
row = family_row(point_edges, scalar_edges, comparisons={"phase": phase_agreement})
```

Here the within-side features describe both the endpoint frames and the signed displacement, depending on the view. `cm_shells` reads the point displacement and `scalar_frame` reads the scalar displacement. An `observe(left_vertex, right_vertex)` callback can supply the additional evidence for any catalogue view, e.g. the two oriented target modes. The exact displacements themselves remain available on each edge table.

The example keeps all nine cross-side edge pairings in one seed row. Shared feature names get exact equality atoms. A comparison callback can combine unlike features or return a rational value. To compare specific pairs, pass `pairs=[(point_edge, scalar_edge), ...]`. For a long table, `cross_edges` yields both edge keys and their joint row. Retain the seed/curve grouping on train/test splits and when reassigning a whole construction family for a control.

With the default within-side orientation there are `m(m−1)/2` edges for `m` named vertices and the product of the two edge counts across sides. Explicit edge lists can include reverse orientations. The long format streams the product. The wide format stores side features once and materializes the requested joint columns.

Run `python3 -m notes.feature_extractors.relation_demo` for a composition check and an exhaustive off-diagonal comparison. The point edge from τP to ρP and the scalar edge from ρk to σk have matched displacement for every seed. Their endpoint CF-prefix lengths agree at exactly the different-seed control rate on both toy curves (15/16 and 8/9). Matching relative sixth phases occur on 0/96 and 6/126 nonzero seeds respectively.
