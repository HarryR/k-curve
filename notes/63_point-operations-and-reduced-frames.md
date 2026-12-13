# Point operation order and reduced CF frames

Let $P=[p]G$ and $Q=[q]G$ with both scalars known. An operation that
adds, swaps, negates or applies a known scalar multiplier to the
registers acts on $(p,q)$ by a two-by-two matrix modulo the order of
$G$. Compose those matrices in execution order to compare sequences.
The same rule covers a CM endomorphism when the subgroup carries its
known eigenvalue. For example, start with
$U(P,Q)=(P+Q,Q)$ and $V(P,Q)=(P,P+Q)$. Applying $U$ then $V$ gives
$(p+q,p+2q)$, and applying $V$ then $U$ gives $(2p+q,p+q)$.
The script checks both sequences by actual curve addition on
secp256k1 using $p=5$, $q=7$.

The full frame recovers each resulting point in the usual way. For a
fixed curve and lift, two sequences with the same endpoint also have
the same canonical frame there. Recursive folding can describe the
intermediate address paths, including shared prefixes and how residue
labels evolve. Its branch law concerns appending a CF digit, which acts
on the lifted coordinate pair. Group addition acts on two points
through the elliptic-curve law.

There is a concrete obstruction to adding on the reduced frame. With
the standard secp256k1 generator, $[47]G$ and $[73]G$ have the same
full fold modulo two, the same scale modulo two, and the same depth
of 81. Add the same $[7]G$ to each. Their lifted coordinate pairs
reduce modulo two to $(\omega,1+\omega)$ and $(0,\omega)$,
respectively. Thus even the reduced coordinates of the sum require
information beyond those input summaries. This check concerns an
exact update law. Statistical correlations between related point
addresses would require a separate matched experiment.

## Reproduction

Run from the repository root.

```sh
python3 notes/62_code/fold_spectrum.py --point-relationships
```

[Experiment script](62_code/fold_spectrum.py)
