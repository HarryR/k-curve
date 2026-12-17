# Can geometry transport the label x + ab?

Use one column of [AUTOS.md](../AUTOS.md), with mark $G$ of prime
order $q>2$. Write $X=[x]G$, $U=[a]G$, $V=[b]G$. The letter $x$
denotes a scalar, not an abscissa. Let $H$ be the new mark.

## Which data are available?

* If $a$ is known, $X+[a]V=[x+ab]G$. The same holds with $b,U$
  exchanged. If a known homomorphism sends $G$ to $H$, apply it to
  the result. In particular $H=[v]G$ with known $v$ works.
* If only the three points are given and $H=G$, the task is exactly
  computational Diffie–Hellman (CDH) with an additive offset. Subtract
  $X$ from the output to obtain $[ab]G$. Conversely add $X$ to a CDH
  output. This equivalence requires no discrete-log decoder.
* If $H$ has different prime order $p$, the label modulo $q$ has no
  well-defined reduction modulo $p$. Replacing $x$ by $x+q$ leaves
  the input unchanged and moves the target by $[q]H$. A representative
  convention gives a set map. A paired row supplies both residues.

## A geometric obstruction on a single curve

Fix an elliptic curve $E$, a nonidentity target mark $H$ of the same
order, and a proposed rational map $F:E^3\dashrightarrow E$. Allow
the formula to depend on the curve and fixed marks. By
[Milne, Abelian Varieties, Theorem 3.4](https://www.jmilne.org/math/xnotes/AVs.pdf#page=5),
it extends to a homomorphism followed by a translation. Thus

$$F(X,U,V)=C+f(X)+g(U)+h(V).$$

Hold $X$ fixed. The mixed difference

$$F(X,2G,2G)-F(X,2G,G)-F(X,G,2G)+F(X,G,G)$$

is the identity. For the requested output $[x+ab]H$ it is
$[4-2-2+1]H=H$. This contradiction uses only four nonzero input
pairs. It applies to any single rational map defined at these inputs,
including a composition through intermediate varieties if the
composite is rational. Extra fixed parameters and CM endomorphisms
cannot change the calculation.

The proof does not exclude arbitrary finite-set algorithms, a
correspondence with additional branch data, or inputs that already
encode a mixed term. It gives no lower bound on CDH complexity.

## What changes with a pairing?

For a bilinear pairing with compatible source marks $G_1,G_2$ and
$e(G_1,G_2)$ of order $q$, the target group can represent the label:

$$e([x]G_1,G_2)\,e([a]G_1,[b]G_2)=e(G_1,G_2)^{x+ab}.$$

This assumes the second input is available in the second source
group. The output is in the pairing target. Returning it to a chosen
elliptic-curve mark would require a separate map.

[Cheon's auxiliary-input setting](https://www.math.snu.ac.kr/~jhcheon/publications/2010/StrongDH_JoC_Final2.pdf)
starts with additional encoded powers of one unknown exponent. The
factorization of $q\pm1$ alone supplies no mixed product of two
independently varying inputs.
